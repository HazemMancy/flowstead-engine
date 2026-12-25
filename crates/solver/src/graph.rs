//! The flowsheet as a graph: which stream joins which units, what cannot be a flowsheet, and the order of calculation
//! (docs/M6-DESIGN.md 11.2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Units are the nodes, material streams the edges. A relief valve only marks what it protects: it and its connections are taken out
//! before the checks, as the app does.

use fs_unitops::registry;
use fs_unitops::unit::{ObjectKind, Port, PortKind, Side, find_port};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Connection {
    pub from: String,
    pub from_port: i32,
    pub to: String,
    pub to_port: i32,
}

/// Why the objects and connections are no flowsheet. The text names the objects and the rule.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GraphError(String);

impl fmt::Display for GraphError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

/// A relief valve of the request, left out of the solve.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Relief {
    pub id: String,
    /// It has an outlet stream: it was drawn into a flow path, which is an error.
    pub in_path: bool,
}

/// The material streams of one unit, by position in the list of its ports in the order of their numbers.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct UnitStreams {
    pub inlets: Vec<Option<String>>,
    pub outlets: Vec<Option<String>>,
    /// A required inlet has no stream.
    pub open_inlet: bool,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Graph {
    /// Material streams that nothing feeds, in the order of the request.
    pub feeds: Vec<String>,
    /// Units in the order of calculation. One in a loop, or fed by one, is not in it.
    pub order: Vec<String>,
    pub units: BTreeMap<String, UnitStreams>,
    pub relief: Vec<Relief>,
}

/// One end of a connection at a unit.
struct End<'a> {
    unit: &'a str,
    kind: ObjectKind,
    port: i32,
    side: Side,
    stream: &'a str,
    stream_kind: ObjectKind,
}

fn side_name(s: Side) -> &'static str {
    match s {
        Side::Inlet => "inlet",
        Side::Outlet => "outlet",
    }
}

impl End<'_> {
    /// The unit must have the port, and the port must be for this kind of stream.
    fn check_port(&self) -> Result<(), GraphError> {
        let Some(m) = registry::module(self.kind) else {
            return Ok(());
        };
        let Some(port) = find_port(m.ports, self.side, self.port) else {
            return Err(GraphError(format!(
                "'{}' has no {} port {}, to which stream '{}' is connected",
                self.unit,
                side_name(self.side),
                self.port,
                self.stream
            )));
        };
        let (is, wants) = match (self.stream_kind, port.kind) {
            (ObjectKind::EnergyStream, PortKind::Material) => ("an energy stream", "a material stream"),
            (ObjectKind::MaterialStream, PortKind::Energy) => ("a material stream", "an energy stream"),
            _ => return Ok(()),
        };
        Err(GraphError(format!(
            "'{}' is {is}, and {} port {} of '{}' ({}) takes {wants}",
            self.stream,
            side_name(self.side),
            self.port,
            self.unit,
            port.label
        )))
    }
}

/// Builds the graph of the objects (id and type, in the order of the request), or says what is wrong with it.
///
/// Refused: an id that does not exist, two units joined without a stream, a port the unit does not have, a stream on a port of the other
/// kind, a material stream with two sources or two consumers, two streams on one port. A flowsheet that is only unfinished (a unit
/// without an inlet, a stream joined to nothing) is not refused.
pub fn build(objects: &[(&str, ObjectKind)], connections: &[Connection]) -> Result<Graph, GraphError> {
    let kinds: BTreeMap<&str, ObjectKind> = objects.iter().copied().collect();
    let is_relief = |id: &str| kinds.get(id) == Some(&ObjectKind::ReliefValve);
    let relief = objects
        .iter()
        .filter(|(_, k)| *k == ObjectKind::ReliefValve)
        .map(|(id, _)| Relief {
            id: (*id).to_string(),
            in_path: connections.iter().any(|c| c.from == *id),
        })
        .collect();
    let ends = ends(
        &kinds,
        connections.iter().filter(|c| !is_relief(&c.from) && !is_relief(&c.to)),
    )?;
    check_streams(&ends)?;
    let units = units(objects, &ends);
    // Whatever feeds it, a stream that something feeds is not specified by itself: a relief valve's outlet too.
    let fed: BTreeSet<&str> = connections.iter().map(|c| c.to.as_str()).collect();
    let feeds: Vec<String> = objects
        .iter()
        .filter(|(id, k)| *k == ObjectKind::MaterialStream && !fed.contains(id))
        .map(|(id, _)| (*id).to_string())
        .collect();
    let order = order(objects, &feeds, &units);
    Ok(Graph {
        feeds,
        order,
        units,
        relief,
    })
}

fn ends<'a>(
    kinds: &BTreeMap<&str, ObjectKind>,
    connections: impl Iterator<Item = &'a Connection>,
) -> Result<Vec<End<'a>>, GraphError> {
    let mut ends = Vec::new();
    for c in connections {
        let kind = |id: &str| {
            kinds.get(id).copied().ok_or_else(|| {
                GraphError(format!(
                    "the connection from '{}' to '{}' names '{id}', which is not an object of this flowsheet",
                    c.from, c.to
                ))
            })
        };
        let (from, to) = (kind(&c.from)?, kind(&c.to)?);
        // Set, Adjust and controller refer to their objects by name and stand in no path.
        if from.is_logic() || to.is_logic() {
            continue;
        }
        let end = match (from.is_stream(), to.is_stream()) {
            (true, false) => End {
                unit: &c.to,
                kind: to,
                port: c.to_port,
                side: Side::Inlet,
                stream: &c.from,
                stream_kind: from,
            },
            (false, true) => End {
                unit: &c.from,
                kind: from,
                port: c.from_port,
                side: Side::Outlet,
                stream: &c.to,
                stream_kind: to,
            },
            (false, false) => {
                return Err(GraphError(format!(
                    "'{}' and '{}' are joined directly: a stream must be between two units",
                    c.from, c.to
                )));
            }
            // A stream joined to a stream carries nothing; the second is not calculated.
            (true, true) => continue,
        };
        end.check_port()?;
        ends.push(end);
    }
    Ok(ends)
}

fn check_streams(ends: &[End]) -> Result<(), GraphError> {
    let mut at_stream: BTreeMap<(&str, bool), &str> = BTreeMap::new();
    let mut at_port: BTreeMap<(&str, bool, i32), &str> = BTreeMap::new();
    for e in ends {
        let inlet = e.side == Side::Inlet;
        if e.stream_kind == ObjectKind::MaterialStream
            && let Some(other) = at_stream.insert((e.stream, inlet), e.unit)
        {
            let what = if inlet { "consumers" } else { "sources" };
            return Err(GraphError(format!(
                "stream '{}' has two {what}, '{other}' and '{}': a stream joins one outlet to one inlet",
                e.stream, e.unit
            )));
        }
        if let Some(other) = at_port.insert((e.unit, inlet, e.port), e.stream) {
            return Err(GraphError(format!(
                "streams '{other}' and '{}' are both on {} port {} of '{}': a port takes one stream",
                e.stream,
                side_name(e.side),
                e.port,
                e.unit
            )));
        }
    }
    Ok(())
}

fn units(objects: &[(&str, ObjectKind)], ends: &[End]) -> BTreeMap<String, UnitStreams> {
    let mut units = BTreeMap::new();
    for (id, kind) in objects {
        if kind.is_stream() || kind.is_logic() || *kind == ObjectKind::ReliefValve {
            continue;
        }
        let ports: &[Port] = registry::module(*kind).map_or(&[], |m| m.ports);
        // Every material port the unit has, and those of a list without end that are in use.
        let list = |side: Side| -> Vec<(i32, Option<String>)> {
            let own = ports
                .iter()
                .filter(|p| p.side == side && p.kind == PortKind::Material)
                .map(|p| (i32::from(p.index), None));
            let used = ends
                .iter()
                .filter(|e| e.unit == *id && e.side == side && e.stream_kind == ObjectKind::MaterialStream)
                .map(|e| (e.port, Some(e.stream.to_string())));
            let all: BTreeMap<i32, Option<String>> = own.chain(used).collect();
            all.into_iter().collect()
        };
        let inlets = list(Side::Inlet);
        let open_inlet = inlets
            .iter()
            .any(|(i, s)| s.is_none() && find_port(ports, Side::Inlet, *i).is_some_and(|p| p.required));
        let streams = |l: Vec<(i32, Option<String>)>| l.into_iter().map(|(_, s)| s).collect();
        units.insert(
            (*id).to_string(),
            UnitStreams {
                inlets: streams(inlets),
                outlets: streams(list(Side::Outlet)),
                open_inlet,
            },
        );
    }
    units
}

/// The order of calculation without loops: the objects are gone through in the order of the request, again and again, and each unit whose
/// inlets are all known by then is next. It is an order in which everything is calculated after what it needs, and the same for the same
/// request.
fn order(objects: &[(&str, ObjectKind)], feeds: &[String], units: &BTreeMap<String, UnitStreams>) -> Vec<String> {
    let mut known: BTreeSet<&str> = feeds.iter().map(String::as_str).collect();
    let mut left: Vec<(&str, &UnitStreams)> = objects
        .iter()
        .filter_map(|(id, _)| units.get(*id).map(|u| (*id, u)))
        .filter(|(_, u)| !u.open_inlet)
        .collect();
    let mut order = Vec::with_capacity(left.len());
    loop {
        let before = left.len();
        left.retain(|(id, u)| {
            let ready = u.inlets.iter().flatten().all(|s| known.contains(s.as_str()));
            if ready {
                known.extend(u.outlets.iter().flatten().map(String::as_str));
                order.push((*id).to_string());
            }
            !ready
        });
        if left.len() == before {
            return order;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use ObjectKind::*;

    fn c(from: &str, from_port: i32, to: &str, to_port: i32) -> Connection {
        Connection {
            from: from.into(),
            from_port,
            to: to.into(),
            to_port,
        }
    }

    fn error(objects: &[(&str, ObjectKind)], connections: &[Connection]) -> String {
        build(objects, connections).unwrap_err().to_string()
    }

    const TRAIN: [(&str, ObjectKind); 5] = [
        ("v2", Valve),
        ("a", MaterialStream),
        ("v1", Valve),
        ("s", MaterialStream),
        ("b", MaterialStream),
    ];

    fn train() -> Vec<Connection> {
        vec![
            c("v2", 0, "b", 0),
            c("a", 0, "v2", 0),
            c("s", 0, "v1", 0),
            c("v1", 0, "a", 0),
        ]
    }

    #[test]
    fn order_follows_the_streams() {
        let g = build(&TRAIN, &train()).unwrap();
        assert_eq!(
            (g.feeds, g.order),
            (vec!["s".to_string()], vec!["v1".into(), "v2".into()])
        );
    }

    /// Passes over the request, not the first free unit of the request: v3 waits for v1, and v2 comes before it in the first pass.
    #[test]
    fn free_order_is_that_of_the_passes() {
        let o = [
            ("v3", Valve),
            ("s1", MaterialStream),
            ("s2", MaterialStream),
            ("v1", Valve),
            ("v2", Valve),
            ("a", MaterialStream),
        ];
        let k = [
            c("s1", 0, "v1", 0),
            c("v1", 0, "a", 0),
            c("a", 0, "v3", 0),
            c("s2", 0, "v2", 0),
        ];
        assert_eq!(build(&o, &k).unwrap().order, ["v1", "v2", "v3"]);
    }

    #[test]
    fn a_loop_and_what_it_feeds_are_not_in_the_order() {
        let o = [
            ("v1", Valve),
            ("v2", Valve),
            ("v3", Valve),
            ("a", MaterialStream),
            ("b", MaterialStream),
            ("m", Mixer),
            ("p", Splitter),
            ("s", MaterialStream),
            ("x", MaterialStream),
            ("y", MaterialStream),
            ("z", MaterialStream),
        ];
        // v1 and v2 in a ring; s with y in a mixer, whose x is split into y and z; z feeds v3.
        let k = [
            c("v1", 0, "a", 0),
            c("a", 0, "v2", 0),
            c("v2", 0, "b", 0),
            c("b", 0, "v1", 0),
            c("s", 0, "m", 0),
            c("y", 0, "m", 1),
            c("m", 0, "x", 0),
            c("x", 0, "p", 0),
            c("p", 0, "y", 0),
            c("p", 1, "z", 0),
            c("z", 0, "v3", 0),
        ];
        let g = build(&o, &k).unwrap();
        assert!(g.order.is_empty(), "{:?}", g.order);
        assert_eq!(g.feeds, ["s"]);
    }

    #[test]
    fn unfinished_flowsheets_are_not_refused() {
        let o = [("s", MaterialStream), ("v", Valve), ("q", EnergyStream), ("m", Mixer)];
        let g = build(&o, &[]).unwrap();
        assert!(g.order.is_empty() && g.units["v"].open_inlet && g.feeds == ["s"]);
        // Optional inlets may stay open, and a mixer has as many as are in use.
        let o = [
            ("a", MaterialStream),
            ("b", MaterialStream),
            ("c", MaterialStream),
            ("m", Mixer),
        ];
        let g = build(&o, &[c("a", 0, "m", 0), c("b", 0, "m", 1), c("c", 0, "m", 7)]).unwrap();
        assert_eq!((g.units["m"].inlets.len(), g.order.len()), (3, 1));
    }

    #[test]
    fn each_refusal_names_its_objects() {
        let with = |k: Connection| [train(), vec![k]].concat();
        let o = [
            &TRAIN[..],
            &[("u", Valve), ("x", MaterialStream), ("q", EnergyStream), ("h", Heater)],
        ]
        .concat();
        for (k, words) in [
            (c("zz", 0, "u", 0), "'zz', which is not an object"),
            (c("u", 0, "zz", 0), "'zz', which is not an object"),
            (c("u", 0, "h", 0), "'u' and 'h' are joined directly"),
            (c("s", 0, "u", 0), "stream 's' has two consumers, 'v1' and 'u'"),
            (c("u", 0, "b", 0), "stream 'b' has two sources, 'v2' and 'u'"),
            (
                c("x", 0, "v1", 0),
                "streams 's' and 'x' are both on inlet port 0 of 'v1'",
            ),
            (c("x", 0, "u", 1), "'u' has no inlet port 1, to which stream 'x'"),
            (c("u", 2, "x", 0), "'u' has no outlet port 2"),
            (c("x", 0, "h", -1), "'h' has no inlet port -1"),
            (
                c("q", 0, "u", 0),
                "'q' is an energy stream, and inlet port 0 of 'u' (inlet) takes a material stream",
            ),
            (
                c("x", 0, "h", 1),
                "'x' is a material stream, and inlet port 1 of 'h' (duty) takes an energy stream",
            ),
        ] {
            let e = error(&o, &with(k));
            assert!(e.contains(words), "{e}");
        }
        assert!(build(&o, &with(c("q", 0, "h", 1))).is_ok());
        // A stream joined to a stream is not refused, and the second one is no feed.
        let g = build(&o, &with(c("x", 0, "q", 0))).unwrap();
        assert!(g.feeds.contains(&"x".to_string()));
    }

    #[test]
    fn a_relief_valve_is_taken_out_with_its_connections() {
        let o = [&TRAIN[..], &[("psv", ReliefValve), ("flare", MaterialStream)]].concat();
        // On the feed of v1: no second consumer. On a port nobody has, and joined to a unit: not looked at.
        let k = [train(), vec![c("s", 0, "psv", 5), c("v1", 0, "psv", 0)]].concat();
        let g = build(&o, &k).unwrap();
        assert_eq!(g.order, ["v1", "v2"]);
        assert!(!g.relief[0].in_path && g.feeds == ["s", "flare"]);
        // In a path: its outlet stream is no feed.
        let k = [k, vec![c("psv", 0, "flare", 0)]].concat();
        let g = build(&o, &k).unwrap();
        assert!(g.relief[0].in_path && g.feeds == ["s"]);
    }
}
