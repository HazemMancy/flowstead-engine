//! The flowsheet as a graph: which stream joins which units, what cannot be a flowsheet, and the order of calculation
//! (docs/M6-DESIGN.md 11.2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Units are the nodes, material streams the edges. A relief valve only marks what it protects: it and its connections are taken out
//! before the checks, as the app does. Objects are named by their place in the request.

use fs_unitops::registry;
use fs_unitops::unit::{ObjectKind, Port, PortKind, Side, find_port};
use std::collections::BTreeMap;
use std::fmt;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Connection<'a> {
    pub from: &'a str,
    pub from_port: i32,
    pub to: &'a str,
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
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Relief {
    pub object: usize,
    /// It has an outlet stream: it was drawn into a flow path, which is an error.
    pub in_path: bool,
}

/// The material streams of one unit, by position in the list of its ports in the order of their numbers.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct UnitStreams {
    pub inlets: Vec<Option<usize>>,
    pub outlets: Vec<Option<usize>>,
    /// A required inlet has no stream.
    pub open_inlet: bool,
}

#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Graph {
    /// Material streams that nothing feeds, in the order of the request.
    pub feeds: Vec<usize>,
    /// Units in the order of calculation. One in a loop, or fed by one, is not in it.
    pub order: Vec<usize>,
    /// By object; `None` for what is no unit.
    pub units: Vec<Option<UnitStreams>>,
    pub relief: Vec<Relief>,
}

/// One end of a connection at a unit.
struct End {
    unit: usize,
    port: i32,
    side: Side,
    stream: usize,
}

type Objects<'a> = [(&'a str, ObjectKind)];

fn side_name(s: Side) -> &'static str {
    match s {
        Side::Inlet => "inlet",
        Side::Outlet => "outlet",
    }
}

impl End {
    /// The unit must have the port, and the port must be for this kind of stream.
    fn check_port(&self, o: &Objects) -> Result<(), GraphError> {
        let ((unit, kind), (stream, stream_kind)) = (o[self.unit], o[self.stream]);
        let (side, number) = (side_name(self.side), self.port);
        let Some(m) = registry::module(kind) else {
            return Ok(());
        };
        let Some(port) = find_port(m.ports, self.side, number) else {
            return Err(GraphError(format!(
                "'{unit}' has no {side} port {number}, to which stream '{stream}' is connected"
            )));
        };
        let (is, wants) = match (stream_kind, port.kind) {
            (ObjectKind::EnergyStream, PortKind::Material) => ("an energy stream", "a material stream"),
            (ObjectKind::MaterialStream, PortKind::Energy) => ("a material stream", "an energy stream"),
            _ => return Ok(()),
        };
        Err(GraphError(format!(
            "'{stream}' is {is}, and {side} port {number} of '{unit}' ({}) takes {wants}",
            port.label
        )))
    }
}

/// Builds the graph of the objects (id and type, in the order of the request; no id twice), or says what is wrong with it.
///
/// Refused: an id that does not exist, two units joined without a stream, a port the unit does not have, a stream on a port of the other
/// kind, a material stream with two sources or two consumers, two streams on one port. A flowsheet that is only unfinished (a unit
/// without an inlet, a stream joined to nothing) is not refused.
pub fn build(objects: &Objects, connections: &[Connection]) -> Result<Graph, GraphError> {
    let at: BTreeMap<&str, usize> = objects.iter().enumerate().map(|(i, (id, _))| (*id, i)).collect();
    let place = |id: &str| at.get(id).copied();
    let is_relief = |i: Option<usize>| i.is_some_and(|i| objects[i].1 == ObjectKind::ReliefValve);
    let mut ends = Vec::with_capacity(connections.len());
    // Whatever feeds it, a stream that something feeds is not specified by itself: a relief valve's outlet too.
    let mut fed = vec![false; objects.len()];
    let mut relief_outlet = vec![false; objects.len()];
    for c in connections {
        let (from, to) = (place(c.from), place(c.to));
        if let Some(i) = to {
            fed[i] = true;
        }
        if is_relief(from) || is_relief(to) {
            if let Some(i) = from {
                relief_outlet[i] = true;
            }
        } else if let Some(end) = end(objects, c, from, to)? {
            end.check_port(objects)?;
            ends.push(end);
        }
    }
    check_streams(objects, &ends)?;
    let of = |kind: ObjectKind| (0..objects.len()).filter(move |&i| objects[i].1 == kind);
    let feeds: Vec<usize> = of(ObjectKind::MaterialStream).filter(|&i| !fed[i]).collect();
    let units: Vec<Option<UnitStreams>> = (0..objects.len()).map(|i| unit(objects, &ends, i)).collect();
    Ok(Graph {
        order: order(&feeds, &units),
        feeds,
        units,
        relief: of(ObjectKind::ReliefValve)
            .map(|i| Relief {
                object: i,
                in_path: relief_outlet[i],
            })
            .collect(),
    })
}

/// The end of a connection at its unit; `None` for one that joins no stream to a unit.
fn end(o: &Objects, c: &Connection, from: Option<usize>, to: Option<usize>) -> Result<Option<End>, GraphError> {
    let known = |i: Option<usize>, id: &str| {
        i.ok_or_else(|| {
            GraphError(format!(
                "the connection from '{}' to '{}' names '{id}', which is not an object of this flowsheet",
                c.from, c.to
            ))
        })
    };
    let (from, to) = (known(from, c.from)?, known(to, c.to)?);
    let (a, b) = (o[from].1, o[to].1);
    // Set, Adjust and controller refer to their objects by name and stand in no path.
    if a.is_logic() || b.is_logic() {
        return Ok(None);
    }
    match (a.is_stream(), b.is_stream()) {
        (true, false) => Ok(Some(End {
            unit: to,
            port: c.to_port,
            side: Side::Inlet,
            stream: from,
        })),
        (false, true) => Ok(Some(End {
            unit: from,
            port: c.from_port,
            side: Side::Outlet,
            stream: to,
        })),
        (false, false) => Err(GraphError(format!(
            "'{}' and '{}' are joined directly: a stream must be between two units",
            c.from, c.to
        ))),
        // A stream joined to a stream carries nothing; the second is not calculated.
        (true, true) => Ok(None),
    }
}

fn check_streams(o: &Objects, ends: &[End]) -> Result<(), GraphError> {
    for (k, e) in ends.iter().enumerate() {
        let id = |i: usize| o[i].0;
        for q in ends[..k].iter().filter(|q| q.side == e.side) {
            if q.stream == e.stream && o[e.stream].1 == ObjectKind::MaterialStream {
                let what = match e.side {
                    Side::Inlet => "consumers",
                    Side::Outlet => "sources",
                };
                return Err(GraphError(format!(
                    "stream '{}' has two {what}, '{}' and '{}': a stream joins one outlet to one inlet",
                    id(e.stream),
                    id(q.unit),
                    id(e.unit)
                )));
            }
            if (q.unit, q.port) == (e.unit, e.port) {
                return Err(GraphError(format!(
                    "streams '{}' and '{}' are both on {} port {} of '{}': a port takes one stream",
                    id(q.stream),
                    id(e.stream),
                    side_name(e.side),
                    e.port,
                    id(e.unit)
                )));
            }
        }
    }
    Ok(())
}

/// The streams of object `i` if it is a unit.
fn unit(o: &Objects, ends: &[End], i: usize) -> Option<UnitStreams> {
    let kind = o[i].1;
    if kind.is_stream() || kind.is_logic() || kind == ObjectKind::ReliefValve {
        return None;
    }
    let ports: &[Port] = registry::module(kind).map_or(&[], |m| m.ports);
    // Every material port the unit has, and those of a list without end that are in use.
    let list = |side: Side| -> Vec<(i32, Option<usize>)> {
        let mut all: Vec<(i32, Option<usize>)> = ends
            .iter()
            .filter(|e| e.unit == i && e.side == side && o[e.stream].1 == ObjectKind::MaterialStream)
            .map(|e| (e.port, Some(e.stream)))
            .collect();
        for p in ports.iter().filter(|p| p.side == side && p.kind == PortKind::Material) {
            if !all.iter().any(|(n, _)| *n == i32::from(p.index)) {
                all.push((i32::from(p.index), None));
            }
        }
        all.sort_unstable_by_key(|(n, _)| *n);
        all
    };
    let inlets = list(Side::Inlet);
    let open_inlet = inlets
        .iter()
        .any(|(n, s)| s.is_none() && find_port(ports, Side::Inlet, *n).is_some_and(|p| p.required));
    let streams = |l: Vec<(i32, Option<usize>)>| l.into_iter().map(|(_, s)| s).collect();
    Some(UnitStreams {
        inlets: streams(inlets),
        outlets: streams(list(Side::Outlet)),
        open_inlet,
    })
}

/// The order of calculation without loops: the objects are gone through in the order of the request, again and again, and each unit whose
/// inlets are all known by then is next. It is an order in which everything is calculated after what it needs, and the same for the same
/// request.
fn order(feeds: &[usize], units: &[Option<UnitStreams>]) -> Vec<usize> {
    let mut known = vec![false; units.len()];
    feeds.iter().for_each(|&i| known[i] = true);
    let mut left: Vec<(usize, &UnitStreams)> = units
        .iter()
        .enumerate()
        .filter_map(|(i, u)| u.as_ref().filter(|u| !u.open_inlet).map(|u| (i, u)))
        .collect();
    let mut order = Vec::with_capacity(left.len());
    loop {
        let before = left.len();
        left.retain(|(i, u)| {
            let ready = u.inlets.iter().flatten().all(|&s| known[s]);
            if ready {
                u.outlets.iter().flatten().for_each(|&s| known[s] = true);
                order.push(*i);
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

    fn c<'a>(from: &'a str, from_port: i32, to: &'a str, to_port: i32) -> Connection<'a> {
        Connection {
            from,
            from_port,
            to,
            to_port,
        }
    }

    fn named<'a>(o: &[(&'a str, ObjectKind)], list: &[usize]) -> Vec<&'a str> {
        list.iter().map(|&i| o[i].0).collect()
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

    fn train() -> Vec<Connection<'static>> {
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
        assert_eq!(named(&TRAIN, &g.feeds), ["s"]);
        assert_eq!(named(&TRAIN, &g.order), ["v1", "v2"]);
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
        assert_eq!(named(&o, &build(&o, &k).unwrap().order), ["v1", "v2", "v3"]);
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
        assert_eq!(named(&o, &g.feeds), ["s"]);
    }

    #[test]
    fn unfinished_flowsheets_are_not_refused() {
        let o = [("s", MaterialStream), ("v", Valve), ("q", EnergyStream), ("m", Mixer)];
        let g = build(&o, &[]).unwrap();
        assert!(g.order.is_empty() && g.units[1].as_ref().unwrap().open_inlet);
        assert_eq!(named(&o, &g.feeds), ["s"]);
        // Optional inlets may stay open, and a mixer has as many as are in use.
        let o = [
            ("a", MaterialStream),
            ("b", MaterialStream),
            ("c", MaterialStream),
            ("m", Mixer),
        ];
        let g = build(&o, &[c("a", 0, "m", 0), c("b", 0, "m", 1), c("c", 0, "m", 7)]).unwrap();
        assert_eq!((g.units[3].as_ref().unwrap().inlets.len(), g.order.len()), (3, 1));
    }

    #[test]
    fn each_refusal_names_its_objects() {
        let with = |k: Connection<'static>| [train(), vec![k]].concat();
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
        assert!(named(&o, &g.feeds).contains(&"x"));
    }

    #[test]
    fn a_relief_valve_is_taken_out_with_its_connections() {
        let o = [&TRAIN[..], &[("psv", ReliefValve), ("flare", MaterialStream)]].concat();
        // On the feed of v1: no second consumer. On a port nobody has, and joined to a unit: not looked at.
        let k = [train(), vec![c("s", 0, "psv", 5), c("v1", 0, "psv", 0)]].concat();
        let g = build(&o, &k).unwrap();
        assert_eq!(named(&o, &g.order), ["v1", "v2"]);
        assert_eq!(named(&o, &g.feeds), ["s", "flare"]);
        assert!(!g.relief[0].in_path);
        // In a path: its outlet stream is no feed.
        let k = [k, vec![c("psv", 0, "flare", 0)]].concat();
        let g = build(&o, &k).unwrap();
        assert!(g.relief[0].in_path);
        assert_eq!(named(&o, &g.feeds), ["s"]);
    }
}
