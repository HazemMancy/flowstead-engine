use super::*;
use fs_unitops::fluid::StateSpec;
use fs_unitops::fluid::steam::SteamFluid;
use fs_unitops::spec::SpecSet;
use fs_unitops::stream::FlowSpec;
use std::cell::Cell;

fn stream(id: &str, feed: bool) -> Object {
    Object {
        id: id.into(),
        kind: ObjectKind::MaterialStream,
        unit: None,
        feed: feed.then(|| Feed {
            z: vec![1.0],
            spec: StateSpec::Pt { p: 5e6, t: 560.0 },
            flow: Some(FlowSpec::Mass(2.0)),
        }),
    }
}

fn unit(id: &str, kind: ObjectKind, p: f64) -> Object {
    Object {
        id: id.into(),
        kind,
        unit: Some(UnitDef {
            id: id.into(),
            kind,
            specs: SpecSet::new([("outletPressure".to_string(), p)].into()),
            refs: BTreeMap::new(),
            curve: None,
            pipe_sections: Vec::new(),
        }),
        feed: None,
    }
}

fn valve(id: &str, p: f64) -> Object {
    unit(id, ObjectKind::Valve, p)
}

fn sheet<'a>(fluid: &'a SteamFluid, objects: Vec<Object>, joined: &[(&str, &str)]) -> Flowsheet<'a> {
    let connections: Vec<Connection> = joined
        .iter()
        .map(|(a, b)| Connection {
            from: (*a).into(),
            from_port: 0,
            to: (*b).into(),
            to_port: 0,
        })
        .collect();
    let kinds: Vec<(&str, ObjectKind)> = objects.iter().map(|o| (o.id.as_str(), o.kind)).collect();
    let graph = graph::build(&kinds, &connections).unwrap();
    Flowsheet {
        fluid,
        objects,
        graph,
        p_atm: 101_325.0,
    }
}

fn water() -> SteamFluid {
    SteamFluid::new("Water".into())
}

#[test]
fn a_failure_stays_with_its_object_and_what_depends_on_it() {
    let f = water();
    // s: v1 (good) a, v2 (raises the pressure) b, v3 e;  t: v4 (good) d;  u: a pump.
    let o = vec![
        valve("v3", 1e5),
        stream("s", true),
        valve("v1", 3e6),
        stream("a", false),
        valve("v2", 4e6),
        stream("b", false),
        stream("e", false),
        stream("t", true),
        valve("v4", 1e6),
        stream("d", false),
        stream("u", true),
        unit("k", ObjectKind::Pump, 9e6),
        stream("w", false),
    ];
    let j = [
        ("s", "v1"),
        ("v1", "a"),
        ("a", "v2"),
        ("v2", "b"),
        ("b", "v3"),
        ("v3", "e"),
        ("t", "v4"),
        ("v4", "d"),
        ("u", "k"),
        ("k", "w"),
    ];
    let s = solve(&sheet(&f, o, &j), &SolveOptions::default());
    let solved: Vec<&str> = s.streams.keys().map(String::as_str).collect();
    assert_eq!(solved, ["a", "d", "s", "t", "u"]);
    assert_eq!(s.outlets, ["a", "d"]);
    assert!(matches!(s.units["v1"], UnitOutcome::Solved { .. }));
    assert!(matches!(s.units["v2"], UnitOutcome::Failed(UnitError::Spec(_))));
    assert_eq!(s.units["k"], UnitOutcome::Failed(UnitError::NotBuilt("M6-4")));
    assert!(!s.units.contains_key("v3") && !s.timed_out);
}

/// Mass and energy over two valves in series, by the sums of the whole flowsheet.
#[test]
fn feeds_equal_products() {
    let f = water();
    let o = vec![
        stream("s", true),
        valve("v1", 2e6),
        stream("a", false),
        valve("v2", 1e5),
        stream("b", false),
    ];
    let s = solve(
        &sheet(&f, o, &[("s", "v1"), ("v1", "a"), ("a", "v2"), ("v2", "b")]),
        &SolveOptions::default(),
    );
    let (a, b) = (&s.streams["s"], &s.streams["b"]);
    assert_eq!(a.flow(), b.flow());
    let h = |x: &StreamState| x.state().unwrap().h.clone().unwrap();
    assert!((h(a) - h(b)).abs() <= 1e-12 * h(a).abs(), "{} {}", h(a), h(b));
}

#[test]
fn a_loop_is_not_reached() {
    let f = water();
    let o = vec![
        valve("v1", 1e5),
        stream("a", false),
        valve("v2", 1e5),
        stream("b", false),
    ];
    let s = solve(
        &sheet(&f, o, &[("v1", "a"), ("a", "v2"), ("v2", "b"), ("b", "v1")]),
        &SolveOptions::default(),
    );
    assert_eq!(s, Solution::default());
}

#[test]
fn a_deadline_ends_the_solve_and_changes_nothing_before_it() {
    let f = water();
    let make = || {
        let o = vec![
            stream("s", true),
            valve("v1", 2e6),
            stream("a", false),
            valve("v2", 1e5),
            stream("b", false),
        ];
        sheet(&f, o, &[("s", "v1"), ("v1", "a"), ("a", "v2"), ("v2", "b")])
    };
    let all = solve(&make(), &SolveOptions::default());
    for allowed in 0..4 {
        let asked = Cell::new(0);
        let deadline = || {
            asked.set(asked.get() + 1);
            asked.get() > allowed
        };
        let s = solve(
            &make(),
            &SolveOptions {
                deadline: Some(&deadline),
            },
        );
        assert_eq!(s.timed_out, allowed < 3);
        assert_eq!(s.streams.len(), allowed.min(3));
        for (id, st) in &s.streams {
            assert_eq!(st, &all.streams[id]);
        }
    }
}
