use super::*;
use fs_unitops::fluid::StateSpec;
use fs_unitops::fluid::steam::SteamFluid;
use fs_unitops::spec::SpecSet;
use fs_unitops::stream::FlowSpec;
use fs_unitops::unit::UnitDef;
use std::cell::Cell;

type Named = (&'static str, ObjectKind, Object);

fn stream(id: &'static str, feed: bool) -> Named {
    let f = || {
        Object::Feed(Feed {
            z: vec![1.0],
            spec: StateSpec::Pt { p: 5e6, t: 560.0 },
            flow: Some(FlowSpec::Mass(2.0)),
        })
    };
    (id, ObjectKind::MaterialStream, if feed { f() } else { Object::Other })
}

fn unit(id: &'static str, kind: ObjectKind, p: f64) -> Named {
    let def = UnitDef {
        id: id.into(),
        kind,
        specs: SpecSet::new([("outletPressure".to_string(), p)].into()),
        refs: Default::default(),
        curve: None,
        pipe_sections: Vec::new(),
    };
    (id, kind, Object::Unit(kind, registry::build(def)))
}

fn valve(id: &'static str, p: f64) -> Named {
    unit(id, ObjectKind::Valve, p)
}

fn sheet<'a>(
    fluid: &'a SteamFluid,
    objects: Vec<Named>,
    joined: &[(&str, &str)],
) -> (Vec<&'static str>, Flowsheet<'a>) {
    let connections: Vec<Connection> = joined
        .iter()
        .map(|(a, b)| Connection {
            from: a,
            from_port: 0,
            to: b,
            to_port: 0,
        })
        .collect();
    let kinds: Vec<(&str, ObjectKind)> = objects.iter().map(|o| (o.0, o.1)).collect();
    let graph = graph::build(&kinds, &connections).unwrap();
    let names = objects.iter().map(|o| o.0).collect();
    let fs = Flowsheet {
        fluid,
        objects: objects.into_iter().map(|o| o.2).collect(),
        graph,
        p_atm: 101_325.0,
    };
    (names, fs)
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
    let (names, fs) = sheet(&f, o, &j);
    let s = solve(&fs, &SolveOptions::default());
    let solved: Vec<&str> = (names.iter().zip(&s.streams))
        .filter_map(|(n, s)| s.as_ref().map(|_| *n))
        .collect();
    assert_eq!(solved, ["s", "a", "t", "d", "u"]);
    assert_eq!(s.outlets.iter().map(|&i| names[i]).collect::<Vec<_>>(), ["a", "d"]);
    let of = |id: &str| s.units[names.iter().position(|n| *n == id).unwrap()].as_ref();
    assert!(matches!(of("v1"), Some(UnitOutcome::Solved { .. })));
    assert!(matches!(of("v2"), Some(UnitOutcome::Failed(UnitError::Spec(_)))));
    assert_eq!(of("k"), Some(&UnitOutcome::Failed(UnitError::NotBuilt("M6-4"))));
    assert!(of("v3").is_none() && !s.timed_out);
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
        &sheet(&f, o, &[("s", "v1"), ("v1", "a"), ("a", "v2"), ("v2", "b")]).1,
        &SolveOptions::default(),
    );
    let (a, b) = (s.streams[0].as_ref().unwrap(), s.streams[4].as_ref().unwrap());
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
        &sheet(&f, o, &[("v1", "a"), ("a", "v2"), ("v2", "b"), ("b", "v1")]).1,
        &SolveOptions::default(),
    );
    assert!(s.streams.iter().all(Option::is_none) && s.units.iter().all(Option::is_none));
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
        sheet(&f, o, &[("s", "v1"), ("v1", "a"), ("a", "v2"), ("v2", "b")]).1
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
        assert_eq!(s.streams.iter().flatten().count(), allowed.min(3));
        for (st, whole) in s.streams.iter().zip(&all.streams) {
            assert!(st.is_none() || st == whole);
        }
    }
}
