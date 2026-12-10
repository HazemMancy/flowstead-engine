//! D154 Q-E8 (coordinator's ruling (a)): an assay cut above n-C40's Tb carries carbon number 40 (a label), and its
//! k_ij with CO2, N2 and H2S is the Nishiumi 1988 alkane value from Vc and omega (`kij.rs`, D152), never the
//! not-covered 0; the label does not change the value.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    reason = "test file; the k_ij is compared exactly"
)]

use fs_components::assay::Basis;
use fs_components::assay::curve::{Ends, WorkingCurve};
use fs_components::assay::cut::{CutBy, CutRequest, M_CARBON_NUMBER_CAPPED, cut_curve, tb_of_n_c40};
use fs_components::{ComponentSet, Database};
use fs_thermo::kij::{HydrocarbonKij, KijSource, database_kij, nishiumi_m};

#[test]
fn cuts_above_c40_take_the_vc_omega_kij_with_the_gases() {
    let w = WorkingCurve::build(&[(0.0, 650.0), (50.0, 820.0), (100.0, 1000.0)], Ends::AsGiven, false).unwrap();
    let req = CutRequest {
        name: "vr".into(),
        cuts: CutBy::Count(4),
        bulk_sg: Some(0.98),
        ..Default::default()
    };
    let r = cut_curve(&w, Basis::Volume, &req).unwrap();
    let heavy: Vec<_> = r.cuts.iter().filter(|c| c.tb > tb_of_n_c40()).collect();
    assert!(heavy.len() >= 2, "no cut above n-C40");
    let gases = ["carbon dioxide", "nitrogen", "hydrogen sulfide"];
    let mut set = ComponentSet::from_names(Database::builtin(), &gases).unwrap();
    for c in &heavy {
        let cn = c.compound.carbon_number.as_ref().unwrap();
        assert_eq!((cn.value, cn.source), (40.0, M_CARBON_NUMBER_CAPPED), "{}", c.name);
        set.push_hypothetical(c.compound.clone()).unwrap();
    }
    // The same cuts labelled with Eq. 2.49's own (diverging) carbon number: the k_ij must not change.
    let mut relabelled = ComponentSet::from_names(Database::builtin(), &gases).unwrap();
    for c in &heavy {
        let mut x = c.compound.clone();
        x.carbon_number.as_mut().unwrap().value = 62.0;
        relabelled.push_hypothetical(x).unwrap();
    }
    let table = database_kij(&set, HydrocarbonKij::default()).unwrap();
    let other = database_kij(&relabelled, HydrocarbonKij::default()).unwrap();
    let comps: Vec<_> = set.iter().collect();
    for (g, gas) in gases.iter().enumerate() {
        for j in gases.len()..comps.len() {
            let e = table.entries.iter().find(|e| (e.i, e.j) == (g, j)).unwrap();
            let KijSource::Nishiumi1988Extrapolated { group, carbon_number } = e.source.clone() else {
                panic!("{gas} with {}: {:?}", comps[j].name, e.source);
            };
            assert_eq!(carbon_number, 40);
            let (a, b) = (comps[g], comps[j]);
            let (va, vb) = (a.vc.as_ref().unwrap().value, b.vc.as_ref().unwrap().value);
            let m = nishiumi_m(group, va.max(vb) / va.min(vb), (a.omega.value - b.omega.value).abs()).unwrap();
            assert!(e.k == 1.0 - m && e.k != 0.0, "{gas}: {}", e.k);
            let o = other.entries.iter().find(|o| (o.i, o.j) == (g, j)).unwrap();
            assert_eq!(o.k, e.k, "{gas}: the carbon-number label changed the k_ij");
        }
    }
    assert_eq!(table.not_covered().count(), 0);
}
