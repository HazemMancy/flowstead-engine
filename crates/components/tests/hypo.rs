//! Hypothetical components (task M1-10). Done-when of docs/STATUS.md: n-decane rebuilt from its NBP, SG and MW
//! gives Tc within 1 %, Pc within 3 % and omega within 0.03 of the database values.
#![allow(clippy::unwrap_used, clippy::panic, clippy::float_cmp, reason = "test file")]

use fs_components::{
    Characterisation, ComponentSet, Database, HypotheticalError, HypotheticalSpec, OmegaMethod, Origin, PseudoMethod,
    characterise, estimate_hypotheticals,
};
use fs_numerics::math;

/// n-decane SG at 60 F / 60 F: density of n-decane (Lemmon and Span 2006) over that of water (IAPWS-95) at
/// 288.7056 K and 101.325 kPa, both via CoolProp 8.0.0 (733.86371 / 999.01708 kg/m3), 2026-11-13.
const DECANE_SG: f64 = 0.734_585_751_087_858_6;

fn decane_spec() -> HypotheticalSpec {
    let c = Database::builtin().find("n-decane").unwrap();
    HypotheticalSpec {
        name: "C10*".into(),
        nbp: Some(c.tb.unwrap().value),
        molar_mass: Some(c.molar_mass.value * 1e3),
        sg: Some(DECANE_SG),
        ..Default::default()
    }
}

const ALL: [(PseudoMethod, OmegaMethod); 6] = [
    (PseudoMethod::RiaziDaubert, OmegaMethod::LeeKesler),
    (PseudoMethod::LeeKesler, OmegaMethod::LeeKesler),
    (PseudoMethod::Twu, OmegaMethod::LeeKesler),
    (PseudoMethod::RiaziDaubert, OmegaMethod::Edmister),
    (PseudoMethod::LeeKesler, OmegaMethod::Edmister),
    (PseudoMethod::Twu, OmegaMethod::Edmister),
];

#[test]
fn n_decane_rebuilt_from_nbp_sg_mw() {
    let db = Database::builtin().find("n-decane").unwrap();
    let (tc0, pc0, w0) = (db.tc.value, db.pc.value, db.omega.value);
    let mut failed = Vec::new();
    for (critical, omega) in ALL {
        let c = characterise(&decane_spec(), Characterisation { critical, omega }, 0).unwrap();
        let p = &c.properties;
        let dtc = p.critical_temperature / tc0 - 1.0;
        let dpc = p.critical_pressure / pc0 - 1.0;
        let dw = p.acentric_factor - w0;
        println!(
            "{critical:?} / {omega:?}: Tc {:.2} K ({:+.2} %), Pc {:.0} Pa ({:+.2} %), omega {:.4} ({:+.4}), \
             Vc {:.4} m3/kmol, MW from correlation {:?}",
            p.critical_temperature,
            100.0 * dtc,
            p.critical_pressure,
            100.0 * dpc,
            p.acentric_factor,
            dw,
            p.critical_volume,
            p.estimated
        );
        // Riazi-Daubert meets the Tc and Pc bands, but its lower Pc and higher Tc give an omega 0.047 (Lee-Kesler)
        // or 0.054 (Edmister) low: recorded, not hidden by a wider band (D43).
        let omega_ok = if critical == PseudoMethod::RiaziDaubert {
            dw > -0.06 && dw < -0.04
        } else {
            dw.abs() < 0.03
        };
        if !(dtc.abs() < 0.01 && dpc.abs() < 0.03 && omega_ok) {
            failed.push(format!("{critical:?}/{omega:?}"));
        }
        assert!(
            (p.critical_volume / (db.vc.unwrap().value * 1e3) - 1.0).abs() < 0.05,
            "Vc {}",
            p.critical_volume
        );
        // MW was given, so it is not estimated and the compound keeps it.
        assert!((c.compound.molar_mass.value - db.molar_mass.value).abs() < 1e-12);
        assert_eq!(c.compound.molar_mass.source, "user");
    }
    assert!(failed.is_empty(), "outside the bands: {failed:?}");
}

/// Without MW, each method's MW correlation estimates it: Riazi-Daubert and Twu within 3 % of 142.28 for
/// n-decane; Kesler-Lee +7.9 %, pinned. Its coefficients agree with two secondary sources (D47); +7.9 % is within
/// the correlation's own accuracy (Riazi 2005, Table 2.14: 8.2 % average deviation over 625 fractions).
#[test]
fn molar_mass_estimates_for_n_decane() {
    for critical in [PseudoMethod::RiaziDaubert, PseudoMethod::LeeKesler, PseudoMethod::Twu] {
        let spec = HypotheticalSpec {
            molar_mass: None,
            ..decane_spec()
        };
        let p = characterise(
            &spec,
            Characterisation {
                critical,
                omega: OmegaMethod::LeeKesler,
            },
            0,
        )
        .unwrap()
        .properties;
        let d = p.molecular_weight / 142.28168 - 1.0;
        println!("{critical:?}: MW {:.3} ({:+.2} %)", p.molecular_weight, 100.0 * d);
        if critical == PseudoMethod::LeeKesler {
            // The correlation's own deviation for n-decane, recorded (D43, D47); coefficients confirmed.
            assert!((d - 0.0792).abs() < 0.001, "Kesler-Lee MW changed: {d:+.4}");
        } else {
            assert!(d.abs() < 0.03, "{critical:?}: {}", p.molecular_weight);
        }
        assert!(p.estimated.iter().any(|e| e.starts_with("molar mass")));
    }
}

/// Given MW and SG only, Tb is solved from the MW correlation and reproduces it.
#[test]
fn boiling_point_solved_from_molar_mass() {
    for critical in [PseudoMethod::RiaziDaubert, PseudoMethod::LeeKesler, PseudoMethod::Twu] {
        let how = Characterisation {
            critical,
            omega: OmegaMethod::LeeKesler,
        };
        let spec = HypotheticalSpec {
            nbp: None,
            ..decane_spec()
        };
        let c = characterise(&spec, how, 0).unwrap();
        let tb = c.properties.normal_boiling_point;
        println!("{critical:?}: Tb from MW {tb:.2} K (database 447.27)");
        // Kesler-Lee's MW is 7.9 % high for n-decane, so its Tb from MW is low (431 K); the others within 5 K.
        let band = if critical == PseudoMethod::LeeKesler { 20.0 } else { 5.0 };
        assert!((tb - 447.27).abs() < band, "{critical:?}: {tb}");
        // Forward again from that Tb: the correlation gives the MW back.
        let fwd = characterise(
            &HypotheticalSpec {
                nbp: Some(tb),
                molar_mass: None,
                ..decane_spec()
            },
            how,
            0,
        )
        .unwrap();
        let mw = Database::builtin().find("n-decane").unwrap().molar_mass.value * 1e3;
        assert!((fwd.properties.molecular_weight / mw - 1.0).abs() < 1e-10);
        assert!(
            c.properties
                .estimated
                .iter()
                .any(|e| e.starts_with("normal boiling point"))
        );
    }
}

#[test]
fn given_values_override_and_sources_are_recorded() {
    let spec = HypotheticalSpec {
        tc: Some(620.0),
        omega: Some(0.5),
        ..decane_spec()
    };
    let c = characterise(&spec, Characterisation::default(), 3).unwrap();
    assert_eq!(c.compound.tc.value, 620.0);
    assert_eq!(c.compound.tc.source, "user");
    assert_eq!(c.compound.omega.value, 0.5);
    assert_eq!(c.compound.pc.source, "twu-1984");
    assert_eq!(c.compound.vc.unwrap().source, "twu-1984");
    assert_eq!(c.compound.origin, Origin::Hypothetical);
    assert_eq!(c.compound.id.0, u32::MAX - 3);
    assert!(c.estimated.iter().all(|e| e.property != "critical temperature"));
    // Without SG it comes from Watson K = 12, and says so.
    let p = characterise(
        &HypotheticalSpec {
            sg: None,
            ..decane_spec()
        },
        Characterisation::default(),
        0,
    )
    .unwrap()
    .properties;
    assert!((p.watson_k - 12.0).abs() < 1e-12);
    assert!(p.estimated.contains(&"specific gravity (watson-k-12)".to_string()));
}

#[test]
fn bad_input_is_a_typed_error() {
    let none = HypotheticalSpec {
        name: "X".into(),
        sg: Some(0.8),
        ..Default::default()
    };
    let r = estimate_hypotheticals(
        &[
            none,
            HypotheticalSpec {
                nbp: Some(-1.0),
                ..decane_spec()
            },
        ],
        Characterisation::default(),
    );
    assert!(matches!(r[0], Err(HypotheticalError::NeedNbpOrMolarMass { .. })));
    assert!(matches!(r[1], Err(HypotheticalError::Invalid { .. })));
}

#[test]
fn a_hypothetical_joins_a_component_set() {
    let mut set = ComponentSet::from_names(Database::builtin(), &["Methane", "n-decane"]).unwrap();
    let c = characterise(&decane_spec(), Characterisation::default(), 0).unwrap();
    set.push_hypothetical(c.compound.clone()).unwrap();
    assert_eq!(set.len(), 3);
    assert_eq!(set.index_of("C10*"), Some(2));
    assert!(set.push_hypothetical(c.compound).is_err(), "duplicate name accepted");
}

/// Pure hydrocarbons: (name, family, NBP K, SG 60 F / 60 F, MW kg/kmol). NBP, MW and the liquid density at
/// 288.7056 K, 101.325 kPa are from the compound's reference equation of state via CoolProp 8.0.0 (2026-11-14);
/// SG is that density over water's (IAPWS-95, 999.01708 kg/m3).
const PURE: [(&str, &str, f64, f64, f64); 15] = [
    ("n-hexane", "paraffin", 341.865_616_6, 0.664_035_665_1, 86.17536),
    ("n-heptane", "paraffin", 371.533_276_7, 0.688_225_778_5, 100.202),
    ("n-octane", "paraffin", 398.793_755_1, 0.706_881_439_4, 114.229),
    ("n-nonane", "paraffin", 423.912_994_4, 0.722_238_207_6, 128.2551),
    ("n-decane", "paraffin", 447.270_171_7, 0.734_585_751_1, 142.28168),
    ("n-undecane", "paraffin", 468.933_720_5, 0.744_431_847_5, 156.30826),
    ("n-dodecane", "paraffin", 489.441_528_0, 0.753_476_763_2, 170.33484),
    ("benzene", "aromatic", 353.216_350_6, 0.884_423_261_0, 78.1118),
    ("toluene", "aromatic", 383.745_701_5, 0.871_876_414_2, 92.13842),
    ("ethylbenzene", "aromatic", 409.314_171_2, 0.871_625_344_9, 106.165),
    ("o-xylene", "aromatic", 417.520_969_4, 0.884_837_039_7, 106.165),
    ("m-xylene", "aromatic", 412.213_947_9, 0.868_863_091_0, 106.165),
    ("p-xylene", "aromatic", 411.470_417_0, 0.865_767_528_3, 106.165),
    ("cyclopentane", "naphthene", 322.399_837_6, 0.750_473_613_3, 70.1329),
    ("cyclohexane", "naphthene", 353.864_939_2, 0.783_616_330_2, 84.15948),
];

/// Single-carbon-number petroleum fractions C6 to C20: (carbon number, average NBP degR, SG, MW), generalized
/// properties after Katz and Firoozabadi (1978) as tabulated by Whitson and Brule, Phase Behavior, SPE Monograph
/// 20 (2000), Table 5.2. C21 and above are left out: their molecular weights in that table were extended with a
/// correlation, so they are not independent references.
const SCN: [(u32, f64, f64, f64); 15] = [
    (6, 606.7, 0.690, 84.0),
    (7, 657.1, 0.727, 96.0),
    (8, 701.7, 0.749, 107.0),
    (9, 747.6, 0.768, 121.0),
    (10, 790.1, 0.782, 134.0),
    (11, 828.6, 0.793, 147.0),
    (12, 866.6, 0.804, 161.0),
    (13, 900.6, 0.815, 175.0),
    (14, 935.2, 0.826, 190.0),
    (15, 970.5, 0.836, 206.0),
    (16, 1001.1, 0.843, 222.0),
    (17, 1031.7, 0.851, 237.0),
    (18, 1055.1, 0.856, 251.0),
    (19, 1076.7, 0.861, 263.0),
    (20, 1100.1, 0.866, 275.0),
];

fn mw_from(method: PseudoMethod, nbp: f64, sg: f64) -> f64 {
    let spec = HypotheticalSpec {
        name: "x".into(),
        nbp: Some(nbp),
        sg: Some(sg),
        ..Default::default()
    };
    characterise(
        &spec,
        Characterisation {
            critical: method,
            omega: OmegaMethod::LeeKesler,
        },
        0,
    )
    .unwrap()
    .properties
    .molecular_weight
}

/// Owner's request (2026-11-14, D48): Kesler-Lee against Twu (and Riazi-Daubert 1987) for MW from NBP and SG, by
/// family, against cited reference values. Prints the table; the average absolute deviations are pinned so a
/// change of any coefficient shows.
#[test]
fn mw_correlations_by_family() {
    let methods = [PseudoMethod::LeeKesler, PseudoMethod::Twu, PseudoMethod::RiaziDaubert];
    let mut groups: Vec<(&str, Vec<[f64; 3]>)> = Vec::new();
    for (name, family, nbp, sg, mw) in PURE {
        let d = methods.map(|m| 100.0 * (mw_from(m, nbp, sg) / mw - 1.0));
        println!(
            "{name:14} {family:10} KL {:+6.2} %  Twu {:+6.2} %  RD87 {:+6.2} %",
            d[0], d[1], d[2]
        );
        match groups.iter_mut().find(|g| g.0 == family) {
            Some(g) => g.1.push(d),
            None => groups.push((family, vec![d])),
        }
    }
    let mut scn = Vec::new();
    for (n, tb_r, sg, mw) in SCN {
        let d = methods.map(|m| 100.0 * (mw_from(m, tb_r / 1.8, sg) / mw - 1.0));
        println!(
            "SCN C{n:<10} {:10} KL {:+6.2} %  Twu {:+6.2} %  RD87 {:+6.2} %",
            "fraction", d[0], d[1], d[2]
        );
        scn.push(d);
    }
    groups.push(("SCN C6-C20", scn));
    let mut aad = Vec::new();
    for (family, ds) in &groups {
        let a: [f64; 3] = core::array::from_fn(|k| ds.iter().map(|d| d[k].abs()).sum::<f64>() / ds.len() as f64);
        println!(
            "AAD {family:12} n = {:2}: KL {:.2} %  Twu {:.2} %  RD87 {:.2} %",
            ds.len(),
            a[0],
            a[1],
            a[2]
        );
        aad.push((*family, a));
    }
    // Average absolute deviations, % (Kesler-Lee, Twu, Riazi-Daubert), as found on 2026-11-14 (D48).
    let pinned = [
        ("paraffin", [7.503, 0.124, 1.138]),
        ("aromatic", [5.289, 1.285, 4.241]),
        ("naphthene", [2.253, 2.267, 7.451]),
        ("SCN C6-C20", [4.080, 3.628, 1.169]),
    ];
    for ((family, a), (pf, pa)) in aad.iter().zip(pinned) {
        assert_eq!(*family, pf);
        for k in 0..3 {
            assert!(
                (a[k] - pa[k]).abs() < 2e-3,
                "{family} method {k}: {} vs {}",
                a[k],
                pa[k]
            );
        }
    }
}

/// DQ-3 (DECISIONS D37): a value the user gave is single source; a value from a correlation is estimated.
#[test]
fn hypothetical_values_are_graded() {
    use fs_components::Grade;
    let c = characterise(
        &decane_spec(),
        Characterisation {
            critical: PseudoMethod::LeeKesler,
            omega: OmegaMethod::LeeKesler,
        },
        0,
    )
    .unwrap();
    let k = &c.compound;
    assert_eq!(k.tb.unwrap().grade, Grade::SingleSource);
    assert_eq!(k.molar_mass.grade, Grade::SingleSource);
    for v in [k.tc, k.pc, k.omega, k.vc.unwrap()] {
        assert_eq!(v.grade, Grade::Estimated, "{v:?}");
        assert_ne!(v.source, "user");
    }
    assert_eq!(k.cp_ig.unwrap().grade, Grade::Estimated);
}

/// D165: along a constant Watson K the default constants run smoothly from 345 K to 1380 K, across the join at 1060 K:
/// Tc, Vc and M rise, Pc falls, omega rises to 1150 K and holds. No step, no refusal, and Tc and Pc above the
/// join carry their own source id.
#[test]
fn default_constants_are_smooth_to_1380_k() {
    for kw in [9.5, 10.5, 11.0, 11.5, 12.0, 12.5, 13.0] {
        let at = |tb: f64| {
            let sg = math::cbrt(tb * 1.8) / kw;
            let spec = HypotheticalSpec {
                name: "cut".into(),
                nbp: Some(tb),
                sg: Some(sg),
                ..Default::default()
            };
            let c = characterise(&spec, Characterisation::default(), 0).unwrap().compound;
            let v = [
                c.tc.value,
                -math::ln(c.pc.value),
                math::ln(c.vc.unwrap().value),
                math::ln(c.molar_mass.value),
                c.omega.value,
            ];
            (
                v,
                [
                    c.tc.source,
                    c.pc.source,
                    c.vc.unwrap().source,
                    c.molar_mass.source,
                    c.omega.source,
                ],
            )
        };
        let (mut last, _) = at(345.0);
        for tb in 346..=1380 {
            let (v, src) = at(f64::from(tb));
            for i in 0..5 {
                // Twu's Vc stops rising at 1374 K for Kw 12.5.
                if i == 2 && tb > 1300 {
                    continue;
                }
                let d = v[i] - last[i];
                let held = i == 4 && tb > 1150;
                let most = if i == 0 { 2.0 } else { 0.03 };
                assert!(
                    d > if held { -1e-9 } else { 0.0 } && d < most,
                    "Kw {kw}, Tb {tb}, value {i}: step {d}"
                );
            }
            for (i, s) in src.iter().enumerate() {
                let want = match (i, tb) {
                    (4, 1151..) => fs_components::LK75_HELD,
                    (4, _) => "lee-kesler-1975",
                    (0 | 1, 1061..) => fs_components::TWU84_CONTINUED,
                    _ => "twu-1984",
                };
                assert_eq!(*s, want, "Kw {kw}, Tb {tb}, value {i}");
            }
            last = v;
        }
    }
}
