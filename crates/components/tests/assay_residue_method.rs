//! D154 Q-E3 (coordinator's ruling: decide by independent evidence; the default is Twu since D165): the D48 defaults (Kesler-Lee Tc, Pc; Lee-Kesler
//! omega) against Twu 1984 (Tc, Pc; Lee-Kesler omega) on the heaviest compounds with measured critical constants in
//! hand. This is method selection on a set not used for anything else in the engine; the numbers are pinned here so
//! the selection is reproducible.
//!
//! Reference Tc, Pc: IUPAC recommended values, Ambrose and Tsonopoulos 1995 (J. Chem. Eng. Data 40, Table 1 p. 532:
//! n-C16 to n-C22) and Tsonopoulos and Ambrose 1995 (ibid., Table 1 p. 548: the heavy aromatics with a recommended Pc
//! and a Tb and SG in [R05] Table 2.1). Input Tb, SG and the omega reference: Riazi 2005 [R05] Table 2.1 (p. 38 n-alkanes,
//! p. 40 aromatics; data source API-TDB). Values transcribed from page images.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_components::{Characterisation, HypotheticalSpec, OmegaMethod, PseudoMethod, characterise};

/// (name, Tb C [R05], SG [R05], M, Tc K IUPAC, u(Tc) K, Pc MPa IUPAC, u(Pc) MPa, omega [R05]).
/// One row of the set.
type Row = (&'static str, f64, f64, f64, f64, f64, f64, f64, f64);

const SET: [Row; 10] = [
    ("n-hexadecane", 286.9, 0.7730, 226.446, 723.0, 2.0, 1.40, 0.2, 0.7174),
    ("n-heptadecane", 302.2, 0.7752, 240.473, 736.0, 2.0, 1.34, 0.2, 0.7697),
    ("n-octadecane", 316.7, 0.7841, 254.500, 747.0, 3.0, 1.29, 0.2, 0.8114),
    ("n-nonadecane", 329.9, 0.7880, 268.527, 755.0, 8.0, 1.16, 0.2, 0.8522),
    ("n-eicosane", 343.8, 0.7890, 282.553, 768.0, 8.0, 1.07, 0.2, 0.9069),
    ("n-heneicosane", 356.5, 0.7954, 296.580, 778.0, 8.0, 1.03, 0.2, 0.9420),
    ("n-docosane", 368.6, 0.7981, 310.607, 786.0, 8.0, 0.98, 0.2, 0.9722),
    ("naphthalene", 218.0, 1.0281, 128.17352, 748.4, 0.5, 4.05, 0.05, 0.3022),
    (
        "1-methylnaphthalene",
        244.7,
        1.0242,
        142.2004,
        772.0,
        1.0,
        3.60,
        0.1,
        0.3478,
    ),
    (
        "diphenylmethane",
        264.3,
        1.0101,
        168.23828,
        760.0,
        8.0,
        2.71,
        0.3,
        0.4615,
    ),
];

/// (AAD, max) of Tc in K, Pc in %, omega, over `rows`.
fn stats(critical: PseudoMethod, rows: &[Row]) -> [(f64, f64); 3] {
    let how = Characterisation {
        critical,
        omega: OmegaMethod::LeeKesler,
    };
    let mut out = [(0.0, 0.0f64); 3];
    for &(name, tb, sg, m, tc, _, pc, _, w) in rows {
        let spec = HypotheticalSpec {
            name: name.into(),
            nbp: Some(tb + 273.15),
            sg: Some(sg),
            molar_mass: Some(m),
            ..Default::default()
        };
        let c = characterise(&spec, how, 1).unwrap().compound;
        let dev = [
            (c.tc.value - tc).abs(),
            (c.pc.value / 1e6 / pc - 1.0).abs() * 100.0,
            (c.omega.value - w).abs(),
        ];
        for (o, d) in out.iter_mut().zip(dev) {
            o.0 += d / rows.len() as f64;
            o.1 = o.1.max(d);
        }
    }
    out
}

fn pinned(got: [(f64, f64); 3], want: [(f64, f64); 3]) {
    let tol = [0.05, 0.05, 0.0005];
    for ((g, w), t) in got.iter().zip(want).zip(tol) {
        assert!((g.0 - w.0).abs() < t && (g.1 - w.1).abs() < t, "{got:?} vs {want:?}");
    }
}

#[test]
/// The omega columns since D165: Lee-Kesler 1975 at every Tb/Tc (four of the ten compounds lie above 0.8).
fn d48_defaults_against_twu_on_heavy_compounds() {
    // All ten: [Tc K, Pc %, omega] as (AAD, max).
    pinned(
        stats(PseudoMethod::LeeKesler, &SET),
        [(9.28, 14.34), (7.04, 13.14), (0.0367, 0.0572)],
    );
    pinned(
        stats(PseudoMethod::Twu, &SET),
        [(5.18, 17.58), (4.96, 16.56), (0.0212, 0.0383)],
    );
    // n-alkanes: Twu's n-paraffin reference was fitted to n-alkane data, so this part is not independent of Twu.
    pinned(
        stats(PseudoMethod::LeeKesler, &SET[..7]),
        [(8.48, 10.97), (6.56, 10.21), (0.0409, 0.0572)],
    );
    pinned(
        stats(PseudoMethod::Twu, &SET[..7]),
        [(1.74, 3.30), (3.19, 5.16), (0.0148, 0.0259)],
    );
    // The heavy aromatics: independent of both fits.
    pinned(
        stats(PseudoMethod::LeeKesler, &SET[7..]),
        [(11.12, 14.34), (8.17, 13.14), (0.0270, 0.0339)],
    );
    pinned(
        stats(PseudoMethod::Twu, &SET[7..]),
        [(13.21, 17.58), (9.10, 16.56), (0.0360, 0.0383)],
    );
}
