//! Bulk Watson K of a mixture of components or pseudo-components, shared by the compositional route (M5A-3,
//! `characterizeFluid`) and the assay route (M5A-2), so both report the same Kw by the same definition
//! (D152 Q-B13).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! [R05] Riazi, Characterization and Properties of Petroleum Fractions, ASTM MNL50 (2005), read from the page
//! images:
//! - Eq. 2.13 (p. 35): Kw = (1.8 Tb)^(1/3) / SG, Tb in K, SG at 15.5 C; "for petroleum fractions Tb is the mean
//!   average boiling point" (p. 35, again p. 121).
//! - Eq. 3.3 (p. 100): MABP = sum of x_i Tb_i with mole fractions.
//! - Eq. 3.4 (p. 101): CABP = (1/1.8) [sum of x_vi (1.8 Tb_i - 459.67)^(1/3)]^3 + 255.37, volume fractions; the
//!   definition is in degrees Fahrenheit (p. 101). The printed 255.37 is 459.67 / 1.8 = 255.3722 rounded; the
//!   exact conversion is used here, so a single component gives CABP = Tb exactly.
//! - Eq. 3.5 (p. 101): MeABP = (MABP + CABP) / 2; "the most useful type of ABP is MeABP, which is recommended for
//!   ... calculation of Watson K" (p. 101).

use fs_numerics::math;

/// Method id of the bulk Watson K.
pub const WATSON_K_MEABP: &str = "riazi-2005-eq-2.13-meabp-eq-3.5";

/// One component of the mixture: normal boiling point (K) with its mole and liquid volume amounts (any
/// consistent scale; each set is normalised).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BulkPart {
    pub tb: f64,
    pub moles: f64,
    pub volume: f64,
}

/// Watson K of one boiling point and specific gravity ([R05] Eq. 2.13).
pub fn watson_k(tb: f64, sg: f64) -> f64 {
    math::cbrt(1.8 * tb) / sg
}

/// Mean average boiling point (K) of the mixture ([R05] Eqs. 3.3-3.5). `None` when the parts are empty, an
/// amount is negative or not finite, a set of amounts sums to zero, or a Tb is not positive and finite.
pub fn meabp(parts: &[BulkPart]) -> Option<f64> {
    let ok = !parts.is_empty()
        && parts.iter().all(|p| {
            p.tb.is_finite()
                && p.tb > 0.0
                && p.moles.is_finite()
                && p.moles >= 0.0
                && p.volume.is_finite()
                && p.volume >= 0.0
        });
    if !ok {
        return None;
    }
    let n: Vec<f64> = parts.iter().map(|p| p.moles).collect();
    let v: Vec<f64> = parts.iter().map(|p| p.volume).collect();
    let (n_total, v_total) = (fs_numerics::sum(&n), fs_numerics::sum(&v));
    if n_total <= 0.0 || v_total <= 0.0 {
        return None;
    }
    let mabp: Vec<f64> = parts.iter().map(|p| p.moles / n_total * p.tb).collect();
    // Degrees Fahrenheit: 1.8 Tb - 459.67; the cube root keeps its sign below 0 F.
    let cabp: Vec<f64> = parts
        .iter()
        .map(|p| p.volume / v_total * math::cbrt(1.8 * p.tb - 459.67))
        .collect();
    let s = fs_numerics::sum(&cabp);
    let cabp = (s * s * s + 459.67) / 1.8;
    Some(0.5 * (fs_numerics::sum(&mabp) + cabp))
}

/// Bulk Watson K: Eq. 2.13 on the mixture's MeABP and bulk specific gravity (D152 Q-B13).
pub fn bulk_watson_k(parts: &[BulkPart], sg_bulk: f64) -> Option<f64> {
    if !(sg_bulk.is_finite() && sg_bulk > 0.0) {
        return None;
    }
    meabp(parts).map(|t| watson_k(t, sg_bulk))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn riazi_example_3_8_kw() {
        // [R05] p. 113: Kw 12.1 and SG 0.74 give Tb = (12.1 x 0.74)^3 / 1.8 = 398.8 K (printed to 0.1 K).
        let kw = watson_k(398.8, 0.74);
        assert!((kw - 12.1).abs() < 0.001, "{kw}");
    }

    #[test]
    fn single_component_meabp_is_tb() {
        for tb in [111.7, 255.372, 371.6, 700.0, 1100.0] {
            let m = meabp(&[BulkPart {
                tb,
                moles: 2.0,
                volume: 3.0,
            }])
            .unwrap();
            assert!((m - tb).abs() <= 1e-12 * tb, "{tb} {m}");
        }
    }

    #[test]
    fn two_parts_by_hand() {
        // 1 mol at 400 K (1 m3) and 1 mol at 600 K (3 m3): MABP 500 K; CABP from the F cube roots weighted 1/4, 3/4.
        let p = [
            BulkPart {
                tb: 400.0,
                moles: 1.0,
                volume: 1.0,
            },
            BulkPart {
                tb: 600.0,
                moles: 1.0,
                volume: 3.0,
            },
        ];
        let f = |t: f64| math::cbrt(1.8 * t - 459.67);
        let s = 0.25 * f(400.0) + 0.75 * f(600.0);
        let cabp = (s * s * s + 459.67) / 1.8;
        let want = 0.5 * (500.0 + cabp);
        assert!((meabp(&p).unwrap() - want).abs() < 1e-9);
        assert!(meabp(&p).unwrap() > 500.0 && cabp < 600.0);
    }

    #[test]
    fn refusals() {
        assert_eq!(meabp(&[]), None);
        assert_eq!(
            meabp(&[BulkPart {
                tb: 300.0,
                moles: 0.0,
                volume: 1.0
            }]),
            None
        );
        assert_eq!(
            meabp(&[BulkPart {
                tb: -1.0,
                moles: 1.0,
                volume: 1.0
            }]),
            None
        );
        assert_eq!(
            bulk_watson_k(
                &[BulkPart {
                    tb: 300.0,
                    moles: 1.0,
                    volume: 1.0
                }],
                0.0
            ),
            None
        );
    }
}
