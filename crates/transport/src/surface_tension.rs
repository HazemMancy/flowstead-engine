//! Surface tension of a hydrocarbon liquid against its equilibrium vapour: Macleod-Sugden with Weinaug-Katz mixing
//! (task M5-4, D145).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Source: Weinaug and Katz, Ind. Eng. Chem. 35 (1943) 239-246, Eq. 6 (p. 244), the mixture form; its pure-component
//! case is Eq. 1 (p. 239, Macleod 1923 as expanded by Sugden 1924). The same form is Pedersen et al. (2024)
//! Eqs. 10.83 and 10.84 (p. 305). Units of the source: surface tension in dyn/cm (= mN/m), densities in g/cm3, so the
//! molar densities in mol/cm3 and the parachor in (mN/m)^(1/4) cm3/mol. Exponent 1/4 (Weinaug and Katz).

use crate::{PhaseState, TransportError, Transported};

/// One component's share of the Weinaug-Katz sum.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ParachorTerm {
    /// Parachor, (mN/m)^(1/4) cm3/mol.
    pub parachor: f64,
    /// Mole fraction in the liquid.
    pub x: f64,
    /// Mole fraction in the vapour.
    pub y: f64,
}

/// The Weinaug-Katz sum S = sum_i P_i (rhoL x_i - rhoV y_i), (mN/m)^(1/4), with the phases' molar densities in
/// mol/m3 (converted to the source's mol/cm3 here). The surface tension is S^4 (mN/m) when S > 0.
pub fn weinaug_katz_sum(terms: &[ParachorTerm], rho_l_molar: f64, rho_v_molar: f64) -> f64 {
    let (dl, dv) = (rho_l_molar * 1e-6, rho_v_molar * 1e-6);
    // Summed in the given order; order invariance is tested to 1e-12 (V061).
    terms.iter().map(|c| c.parachor * (dl * c.x - dv * c.y)).sum()
}

/// Surface tension, N/m, from the sum S (mN/m)^(1/4): S^4 mN/m.
pub fn sigma_from_sum(s: f64) -> f64 {
    let s2 = s * s;
    s2 * s2 * 1e-3
}

const NITROGEN: &str = "7727-37-9";
/// Parachor of pure nitrogen: the mean over 65 to 110 K of what CoolProp 8.0.0's surface tension and densities need (60.3 to 61.4), D178.
pub const NITROGEN_PURE_PARACHOR: f64 = 60.5;

/// Nitrogen's parachor in a liquid with the mole fraction `x` of it: the database value (41, for nitrogen dissolved in oil) at 0, the pure one at
/// 1, linear between (D178). Our own form, no source: neither end serves both, and one value for both phases keeps the tension zero where
/// they meet.
pub fn nitrogen_parachor(dissolved: f64, x: f64) -> f64 {
    dissolved + (NITROGEN_PURE_PARACHOR - dissolved) * x
}

const METHOD: &str = "surface tension (Macleod-Sugden, Weinaug-Katz mixing)";

/// Surface tension, N/m, of a liquid phase against its equilibrium vapour by Weinaug-Katz Eq. 6, with each phase's
/// reported density (D141 Q4). Every component present in either phase needs a parachor; else refused with the
/// compound named (D141 Q9), unless it is a trace in both phases: then left out, with a warning (D177). No validity range is stated by the sources, so none is warned (D145 Q3a). A sum <= 0
/// (phases indistinguishable or near-critical) gives 0 with a warning (D145 Q3b).
pub fn macleod_sugden(liquid: &PhaseState, vapour: &PhaseState) -> Result<Transported, TransportError> {
    let n = liquid.components.len();
    if vapour.components.len() != n || liquid.x.len() != n || vapour.x.len() != n {
        return Err(TransportError::Refused(format!(
            "{METHOD}: the liquid and vapour phases have different component lists"
        )));
    }
    let mut terms = Vec::with_capacity(n);
    let share = |p: &PhaseState| -> f64 {
        (p.components.iter().zip(p.x))
            .filter(|(c, _)| c.parachor.is_none())
            .fold(0.0, |s, (_, x)| s + x)
    };
    let traces = share(liquid).max(share(vapour)) <= crate::solvents::PARACHOR_TRACE_MAX;
    let mut left_out = Vec::new();
    for (i, c) in liquid.components.iter().enumerate() {
        let (x, y) = (liquid.x[i], vapour.x[i]);
        if x == 0.0 && y == 0.0 {
            continue;
        }
        let Some(parachor) = c.parachor else {
            if traces {
                left_out.push(c.name.as_str());
                continue;
            }
            return Err(TransportError::MissingData {
                method: METHOD,
                compound: c.name.clone(),
                item: "parachor",
            });
        };
        let parachor = if c.cas == NITROGEN {
            nitrogen_parachor(parachor, x)
        } else {
            parachor
        };
        terms.push(ParachorTerm { parachor, x, y });
    }
    let s = weinaug_katz_sum(&terms, liquid.molar_density(), vapour.molar_density());
    if !s.is_finite() {
        return Err(TransportError::Refused(format!(
            "{METHOD}: not a finite value at this state"
        )));
    }
    if s <= 0.0 {
        return Ok(Transported {
            info: Vec::new(),
            value: 0.0,
            warnings: vec![format!(
                "{METHOD}: the Weinaug-Katz sum is {s:.3e} <= 0 (the liquid and vapour are not distinguishable,                  near-critical); surface tension set to 0"
            )],
        });
    }
    Ok(Transported {
        info: Vec::new(),
        value: sigma_from_sum(s),
        warnings: if left_out.is_empty() {
            Vec::new()
        } else {
            vec![format!(
                "{METHOD}: {} left out: no parachor, at most {} mol % of either phase; the effect is estimated at up to 3 %, more close to a critical point (D177)",
                left_out.join(", "),
                crate::solvents::PARACHOR_TRACE_MAX * 100.0
            )]
        },
    })
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    /// Pure component: Macleod-Sugden, sigma^(1/4) = P (rhoL - rhoV) / M (Weinaug-Katz Eq. 1), hand-computed.
    /// Propane at 5 F (Weinaug-Katz Table I, p. 241: dL 0.5511, dV 0.0063 g/cc) with parachor 150.3 and M 44.097:
    /// S = 150.3 x 0.5448 / 44.097 = 1.856872..., sigma = S^4 mN/m.
    #[test]
    fn pure_limit_is_macleod_sugden() {
        let m = 44.097e-3; // kg/mol
        let (rl, rv) = (551.1 / m, 6.3 / m); // mol/m3
        let s = weinaug_katz_sum(
            &[ParachorTerm {
                parachor: 150.3,
                x: 1.0,
                y: 1.0,
            }],
            rl,
            rv,
        );
        let hand = 150.3 * (0.5511 - 0.0063) / 44.097;
        assert!((s - hand).abs() <= 1e-12 * hand);
        let sig = sigma_from_sum(s);
        assert!((sig - hand * hand * hand * hand * 1e-3).abs() <= 1e-12 * sig);
    }

    /// Weinaug-Katz's stabilizer-plate example (pp. 245-246) recomputed from its own inputs (x, y; densities
    /// 0.505 and 0.0268 g/cc; molar masses 51.7 and 38.2) with the parachors of its list (p. 245). The printed
    /// result, 4.05 dyn/cm, carries arithmetic slips (propane row 130.3 for 150.3; isobutane row; 1.4179^4 = 4.04),
    /// so the reference here is an independent recomputation (Python, double precision): S = 1.5610769466697725,
    /// sigma = 5.938780053210545 mN/m. A regression of the form, not a reference value (D145 Q1).
    #[test]
    fn weinaug_katz_example_recomputed() {
        let p = [77.0, 108.0, 150.3, 181.5, 189.9, 225.0];
        let y = [0.231, 0.220, 0.289, 0.131, 0.128, 0.001];
        let x = [0.015, 0.071, 0.275, 0.268, 0.367, 0.004];
        let t: Vec<ParachorTerm> = (0..6)
            .map(|i| ParachorTerm {
                parachor: p[i],
                x: x[i],
                y: y[i],
            })
            .collect();
        let s = weinaug_katz_sum(&t, 0.505 / 51.7 * 1e6, 0.0268 / 38.2 * 1e6);
        assert!((s - 1.561_076_946_669_772_5).abs() <= 1e-12);
        assert!((sigma_from_sum(s) * 1e3 - 5.938_780_053_210_545).abs() <= 1e-10);
    }

    /// The database parachors (D145 Q2): the compounds without one are exactly those ruled refused; spot values.
    #[test]
    fn database_parachors() {
        let db = fs_components::Database::builtin().compounds();
        let mut missing: Vec<&str> = db.iter().filter(|c| c.parachor.is_none()).map(|c| &*c.name).collect();
        missing.sort_unstable();
        assert_eq!(
            missing,
            [
                "Ammonia",
                "Argon",
                "Carbon disulfide",
                "Carbon monoxide",
                "Carbonyl sulfide",
                "Diethylene glycol",
                "Ethylene glycol",
                "Helium",
                "Nitrous oxide",
                "Oxygen",
                "Sulfur dioxide",
                "Triethylene glycol"
            ]
        );
        let get = |n: &str| db.iter().find(|c| c.name == n).and_then(|c| c.parachor).unwrap();
        assert_eq!(get("Methane").value, 72.6);
        assert_eq!(get("N-hexane").value, 270.8);
        assert_eq!(get("Water").value, 51.0);
        assert_eq!(get("Water").grade, fs_components::Grade::Estimated);
        assert!((get("Propylene").value - (139.9 + 151.2 + 148.3) / 3.0).abs() <= 1e-12);
    }

    /// Equal phases give zero (V061: surface tension tends to zero as the phases meet).
    #[test]
    fn equal_phases_give_zero() {
        let t = [
            ParachorTerm {
                parachor: 72.6,
                x: 0.3,
                y: 0.3,
            },
            ParachorTerm {
                parachor: 150.8,
                x: 0.7,
                y: 0.7,
            },
        ];
        assert_eq!(weinaug_katz_sum(&t, 9000.0, 9000.0), 0.0);
    }
}
