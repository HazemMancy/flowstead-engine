//! Surface tension of a hydrocarbon liquid against its equilibrium vapour: Macleod-Sugden with Weinaug-Katz mixing
//! (task M5-4, D145).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Source: Weinaug and Katz, Ind. Eng. Chem. 35 (1943) 239-246, Eq. 6 (p. 244), the mixture form; its pure-component
//! case is Eq. 1 (p. 239, Macleod 1923 as expanded by Sugden 1924). The same form is Pedersen et al. (2024)
//! Eqs. 10.83 and 10.84 (p. 305). Units of the source: surface tension in dyn/cm (= mN/m), densities in g/cm3, so the
//! molar densities in mol/cm3 and the parachor in (mN/m)^(1/4) cm3/mol. Exponent 1/4 (Weinaug and Katz).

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

#[cfg(test)]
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
