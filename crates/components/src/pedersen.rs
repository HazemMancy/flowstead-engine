//! Pedersen C7+ property correlations (D69; an option, not a default).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Source: Pedersen, K.S., Christensen, P.L., Shaikh, J.A., Phase Behavior of Petroleum Reservoir Fluids, 3rd ed.,
//! CRC Press, 2024, section 5.1.2, p. 128 to 129 (owner's screenshots of 2026-11-15; the book is cited, never
//! committed): Eqs. 5.1 (Tc), 5.2 (Pc), 5.3 (m), 5.4 and 5.5 (omega from m), Table 5.3 (coefficients). The SRK set
//! is from Pedersen, Blilie, Meisingset, Ind. Eng. Chem. Res. 31 (1992) 1378-1384, the PR set from Pedersen,
//! Milter, Sorensen, SPE J. 9 (2004) 186-192, as the book reprints them; the same coefficients serve with and
//! without the Peneloux correction.
//!
//! ```text
//! Tc    = c1 rho + c2 ln M + c3 M + c4 / M                 (K)        Eq. 5.1
//! ln Pc = d1 + d2 rho^d5 + d3 / M + d4 / M^2               (atm)      Eq. 5.2
//! m     = e1 + e2 M + e3 rho + e4 M^2                                 Eq. 5.3
//! SRK:  m = 0.480 + 1.574 w - 0.176 w^2                               Eq. 5.4
//! PR:   m = 0.37464 + 1.54226 w - 0.26992 w^2  (PR76, as printed)     Eq. 5.5
//! ```
//!
//! M in g/mol, rho in g/cm3 at 15 C and atmospheric pressure. The interface is SI: kg/kmol, kg/m3, K, Pa.

use fs_numerics::math;

const ATM: f64 = 101_325.0;

/// Which coefficient set of Table 5.3.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PedersenSet {
    /// SRK and SRK-Peneloux (Pedersen, Blilie, Meisingset 1992); omega by Eq. 5.4.
    Srk,
    /// PR and PR-Peneloux (Pedersen, Milter, Sorensen 2004); omega by Eq. 5.5.
    PengRobinson,
}

struct Coefficients {
    c: [f64; 4],
    d: [f64; 5],
    e: [f64; 4],
    /// m(omega) = m0 + m1 w + m2 w^2 (Eq. 5.4 or 5.5).
    m: [f64; 3],
}

impl PedersenSet {
    fn coefficients(self) -> Coefficients {
        match self {
            Self::Srk => Coefficients {
                c: [1.6312e2, 8.6052e1, 4.3475e-1, -1.8774e3],
                d: [-1.3408e-1, 2.5019, 2.0846e2, -3.9872e3, 1.0],
                e: [7.4310e-1, 4.8122e-3, 9.6707e-3, -3.7184e-6],
                m: [0.480, 1.574, -0.176],
            },
            Self::PengRobinson => Coefficients {
                c: [7.34043e1, 9.73562e1, 6.18744e-1, -2.05932e3],
                d: [7.28462e-2, 2.18811, 1.63910e2, -4.04323e3, 0.25],
                e: [3.73765e-1, 5.49269e-3, 1.17934e-2, -4.93049e-6],
                m: [0.37464, 1.54226, -0.26992],
            },
        }
    }

    /// Method id used as the source of the estimated values.
    pub fn method_id(self) -> &'static str {
        match self {
            Self::Srk => "pedersen-2024-eqs-5.1-5.4-table-5.3-srk",
            Self::PengRobinson => "pedersen-2024-eqs-5.1-5.3-5.5-table-5.3-pr",
        }
    }
}

/// Tc, Pc, m and omega of a C7+ pseudo-component by the Pedersen correlations.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PedersenProps {
    /// K.
    pub tc: f64,
    /// Pa.
    pub pc: f64,
    /// m(omega) of the equation of state, Eq. 5.3.
    pub m: f64,
    /// From `m` by Eq. 5.4 (SRK) or 5.5 (PR).
    pub omega: f64,
}

/// Why the correlations gave no result.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PedersenError {
    /// Molar mass or density not finite and positive.
    Invalid { what: &'static str, value: f64 },
    /// `m` is above the maximum of the quadratic m(omega): no acentric factor gives it.
    NoOmega { m: f64 },
}

/// Pedersen C7+ correlations for one pseudo-component: `molar_mass` kg/kmol, `rho15` kg/m3 at 15 C and
/// atmospheric pressure.
pub fn pedersen_c7plus(set: PedersenSet, molar_mass: f64, rho15: f64) -> Result<PedersenProps, PedersenError> {
    for (what, value) in [("molar mass", molar_mass), ("density at 15 C", rho15)] {
        if !(value.is_finite() && value > 0.0) {
            return Err(PedersenError::Invalid { what, value });
        }
    }
    let k = set.coefficients();
    let (mw, rho) = (molar_mass, rho15 / 1000.0);
    let [c1, c2, c3, c4] = k.c;
    let [d1, d2, d3, d4, d5] = k.d;
    let [e1, e2, e3, e4] = k.e;
    let tc = c1 * rho + c2 * math::ln(mw) + c3 * mw + c4 / mw;
    let pc = ATM * math::exp(d1 + d2 * math::pow(rho, d5) + d3 / mw + d4 / (mw * mw));
    let m = e1 + e2 * mw + e3 * rho + e4 * mw * mw;
    let omega = omega_from_m(k.m, m).ok_or(PedersenError::NoOmega { m })?;
    Ok(PedersenProps { tc, pc, m, omega })
}

/// The smaller root of m0 + m1 w + m2 w^2 = m (the branch through w = 0), in the cancellation-free form.
fn omega_from_m([m0, m1, m2]: [f64; 3], m: f64) -> Option<f64> {
    let dm = m - m0;
    let disc = m1 * m1 + 4.0 * m2 * dm;
    (disc >= 0.0).then(|| 2.0 * dm / (m1 + disc.sqrt()))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The owner's sanity values for C7 of Table 5.4 (M 95, rho 0.726): not published values; they catch coding
    /// slips only (PR: Tc 533.7 K, Pc 29.1 atm, omega 0.334; SRK: Tc 531.8 K, Pc 31.0 atm).
    #[test]
    fn c7_sanity_values() {
        let pr = pedersen_c7plus(PedersenSet::PengRobinson, 95.0, 726.0).unwrap();
        assert!((pr.tc - 533.7).abs() < 0.05, "{pr:?}");
        assert!((pr.pc / ATM - 29.1).abs() < 0.05, "{pr:?}");
        assert!((pr.omega - 0.334).abs() < 5e-4, "{pr:?}");
        let srk = pedersen_c7plus(PedersenSet::Srk, 95.0, 726.0).unwrap();
        assert!((srk.tc - 531.8).abs() < 0.05, "{srk:?}");
        assert!((srk.pc / ATM - 31.0).abs() < 0.05, "{srk:?}");
        // omega reproduces m through the printed m(omega).
        for (p, [a, b, c]) in [(pr, [0.37464, 1.54226, -0.26992]), (srk, [0.480, 1.574, -0.176])] {
            assert!((a + b * p.omega + c * p.omega * p.omega - p.m).abs() < 1e-14);
        }
    }

    #[test]
    fn invalid_inputs() {
        assert!(pedersen_c7plus(PedersenSet::Srk, 0.0, 726.0).is_err());
        assert!(pedersen_c7plus(PedersenSet::Srk, 95.0, f64::NAN).is_err());
        assert_eq!(omega_from_m([0.37464, 1.54226, -0.26992], 9.0), None);
    }
}
