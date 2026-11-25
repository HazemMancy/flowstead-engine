//! Water: IAPWS R1-76(2014) surface tension and IAPWS R12-08 viscosity (task M5-4, D145).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Sources (values transcribed from the page images of the owner's copies, D140 sources 16 and 18):
//! - IAPWS R1-76(2014), Revised Release on Surface Tension of Ordinary Water Substance, p. 3: the equation and its
//!   constants; valid from the triple point (273.16 K) to Tc.
//! - IAPWS R12-08, Release on the IAPWS Formulation 2008 for the Viscosity of Ordinary Water Substance: reference
//!   constants Eqs. (1) to (4) (p. 3), Eqs. (10) to (12) with Tables 1 and 2 (pp. 4-5). Section 3 (p. 8),
//!   recommendation for industrial use: the critical-enhancement factor mu2 is set to 1, and the IF97 density may be
//!   used except close to and inside the near-critical region of Eq. (13) (p. 6). That is what is built here
//!   (D141 Q5b (a)); the full critical enhancement needs IAPWS-95 (milestone 8) and is not built.

use fs_numerics::math;

/// Critical temperature of water, K (R1-76(2014) p. 3; R12-08 Eq. (1)).
pub const TC: f64 = 647.096;
/// Triple-point temperature, K (R1-76(2014) p. 3: 0.01 C).
pub const T_TRIPLE: f64 = 273.16;

/// Why an IAPWS water property is refused (D141 Q10: refused outside the release's range, naming the bound).
#[derive(Debug, Clone, PartialEq)]
pub enum WaterRefusal {
    /// Temperature below the release's lower bound.
    BelowRange { release: &'static str, t: f64, bound: f64 },
    /// Temperature above the release's upper bound.
    AboveRange { release: &'static str, t: f64, bound: f64 },
    /// Inside the near-critical region of R12-08 Eq. (13), where the industrial simplification does not apply.
    NearCritical { t: f64, rho: f64 },
    /// The IF97 density is unavailable at this state (IF97's own refusal text).
    Density(String),
    /// An aqueous liquid at a (T, P) where pure water is vapour (D145 Q4c).
    PureWaterIsVapour { t: f64, p: f64 },
    /// Not a finite positive input.
    InvalidInput { what: &'static str, value: f64 },
}

impl WaterRefusal {
    /// Reason text for the contract.
    pub fn text(&self) -> String {
        match self {
            WaterRefusal::BelowRange { release, t, bound } => {
                format!("IAPWS {release}: T = {t} K is below the release's range (T >= {bound} K)")
            }
            WaterRefusal::AboveRange { release, t, bound } => {
                format!("IAPWS {release}: T = {t} K is above the release's range (T <= {bound} K)")
            }
            WaterRefusal::NearCritical { t, rho } => format!(
                "IAPWS R12-08: T = {t} K, density {rho} kg/m3 is inside the near-critical region of Eq. (13) \
                 (645.91 < T < 650.77 K, 245.8 < density < 405.3 kg/m3), where the industrial formulation does not apply"
            ),
            WaterRefusal::Density(why) => format!("IAPWS R12-08: no IF97 density at this state: {why}"),
            WaterRefusal::PureWaterIsVapour { t, p } => format!(
                "IAPWS R12-08 for an aqueous liquid: pure water at {t} K, {p} Pa is vapour (IF97 Region 2), so no liquid                  density; refused (D145 Q4c)"
            ),
            WaterRefusal::InvalidInput { what, value } => format!("{what} = {value} is not a finite positive value"),
        }
    }
}

const SIGMA_B: f64 = 235.8e-3; // N/m (235.8 mN/m)
const SIGMA_SMALL_B: f64 = -0.625;
const SIGMA_MU: f64 = 1.256;

/// Surface tension of water against its vapour, N/m, IAPWS R1-76(2014) p. 3:
/// sigma = B tau^mu (1 + b tau), tau = 1 - T/Tc. Refused below the triple point and above Tc; 0 at Tc.
pub fn surface_tension(t: f64) -> Result<f64, WaterRefusal> {
    const REL: &str = "R1-76(2014)";
    if !(t.is_finite() && t > 0.0) {
        return Err(WaterRefusal::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    if t < T_TRIPLE {
        return Err(WaterRefusal::BelowRange {
            release: REL,
            t,
            bound: T_TRIPLE,
        });
    }
    if t > TC {
        return Err(WaterRefusal::AboveRange {
            release: REL,
            t,
            bound: TC,
        });
    }
    let tau = 1.0 - t / TC;
    if tau == 0.0 {
        return Ok(0.0);
    }
    Ok(SIGMA_B * math::pow(tau, SIGMA_MU) * (1.0 + SIGMA_SMALL_B * tau))
}

/// R12-08 reference constants, Eqs. (1), (2), (4).
const T_STAR: f64 = 647.096;
const RHO_STAR: f64 = 322.0;
const MU_STAR: f64 = 1.00e-6; // Pa s

/// R12-08 Table 1: H_i of mu0, i = 0..3.
const H0: [f64; 4] = [1.67752, 2.20462, 0.6366564, -0.241605];

/// R12-08 Table 2: (i, j, H_ij) of mu1; omitted coefficients are zero.
const H1: [(usize, usize, f64); 21] = [
    (0, 0, 5.20094e-1),
    (1, 0, 8.50895e-2),
    (2, 0, -1.08374),
    (3, 0, -2.89555e-1),
    (0, 1, 2.22531e-1),
    (1, 1, 9.99115e-1),
    (2, 1, 1.88797),
    (3, 1, 1.26613),
    (5, 1, 1.20573e-1),
    (0, 2, -2.81378e-1),
    (1, 2, -9.06851e-1),
    (2, 2, -7.72479e-1),
    (3, 2, -4.89837e-1),
    (4, 2, -2.57040e-1),
    (0, 3, 1.61913e-1),
    (1, 3, 2.57399e-1),
    (0, 4, -3.25372e-2),
    (3, 4, 6.98452e-2),
    (4, 5, 8.72102e-3),
    (3, 6, -4.35673e-3),
    (5, 6, -5.93264e-4),
];

/// R12-08 Eq. (13): the near-critical region where the industrial simplification is not used.
pub fn near_critical(t: f64, rho: f64) -> bool {
    t > 645.91 && t < 650.77 && rho > 245.8 && rho < 405.3
}

/// Viscosity of water, Pa s, at T (K) and density (kg/m3) by R12-08 Eq. (10) with mu2 = 1 (section 3), Eqs. (11)
/// and (12). No range check: the caller applies the bounds (see [`viscosity_checked`]).
pub fn viscosity_t_rho(t: f64, rho: f64) -> f64 {
    let tb = t / T_STAR;
    let rb = rho / RHO_STAR;
    // Eq. (11).
    let mut s = 0.0;
    let mut tinv = 1.0;
    for h in H0 {
        s += h * tinv;
        tinv /= tb;
    }
    let mu0 = 100.0 * tb.sqrt() / s;
    // Eq. (12): powers of (1/Tb - 1) and (rhob - 1) by explicit products.
    let a = 1.0 / tb - 1.0;
    let b = rb - 1.0;
    let mut pa = [1.0; 6];
    let mut pb = [1.0; 7];
    for i in 1..6 {
        pa[i] = pa[i - 1] * a;
    }
    for j in 1..7 {
        pb[j] = pb[j - 1] * b;
    }
    let mut sum = 0.0;
    for (i, j, h) in H1 {
        sum += pa[i] * h * pb[j];
    }
    let mu1 = math::exp(rb * sum);
    mu0 * mu1 * MU_STAR
}

/// Viscosity of water, Pa s, at T and an IF97 density, with the bounds of R12-08 that the IF97 path can reach:
/// below the triple point refused (Eq. (9), first line); the Eq. (13) region refused (section 3).
/// T >= 273.16 K at every pressure (D145 Q4a); the Eq. (9) upper bound 1173.15 K; the Eq. (13) region (Q4b).
pub fn viscosity_checked(t: f64, rho: f64) -> Result<f64, WaterRefusal> {
    const REL: &str = "R12-08";
    if !(t.is_finite() && t > 0.0) {
        return Err(WaterRefusal::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    if !(rho.is_finite() && rho > 0.0) {
        return Err(WaterRefusal::InvalidInput {
            what: "density",
            value: rho,
        });
    }
    if t < T_TRIPLE {
        return Err(WaterRefusal::BelowRange {
            release: REL,
            t,
            bound: T_TRIPLE,
        });
    }
    if t > 1173.15 {
        return Err(WaterRefusal::AboveRange {
            release: REL,
            t,
            bound: 1173.15,
        });
    }
    if near_critical(t, rho) {
        return Err(WaterRefusal::NearCritical { t, rho });
    }
    Ok(viscosity_t_rho(t, rho))
}

/// Viscosity, Pa s, of the aqueous liquid of a mixture: pure water at the phase's T and P with the IF97 liquid
/// density (D141 Q5, Q5b; R12-08 section 3). Refused where IF97 refuses, where pure water is vapour (Q4c), and by
/// [`viscosity_checked`].
pub fn aqueous_liquid_viscosity(t: f64, p: f64) -> Result<f64, WaterRefusal> {
    use fs_thermo::if97;
    match if97::region_of(t, p) {
        Ok(if97::Region::One) => viscosity_checked(t, if97::region1(t, p).density()),
        Ok(_) => Err(WaterRefusal::PureWaterIsVapour { t, p }),
        Err(e) => {
            // Below the triple point the release's own bound is named first (IF97 starts at 273.15 K).
            if t.is_finite() && t > 0.0 && t < T_TRIPLE {
                return viscosity_checked(t, 1000.0);
            }
            Err(WaterRefusal::Density(e.to_string()))
        }
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    /// V052: R12-08 Table 4 (p. 8), mu2 = 1: T (K), density (kg/m3), mu (uPa s, 6 decimals).
    /// Tolerance half a unit of the last printed digit (D141 Q8).
    #[test]
    fn v052_r12_08_table4() {
        let rows = [
            (298.15, 998.0, 889.735100),
            (298.15, 1200.0, 1437.649467),
            (373.15, 1000.0, 307.883622),
            (433.15, 1.0, 14.538324),
            (433.15, 1000.0, 217.685358),
            (873.15, 1.0, 32.619287),
            (873.15, 100.0, 35.802262),
            (873.15, 600.0, 77.430195),
            (1173.15, 1.0, 44.217245),
            (1173.15, 100.0, 47.640433),
            (1173.15, 400.0, 64.154608),
        ];
        for (t, rho, mu) in rows {
            let got = viscosity_t_rho(t, rho) * 1e6;
            assert!((got - mu).abs() <= 5e-7, "T {t} rho {rho}: {got} vs {mu}");
        }
    }

    /// V054: R1-76(2014) Table 1 column 4 (pp. 4-5), the equation's values, mN/m to 2 decimals; t in C.
    #[test]
    fn v054_r1_76_table1() {
        let rows: [(f64, f64); 75] = [
            (0.01, 75.65),
            (5.0, 74.94),
            (10.0, 74.22),
            (15.0, 73.49),
            (20.0, 72.74),
            (25.0, 71.97),
            (30.0, 71.19),
            (35.0, 70.40),
            (40.0, 69.60),
            (45.0, 68.78),
            (50.0, 67.94),
            (55.0, 67.10),
            (60.0, 66.24),
            (65.0, 65.37),
            (70.0, 64.48),
            (75.0, 63.58),
            (80.0, 62.67),
            (85.0, 61.75),
            (90.0, 60.82),
            (95.0, 59.87),
            (100.0, 58.91),
            (105.0, 57.94),
            (110.0, 56.96),
            (115.0, 55.97),
            (120.0, 54.97),
            (125.0, 53.96),
            (130.0, 52.93),
            (135.0, 51.90),
            (140.0, 50.86),
            (145.0, 49.80),
            (150.0, 48.74),
            (155.0, 47.67),
            (160.0, 46.59),
            (165.0, 45.50),
            (170.0, 44.41),
            (175.0, 43.30),
            (180.0, 42.19),
            (185.0, 41.07),
            (190.0, 39.95),
            (195.0, 38.81),
            (200.0, 37.67),
            (205.0, 36.53),
            (210.0, 35.38),
            (215.0, 34.23),
            (220.0, 33.07),
            (225.0, 31.90),
            (230.0, 30.74),
            (235.0, 29.57),
            (240.0, 28.39),
            (245.0, 27.22),
            (250.0, 26.04),
            (255.0, 24.87),
            (260.0, 23.69),
            (265.0, 22.51),
            (270.0, 21.34),
            (275.0, 20.16),
            (280.0, 18.99),
            (285.0, 17.83),
            (290.0, 16.66),
            (295.0, 15.51),
            (300.0, 14.36),
            (305.0, 13.22),
            (310.0, 12.09),
            (315.0, 10.97),
            (320.0, 9.86),
            (325.0, 8.77),
            (330.0, 7.70),
            (335.0, 6.65),
            (340.0, 5.63),
            (345.0, 4.63),
            (350.0, 3.67),
            (355.0, 2.74),
            (360.0, 1.88),
            (365.0, 1.08),
            (370.0, 0.39),
        ];
        for (tc, s) in rows {
            // 0.01 C is the triple point, 273.16 K exactly (273.15 + 0.01 rounds below it in binary).
            let t = if tc == 0.01 { T_TRIPLE } else { tc + 273.15 };
            let got = surface_tension(t).unwrap() * 1e3;
            assert!((got - s).abs() <= 0.005 + 1e-9, "t {tc} C: {got} vs {s}");
        }
    }

    #[test]
    fn surface_tension_bounds() {
        assert_eq!(surface_tension(TC).unwrap(), 0.0);
        assert!(matches!(surface_tension(273.15), Err(WaterRefusal::BelowRange { .. })));
        assert!(matches!(
            surface_tension(TC + 0.01),
            Err(WaterRefusal::AboveRange { .. })
        ));
    }

    /// The aqueous path uses the IF97 Region 1 density: at 298.15 K, 0.1 MPa it is 997.05 kg/m3, so the value
    /// lies between Table 4's 998 kg/m3 point and the dilute value; refused where pure water is vapour.
    #[test]
    fn aqueous_path() {
        let mu = aqueous_liquid_viscosity(298.15, 1e5).unwrap();
        let rho = fs_thermo::if97::region1(298.15, 1e5).density();
        assert_eq!(mu, viscosity_t_rho(298.15, rho));
        assert!((mu * 1e6 - 889.7).abs() < 1.5, "{}", mu * 1e6);
        assert!(matches!(
            aqueous_liquid_viscosity(400.0, 1e5),
            Err(WaterRefusal::PureWaterIsVapour { .. })
        ));
        assert!(matches!(
            aqueous_liquid_viscosity(273.155, 1e5),
            Err(WaterRefusal::BelowRange { .. })
        ));
    }

    #[test]
    fn viscosity_bounds() {
        assert!(matches!(
            viscosity_checked(648.0, 322.0),
            Err(WaterRefusal::NearCritical { .. })
        ));
        assert!(matches!(
            viscosity_checked(273.15, 1000.0),
            Err(WaterRefusal::BelowRange { .. })
        ));
        assert!(viscosity_checked(298.15, 998.0).is_ok());
    }
}
