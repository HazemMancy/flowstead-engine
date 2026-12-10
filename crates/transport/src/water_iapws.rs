//! Water: IAPWS R1-76(2014) surface tension and IAPWS R12-08 viscosity (task M5-4, D145); the IAPWS 2011 thermal
//! conductivity, industrial form (task M5-3, D146).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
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
    /// A pure-water vapour phase of a cubic package at a (T, P) where IF97 has liquid (D153 Q-D13).
    PureWaterIsLiquid { release: &'static str, t: f64, p: f64 },
    /// Not a finite positive input.
    InvalidInput { what: &'static str, value: f64 },
    /// Pressure above the release's bound (D146).
    AbovePressure { release: &'static str, p: f64, bound: f64 },
    /// No IF97 state for a release other than R12-08 (IF97's own refusal text; D146).
    NoIf97State { release: &'static str, why: String },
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
            WaterRefusal::PureWaterIsLiquid { release, t, p } => format!(
                "IAPWS {release} for a pure-water vapour: pure water at {t} K, {p} Pa is liquid (IF97 Region 1), so no                  vapour density; refused (D153 Q-D13)"
            ),
            WaterRefusal::InvalidInput { what, value } => format!("{what} = {value} is not a finite positive value"),
            WaterRefusal::AbovePressure { release, p, bound } => {
                format!("IAPWS {release}: p = {p} Pa is above the release's range (p <= {bound} Pa)")
            }
            WaterRefusal::NoIf97State { release, why } => format!("IAPWS {release}: no IF97 state: {why}"),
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

// ---------------------------------------------------------------------------------------------------------------
// IAPWS 2011 thermal conductivity, industrial form (task M5-3, D146).
// ---------------------------------------------------------------------------------------------------------------
//
// Source: [H12] Huber, M.L., Perkins, R.A., Friend, D.G., Sengers, J.V., Assael, M.J., Metaxa, I.N., Miyagawa, K.,
// Hellmann, R., Vogel, E. J. Phys. Chem. Ref. Data 41 (2012) 033102, the published paper of the IAPWS 2011
// formulation (IAPWS R15-11's content; the owner's copy, supplied 2026-12-07). Values transcribed from the page images:
// reference constants Eq. (1) (p. 4); Eq. (2) (p. 4); Eq. (4) with Table 2 (p. 7); Eq. (5) with Table 4 (pp. 8-9);
// Eqs. (7) to (19) with Table 5 (pp. 8-10); section 5 (p. 19), recommendation for industrial use: Eqs. (24) to (27)
// with Table 11, range Eq. (28); section 5.4 (p. 20): zeta and cp from IF97 set to 1e13 when negative or above 1e13,
// lambda2 = 0 in IF97 Region 5. [H12] p. 13 cites Eq. (6) for lambda1; it is Eq. (5) (a misprint, D146).
// The engine's IF97 has Regions 1 and 2 only (Region 3 and 5 refused by IF97, D125).

/// [H12] Eq. (1): T* K, rho* kg/m3, p* MPa; lambda* = 1 mW/(m K).
const K_T_STAR: f64 = 647.096;
const K_RHO_STAR: f64 = 322.0;
const K_P_STAR_MPA: f64 = 22.064;
/// [H12] Table 2 (p. 7): L0 to L4 of Eq. (4).
const L0: [f64; 5] = [2.443221e-3, 1.323095e-2, 6.770357e-3, -3.454586e-3, 4.096266e-4];
/// [H12] Table 4 (p. 9): L_ij of Eq. (5), i = 0 to 4 (rows), j = 0 to 5.
const L1: [[f64; 6]; 5] = [
    [
        1.60397357,
        -0.646013523,
        0.111443906,
        0.102997357,
        -0.0504123634,
        0.00609859258,
    ],
    [
        2.33771842,
        -2.78843778,
        1.53616167,
        -0.463045512,
        0.0832827019,
        -0.00719201245,
    ],
    [
        2.19650529,
        -4.54580785,
        3.55777244,
        -1.40944978,
        0.275418278,
        -0.0205938816,
    ],
    [-1.21051378, 1.60812989, -0.621178141, 0.0716373224, 0.0, 0.0],
    [-2.7203370, 4.57586331, -3.18369245, 1.1168348, -0.19268305, 0.012913842],
];
/// [H12] Table 5 (p. 10): Lambda, 1/qD (nm), nu, gamma, xi0 (nm), Gamma0, T_R.
const LAMBDA: f64 = 177.8514;
const QD_INV_NM: f64 = 0.40;
const NU: f64 = 0.630;
const GAMMA_C: f64 = 1.239;
const XI0_NM: f64 = 0.13;
const GAMMA0: f64 = 0.06;
const T_R: f64 = 1.5;
/// [H12] Eq. (12): specific gas constant of IAPWS-95, J/(kg K).
const R_SPEC: f64 = 461.51805;
/// [H12] Table 11 (p. 19): A_ij of Eq. (26), i = 0 to 5 (rows), j = 0 to 4 (columns).
const A_I: [[f64; 5]; 6] = [
    [
        6.53786807199516,
        6.52717759281799,
        5.35500529896124,
        1.55225959906681,
        1.11999926419994,
    ],
    [
        -5.61149954923348,
        -6.30816983387575,
        -3.96415689925446,
        0.464621290821181,
        0.595748562571649,
    ],
    [
        3.39624167361325,
        8.08379285492595,
        8.91990208918795,
        8.93237374861479,
        9.88952565078920,
    ],
    [
        -2.27492629730878,
        -9.82240510197603,
        -12.0338729505790,
        -11.0321960061126,
        -10.3255051147040,
    ],
    [
        10.2631854662709,
        12.1358413791395,
        9.19494865194302,
        6.16780999933360,
        4.66861294457414,
    ],
    [
        1.97815050331519,
        -5.54349664571295,
        -2.16866274479712,
        -0.965458722086812,
        -0.503243546373828,
    ],
];
/// [H12] Eq. (27): upper bounds of the reduced density for j = 0 to 3.
const J_BOUNDS: [f64; 4] = [0.310559006, 0.776397516, 1.242236025, 1.863354037];
/// How a conductivity refusal names its release.
const COND_REL: &str = "R15-11 (Huber et al. 2012, Eq. (28))";
/// [H12] section 5.4: the cap on zeta and the reduced cp.
const CAP: f64 = 1e13;

/// [H12] Eq. (4): the dimensionless dilute-gas conductivity at reduced temperature `tb`.
pub fn cond_lambda0(tb: f64) -> f64 {
    let mut s = 0.0;
    let mut tk = 1.0;
    for l in L0 {
        s += l / tk;
        tk *= tb;
    }
    tb.sqrt() / s
}

/// [H12] Eq. (5): the residual factor at reduced temperature and density.
pub fn cond_lambda1(tb: f64, rb: f64) -> f64 {
    let a = 1.0 / tb - 1.0;
    let b = rb - 1.0;
    let mut s = 0.0;
    let mut ai = 1.0;
    for row in L1 {
        let mut inner = 0.0;
        let mut bj = 1.0;
        for l in row {
            inner += l * bj;
            bj *= b;
        }
        s += ai * inner;
        ai *= a;
    }
    math::exp(rb * s)
}

/// [H12] Eq. (26) with Eq. (27): zeta at the reference temperature for industrial use.
pub fn zeta_industrial(rb: f64) -> f64 {
    let j = J_BOUNDS.iter().position(|&b| rb <= b).unwrap_or(4);
    let mut s = 0.0;
    let mut ri = 1.0;
    for row in A_I {
        s += row[j] * ri;
        ri *= rb;
    }
    1.0 / s
}

/// The thermodynamic inputs of the critical enhancement at (T, rho), from IF97 (industrial use): cp and cv J/(kg K),
/// (d rho / d p)_T kg/(m3 Pa), and the viscosity Pa s.
#[derive(Debug, Clone, Copy)]
pub struct CondInputs {
    pub cp: f64,
    pub cv: f64,
    pub drho_dp: f64,
    pub mu: f64,
}

/// The parts of the industrial conductivity: lambda0, lambda1, lambda2 (dimensionless), xi (nm), Z, and lambda W/(m K).
#[derive(Debug, Clone, Copy)]
pub struct CondParts {
    pub lambda0: f64,
    pub lambda1: f64,
    pub lambda2: f64,
    pub xi_nm: f64,
    pub z: f64,
    /// (d rho / d p)_T at rho and T_R, kg/(m3 MPa), [H12] Tables 12 to 14's row.
    pub drho_dp_tr: f64,
    pub value: f64,
}

/// [H12] Eq. (24): lambda = lambda0 lambda1 + lambda2I at T (K) and rho (kg/m3) with the IF97 inputs `inp`; lambda2I
/// by Eq. (25) with zeta at T_R from Eq. (26). No range check (see [`conductivity_checked`]).
pub fn conductivity_parts(t: f64, rho: f64, inp: &CondInputs) -> CondParts {
    let tb = t / K_T_STAR;
    let rb = rho / K_RHO_STAR;
    let lambda0 = cond_lambda0(tb);
    let lambda1 = cond_lambda1(tb, rb);
    // Eq. (19), reduced: zeta = (d rhob / d pb)_Tb = (p*/rho*) (d rho / d p)_T, capped (section 5.4).
    let cap = |v: f64| if !(0.0..=CAP).contains(&v) { CAP } else { v };
    let zeta = cap(inp.drho_dp * K_P_STAR_MPA * 1e6 / K_RHO_STAR);
    let zeta_r = zeta_industrial(rb);
    let cpb = cap(inp.cp / R_SPEC);
    let kappa_inv = inp.cv / inp.cp;
    let mub = inp.mu / 1e-6;
    // Eq. (18), set to 0 when negative (section 3.3).
    let dchi = (rb * (zeta - zeta_r * T_R / tb)).max(0.0);
    // Eq. (16), nm; Eq. (9).
    let xi_nm = XI0_NM * math::pow(dchi / GAMMA0, NU / GAMMA_C);
    let y = xi_nm / QD_INV_NM;
    // Eq. (10), with Eq. (15).
    let z = if y < 1.2e-7 {
        0.0
    } else {
        let omega = (1.0 - kappa_inv) * math::atan(y) + kappa_inv * y;
        let omega0 = 1.0 - math::exp(-1.0 / (1.0 / y + y * y / (3.0 * rb * rb)));
        2.0 / (std::f64::consts::PI * y) * (omega - omega0)
    };
    // Eq. (25).
    let lambda2 = LAMBDA * rb * cpb * tb / mub * z;
    CondParts {
        lambda0,
        lambda1,
        lambda2,
        xi_nm,
        z,
        drho_dp_tr: zeta_r * K_RHO_STAR / K_P_STAR_MPA,
        value: (lambda0 * lambda1 + lambda2) * 1e-3,
    }
}

/// Industrial conductivity, W/(m K), of water at an IF97 state of Region 1 or 2 ([H12] section 5): the density, cp,
/// cv and (d rho / d p)_T = (cp / cv) / w^2 from the IF97 phase, the viscosity by R12-08 with mu2 = 1 (the industrial
/// viscosity, [`viscosity_checked`], which refuses the Eq. (13) near-critical region). Refused outside [H12] Eq. (28)
/// (273.15 to 1073.15 K at p <= 100 MPa; the 1073.15 to 1173.15 K part is IF97 Region 5, not in the engine).
pub fn conductivity_checked(props: &fs_thermo::if97::Props) -> Result<f64, WaterRefusal> {
    const REL: &str = COND_REL;
    let (t, p) = (props.t, props.p);
    if !(t.is_finite() && t > 0.0) {
        return Err(WaterRefusal::InvalidInput {
            what: "temperature",
            value: t,
        });
    }
    if t < 273.15 {
        return Err(WaterRefusal::BelowRange {
            release: REL,
            t,
            bound: 273.15,
        });
    }
    if t > 1073.15 {
        return Err(WaterRefusal::AboveRange {
            release: REL,
            t,
            bound: 1073.15,
        });
    }
    if p > 100.0e6 {
        return Err(WaterRefusal::AbovePressure {
            release: REL,
            p,
            bound: 100.0e6,
        });
    }
    let rho = props.density();
    let mu = viscosity_checked(t, rho)?;
    let inp = CondInputs {
        cp: props.cp,
        cv: props.cv,
        drho_dp: props.cp / props.cv / (props.w * props.w),
        mu,
    };
    Ok(conductivity_parts(t, rho, &inp).value)
}

/// Conductivity, W/(m K), of the aqueous liquid of a mixture: pure water at the phase's T and P with the IF97 liquid
/// (Region 1), as [`aqueous_liquid_viscosity`].
pub fn aqueous_liquid_conductivity(t: f64, p: f64) -> Result<f64, WaterRefusal> {
    use fs_thermo::if97;
    match if97::region_of(t, p) {
        Ok(if97::Region::One) => conductivity_checked(&if97::region1(t, p)),
        Ok(_) => Err(WaterRefusal::PureWaterIsVapour { t, p }),
        Err(e) => {
            if t.is_finite() && t > 0.0 && t < 273.15 {
                return Err(WaterRefusal::BelowRange {
                    release: COND_REL,
                    t,
                    bound: 273.15,
                });
            }
            Err(WaterRefusal::NoIf97State {
                release: COND_REL,
                why: e.to_string(),
            })
        }
    }
}

/// IF97 Region 2 state of a pure-water vapour phase at (T, P) (D153 Q-D13, THERMO-DESIGN 12A.6): the stable IF97
/// vapour, as the Steam Tables package's own vapour; refused where IF97 has liquid or no state.
fn pure_water_vapour(release: &'static str, t: f64, p: f64) -> Result<fs_thermo::if97::Props, WaterRefusal> {
    use fs_thermo::if97;
    match if97::region_of(t, p) {
        Ok(if97::Region::One) => Err(WaterRefusal::PureWaterIsLiquid { release, t, p }),
        Ok(_) => Ok(if97::region2(t, p)),
        Err(e) => Err(WaterRefusal::NoIf97State {
            release,
            why: e.to_string(),
        }),
    }
}

/// Viscosity, Pa s, of a phase of pure water (x_water = 1) labelled vapour by a cubic package: R12-08 at the IF97
/// vapour density at the phase's T and P (D153 Q-D13), equal to the Steam Tables package's vapour.
pub fn pure_water_vapour_viscosity(t: f64, p: f64) -> Result<f64, WaterRefusal> {
    let s = pure_water_vapour("R12-08", t, p)?;
    viscosity_checked(t, s.density())
}

/// Conductivity, W/(m K), of a pure-water vapour phase of a cubic package, as [`pure_water_vapour_viscosity`].
pub fn pure_water_vapour_conductivity(t: f64, p: f64) -> Result<f64, WaterRefusal> {
    conductivity_checked(&pure_water_vapour(COND_REL, t, p)?)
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

    /// D153 Q-D13: a pure-water vapour takes the IF97 Region 2 density at its T and P; refused where IF97 has liquid.
    #[test]
    fn pure_water_vapour_path() {
        let s = fs_thermo::if97::region2(450.0, 1e5);
        assert_eq!(
            pure_water_vapour_viscosity(450.0, 1e5).unwrap(),
            viscosity_t_rho(450.0, s.density())
        );
        assert_eq!(
            pure_water_vapour_conductivity(450.0, 1e5).unwrap(),
            conductivity_checked(&s).unwrap()
        );
        for r in [
            pure_water_vapour_viscosity(300.0, 1e5),
            pure_water_vapour_conductivity(300.0, 1e5),
        ] {
            assert!(matches!(r, Err(WaterRefusal::PureWaterIsLiquid { .. })), "{r:?}");
        }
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
