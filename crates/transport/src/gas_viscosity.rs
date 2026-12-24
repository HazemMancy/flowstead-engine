//! Vapour viscosity (task M5-1, D143): Chung et al. 1988 with its mixing rules, and Lee-Gonzalez-Eakin 1966.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Sources (values transcribed from the page images; THERMO-DESIGN 12A.2):
//! - [C88] Chung, T.H., Ajlan, M., Lee, L.L., Starling, K.E. Ind. Eng. Chem. Res. 27 (1988) 671-679.
//!   p. 672 Eqs. 2, 6, 7, 8, 10, 11 and Table I; p. 673 Table II; p. 675 Eqs. 14 to 27.
//! - [C84] Chung, T.H., Lee, L.L., Starling, K.E. Ind. Eng. Chem. Fundam. 23 (1984) 8-13 (dilute gas; same
//!   collision integral, p. 9 Eq. 2, and the same kappa table, p. 9 Table I).
//! - [LGE66] Lee, A.L., Gonzalez, M.H., Eakin, B.E. J. Pet. Technol. 18 (1966) 997-1000. p. 997 Eqs. 2 to 5;
//!   p. 999 Eqs. 6 to 9.
//!
//! Units inside the correlations are the papers' (g/mol, K, cm3/mol, debye, poise; LGE: deg R, g/cm3,
//! micropoise); the functions take and return SI.

use crate::{PhaseState, TransportComponent, TransportError, Transported};
use fs_components::Family;
use fs_numerics::math::{cbrt, exp, exp_m1, pow, sin};

/// One debye in C m (1e-21 / c).
pub(crate) const DEBYE: f64 = 1e-21 / 299_792_458.0;

/// Neufeld et al. collision integral, [C88] p. 672 Eq. 2 (constants as printed there and in [C84] p. 9 Eq. 2).
pub fn omega_v(t_star: f64) -> f64 {
    const A: f64 = 1.16145;
    const B: f64 = 0.14874;
    const C: f64 = 0.52487;
    const D: f64 = 0.77320;
    const E: f64 = 2.16178;
    const F: f64 = 2.43787;
    const G: f64 = -6.435e-4;
    const H: f64 = 7.27371;
    const S: f64 = 18.0323;
    const W: f64 = -0.76830;
    A / pow(t_star, B) + C / exp(D * t_star) + E / exp(F * t_star) + G * pow(t_star, B) * sin(S * pow(t_star, W) - H)
}

/// [C88] p. 673 Table II: a0(i), a1(i), a2(i), a3(i) for i = 1 to 10.
const TABLE_II: [[f64; 4]; 10] = [
    [6.32402, 50.41190, -51.68010, 1189.02000],
    [0.12102e-2, -0.11536e-2, -0.62571e-2, 0.37283e-1],
    [5.28346, 254.20900, -168.48100, 3898.27000],
    [6.62263, 38.09570, -8.46414, 31.41780],
    [19.74540, 7.63034, -14.35440, 31.52670],
    [-1.89992, -12.53670, 4.98529, -18.15070],
    [24.27450, 3.44945, -11.29130, 69.34660],
    [0.79716, 1.11764, 0.12348e-1, -4.11661],
    [-0.23816, 0.67695e-1, -0.81630, 4.02528],
    [0.68629e-1, 0.34793, 0.59256, -0.72663],
];

/// The Chung characterisation of a fluid or of a mixture's pseudo-pure fluid ([C88] Eqs. 16 to 22).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChungParams {
    /// K.
    pub tc: f64,
    /// cm3/mol.
    pub vc: f64,
    pub omega: f64,
    /// g/mol.
    pub m: f64,
    /// Dipole moment, debye.
    pub mu: f64,
    pub kappa: f64,
}

impl ChungParams {
    /// Reduced dipole moment, [C88] Eq. 8 (Eq. 22 for a mixture).
    pub fn mu_r(&self) -> f64 {
        131.3 * self.mu / (self.vc * self.tc).sqrt()
    }
}

/// One component's Chung inputs in SI: Tc K, Vc m3/mol, omega, M kg/mol, dipole C m, kappa.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ChungComponent {
    pub tc: f64,
    pub vc: f64,
    pub omega: f64,
    pub molar_mass: f64,
    pub dipole: f64,
    pub kappa: f64,
}

/// Mixing rules [C88] p. 675 Eqs. 14 to 27, binary parameters xi_ij = zeta_ij = 1.
pub fn chung_mix(x: &[f64], comps: &[ChungComponent]) -> ChungParams {
    let n = comps.len();
    let sigma: Vec<f64> = comps.iter().map(|c| 0.809 * cbrt(c.vc * 1e6)).collect(); // Eq. 4, angstrom
    let eps: Vec<f64> = comps.iter().map(|c| c.tc / 1.2593).collect(); // Eq. 5, K
    let m: Vec<f64> = comps.iter().map(|c| c.molar_mass * 1e3).collect();
    let mu: Vec<f64> = comps.iter().map(|c| c.dipole / DEBYE).collect();
    let (mut s3, mut es3, mut ws3, mut msum, mut mu4, mut kap) = (0.0, 0.0, 0.0, 0.0, 0.0, 0.0);
    for i in 0..n {
        for j in 0..n {
            let xx = x[i] * x[j];
            let sij = (sigma[i] * sigma[j]).sqrt(); // Eq. 23
            let eij = (eps[i] * eps[j]).sqrt(); // Eq. 24
            let wij = 0.5 * (comps[i].omega + comps[j].omega); // Eq. 25
            let mij = 2.0 * m[i] * m[j] / (m[i] + m[j]); // Eq. 26
            let kij = (comps[i].kappa * comps[j].kappa).sqrt(); // Eq. 27
            let sij3 = sij * sij * sij;
            s3 += xx * sij3; // Eq. 14
            es3 += xx * eij * sij3; // Eq. 15
            ws3 += xx * wij * sij3; // Eq. 18
            msum += xx * eij * sij * sij * mij.sqrt(); // Eq. 19
            mu4 += xx * mu[i] * mu[i] * mu[j] * mu[j] / (eij * sij3); // Eq. 20
            kap += xx * kij; // Eq. 21
        }
    }
    let sm = cbrt(s3);
    let em = es3 / s3;
    let mm = {
        let r = msum / (em * sm * sm);
        r * r
    };
    ChungParams {
        tc: 1.2593 * em, // Eq. 17
        vc: {
            let r = sm / 0.809;
            r * r * r
        }, // Eq. 16
        omega: ws3 / s3, // Eq. 18
        m: mm,           // Eq. 19
        mu: pow(mu4 * s3 * em, 0.25), // Eq. 20
        kappa: kap,      // Eq. 21
    }
}

/// Dilute-gas viscosity, poise, [C88] Eqs. 6 and 7.
pub fn chung_dilute_poise(p: &ChungParams, t: f64) -> f64 {
    let t_star = 1.2593 * t / p.tc; // Eqs. 3 and 5
    let mr = p.mu_r();
    let fc = 1.0 - 0.2756 * p.omega + 0.059035 * (mr * mr) * (mr * mr) + p.kappa; // Eq. 7
    4.0785e-5 * (p.m * t).sqrt() / (pow(p.vc, 2.0 / 3.0) * omega_v(t_star)) * fc // Eq. 6
}

/// [C88] Eq. 11 (viscosity, Table II) or Eq. 13 (conductivity, Table IV): coefficient i = r0 + r1 omega + r2 mu_r^4 +
/// r3 kappa.
pub(crate) fn coefficients<const N: usize>(table: &[[f64; 4]; N], p: &ChungParams) -> [f64; N] {
    let mr4 = {
        let m = p.mu_r();
        (m * m) * (m * m)
    };
    let mut c = [0.0; N];
    for (ci, r) in c.iter_mut().zip(table) {
        *ci = r[0] + r[1] * p.omega + r[2] * mr4 + r[3] * p.kappa;
    }
    c
}

/// The dense-fluid ratio of [C88]: G2 of Eq. 10 (with the A of Eq. 11) or H2 of Eq. 12 (with the B of Eq. 13), at
/// Y = rho Vc / 6. G2 = N(Y) / N(0), N(0) = c1 c4 + c2 + c3 (1-based as printed).
pub(crate) fn dense_ratio(c: &[f64], y: f64) -> f64 {
    let g1 = (1.0 - 0.5 * y) / ((1.0 - y) * (1.0 - y) * (1.0 - y));
    // (1 - exp(-c4 Y)) / Y, written with expm1 so that it tends to c4 as Y -> 0 without cancellation.
    let first = if y == 0.0 { c[3] } else { -exp_m1(-c[3] * y) / y };
    (c[0] * first + c[1] * g1 * exp(c[4] * y) + c[2] * g1) / (c[0] * c[3] + c[1] + c[2])
}

/// Dense-fluid viscosity, poise, [C88] Eqs. 10 and 11, at molar density `rho` in mol/cm3.
pub fn chung_poise(p: &ChungParams, t: f64, rho: f64) -> f64 {
    chung_poise_g2(p, t, rho).0
}

/// [`chung_poise`] and its G2.
fn chung_poise_g2(p: &ChungParams, t: f64, rho: f64) -> (f64, f64) {
    let t_star = 1.2593 * t / p.tc;
    let a = coefficients(&TABLE_II, p); // Eq. 11
    let y = rho * p.vc / 6.0;
    let g2 = dense_ratio(&a, y);
    let eta0 = chung_dilute_poise(p, t);
    let eta_k = eta0 * (1.0 / g2 + a[5] * y);
    let eta_p = 36.344e-6 * (p.m * p.tc).sqrt() / pow(p.vc, 2.0 / 3.0)
        * a[6]
        * y
        * y
        * g2
        * exp(a[7] + a[8] / t_star + a[9] / (t_star * t_star));
    (eta_k + eta_p, g2)
}

/// [C88] p. 673: the correlation's reduced-density limit rho Vc = 2.5, as Y = rho Vc / 6 (D153 Q-D6 (i)).
pub(crate) const Y_C88: f64 = 2.5 / 6.0;
/// Pole proximity r = |N(0)| / (|A1 A4| + |A2| + |A3|) below which G2 is refused (D153 Q-D6 (ii)). A guard value,
/// not a fit: healthy pure fluids have r = 1 except water 0.751 and hydrogen 0.723; helium 0.060 (D153).
const R_REFUSE: f64 = 0.7;
/// Below this r a computed value is warned as near the singularity (D153 Q-D10 (a)).
const R_WARN: f64 = 0.9;
/// Sampling steps of the root scan over 0 < Y <= Y_scan (D153 Q-D6 (i)).
const SCAN_STEPS: usize = 1000;

/// The pole proximity r of a dense-fluid ratio's coefficients (1 when the three terms of N(0) share a sign).
pub(crate) fn pole_proximity(c: &[f64]) -> f64 {
    let n0 = c[0] * c[3] + c[1] + c[2];
    n0.abs() / ((c[0] * c[3]).abs() + c[1].abs() + c[2].abs())
}

/// D153 Q-D6: Chung's dense-fluid viscosity term for this fluid or composition, checked at fluid level before a state
/// is evaluated. Refused (`Err`, the text) when the pole proximity r < 0.7 or G2 is not positive and finite anywhere on
/// 0 < Y <= max(Y_C88, Y of the state); otherwise `Ok(r)`.
pub(crate) fn viscosity_singularity(p: &ChungParams, y_state: f64) -> Result<f64, String> {
    let a = coefficients(&TABLE_II, p);
    let r = pole_proximity(&a);
    let text = || {
        format!(
            "{CHUNG}: Chung dense-fluid term singular for this mu_r (mu_r = {:.3}, r = {r:.3})",
            p.mu_r()
        )
    };
    if r.is_nan() || r < R_REFUSE {
        return Err(text());
    }
    if !scan_positive(&a, Y_C88.max(y_state)) || !g2_positive(dense_ratio(&a, y_state)) {
        return Err(text());
    }
    Ok(r)
}

/// D153 Q-D6 (i): G2 positive and finite on 0 < Y <= `y_scan`. Sampled at `SCAN_STEPS` points, the end point Y_scan
/// itself included, so a negative stretch that reaches Y_scan (the band-edge case: G2 of the methane + water band falls
/// monotonically in Y and first crosses zero at Y_scan) is caught however narrow it is; and every sampled local
/// minimum is refined by golden section over its two neighbouring steps, so an interior dip narrower than a step whose
/// minimum the grid brackets is caught too.
fn scan_positive(a: &[f64], y_scan: f64) -> bool {
    let positive = g2_positive;
    let y = |i: usize| y_scan * i as f64 / SCAN_STEPS as f64;
    let g: Vec<f64> = (0..=SCAN_STEPS).map(|i| dense_ratio(a, y(i))).collect();
    if !g.iter().all(|&v| positive(v)) {
        return false;
    }
    (1..SCAN_STEPS)
        .filter(|&i| g[i] <= g[i - 1] && g[i] <= g[i + 1])
        .all(|i| positive(golden_min(a, y(i - 1), y(i + 1))))
}

/// G2 positive and finite.
fn g2_positive(g: f64) -> bool {
    g.is_finite() && g > 0.0
}

/// The minimum of G2 on [lo, hi] by golden-section search (G2 unimodal there; 80 steps shrink the bracket by 0.618^80,
/// below round-off).
fn golden_min(a: &[f64], mut lo: f64, mut hi: f64) -> f64 {
    let k = 0.5 * (5.0_f64.sqrt() - 1.0);
    let mut x1 = hi - k * (hi - lo);
    let mut x2 = lo + k * (hi - lo);
    let (mut f1, mut f2) = (dense_ratio(a, x1), dense_ratio(a, x2));
    for _ in 0..80 {
        if f1 <= f2 {
            hi = x2;
            x2 = x1;
            f2 = f1;
            x1 = hi - k * (hi - lo);
            f1 = dense_ratio(a, x1);
        } else {
            lo = x1;
            x1 = x2;
            f1 = f2;
            x2 = lo + k * (hi - lo);
            f2 = dense_ratio(a, x2);
        }
    }
    f1.min(f2)
}

/// Chung viscosity, Pa s, of a phase at T (K) and molar density (mol/m3).
pub fn chung(x: &[f64], comps: &[ChungComponent], t: f64, molar_density: f64) -> f64 {
    let p = chung_mix(x, comps);
    0.1 * chung_poise(&p, t, molar_density * 1e-6)
}

/// The two constant sets [LGE66] prints.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum LgeSet {
    /// p. 997 Eqs. 3 to 5 (fitted with measured densities).
    Eq3To5,
    /// p. 999 Eqs. 7 to 9 (fitted with densities by Kay's method).
    Eq7To9,
}

/// Lee-Gonzalez-Eakin viscosity, Pa s, at T (K), mass density (kg/m3) and molar mass (kg/mol); [LGE66] Eq. 2 / 6.
pub fn lge(set: LgeSet, t: f64, density: f64, molar_mass: f64) -> f64 {
    let tr = 1.8 * t; // deg R
    let m = molar_mass * 1e3;
    let rho = density * 1e-3; // g/cm3
    let (k, x) = match set {
        LgeSet::Eq3To5 => (
            (7.77 + 0.0063 * m) * pow(tr, 1.5) / (122.4 + 12.9 * m + tr),
            2.57 + 1914.5 / tr + 0.0095 * m,
        ),
        LgeSet::Eq7To9 => (
            (9.4 + 0.02 * m) * pow(tr, 1.5) / (209.0 + 19.0 * m + tr),
            3.5 + 986.0 / tr + 0.01 * m,
        ),
    };
    let y = match set {
        LgeSet::Eq3To5 => 1.11 + 0.04 * x,
        LgeSet::Eq7To9 => 2.4 - 0.2 * x,
    };
    1e-7 * k * exp(x * pow(rho, y))
}

/// CAS numbers of compounds in families that mix polar and non-polar members (acid gas, inert, sulfur) that are
/// polar (D143 Q3 list: H2S, SO2, CO, COS, mercaptans).
const POLAR_CAS: &[&str] = &["7783-06-4", "7446-09-5", "630-08-0", "463-58-1", "74-93-1", "75-08-1"];
const AMMONIA: &str = "7664-41-7";
const NITROGEN: &str = "7727-37-9";
const CARBON_DIOXIDE: &str = "124-38-9";
const HELIUM: &str = "7440-59-7";

/// Polar for Chung (D143 Q3): needs a dipole moment. Pseudo-components (petroleum fractions) are non-polar.
pub(crate) fn polar(c: &TransportComponent) -> bool {
    if c.hypothetical {
        return false;
    }
    match c.family {
        Family::Water | Family::Alcohol | Family::Glycol | Family::Amine | Family::Refrigerant | Family::Other => true,
        Family::Paraffin | Family::Naphthene | Family::Aromatic | Family::Olefin => false,
        Family::AcidGas | Family::Inert | Family::Sulfur => POLAR_CAS.contains(&c.cas.as_str()),
    }
}

/// Hydrogen-bonding for Chung's kappa (D143 Q5): a missing table value is warned for these only.
fn hydrogen_bonding(c: &TransportComponent) -> bool {
    !c.hypothetical
        && (matches!(
            c.family,
            Family::Water | Family::Alcohol | Family::Glycol | Family::Amine
        ) || c.cas == AMMONIA)
}

const CHUNG: &str = "vapour viscosity (Chung)";

/// Mole fraction of polar components without a dipole moment that are taken with 0 (D178): on water, methanol, ethanol, ammonia and hydrogen
/// sulfide this costs at most 0.33 % at 5 mol %, on amines, glycol and R134a with an assumed 2 to 3.5 debye 0.5 %.
const NO_DIPOLE_MAX: f64 = 0.05;
/// Mole fraction of components without a critical volume that are left out (D178): 1.1 % at 0.5 mol %, 2.1 % at 1, with assumed volumes.
const NO_VC_MAX: f64 = 0.005;

/// The present components of a phase as Chung inputs (D143 Q3 to Q5), shared with the conductivity (M5-3, D146 Q6):
/// mole fractions and Chung data of the components with x > 0, their indices in `st.components`, and the kappa
/// warnings. Vc and (for a polar compound) the dipole moment are required, refused as `MissingData` under `method`.
pub(crate) type ChungInputs = (Vec<f64>, Vec<ChungComponent>, Vec<usize>, Vec<String>);

pub(crate) fn chung_inputs(st: &PhaseState, method: &'static str) -> Result<ChungInputs, TransportError> {
    let mut warnings = Vec::new();
    let mut x = Vec::new();
    let mut comps = Vec::new();
    let mut idx = Vec::new();
    // Traces without their data (D178): no critical volume, left out; no dipole moment, taken as 0.
    let without = |f: &dyn Fn(&TransportComponent) -> bool| {
        let c: Vec<_> = (st.components.iter().zip(st.x))
            .filter(|(c, x)| **x > 0.0 && f(c))
            .collect();
        let share = c.iter().fold(0.0, |s, (_, x)| s + **x);
        (
            share,
            c.iter().map(|(c, _)| c.name.as_str()).collect::<Vec<_>>().join(", "),
        )
    };
    let (no_vc, names) = without(&|c| c.vc.is_none());
    let leave_out = no_vc > 0.0 && no_vc <= NO_VC_MAX;
    if leave_out {
        warnings.push(format!(
            "Chung: {:.3} mol % of {names} left out: no critical volume; about 1 % at 0.5 mol % (D178)",
            100.0 * no_vc
        ));
    }
    let (no_dipole, names) = without(&|c| c.vc.is_some() && c.dipole.is_none() && polar(c));
    let zero_dipole = no_dipole <= NO_DIPOLE_MAX;
    if zero_dipole && no_dipole > 0.0 {
        warnings.push(format!(
            "Chung: {:.3} mol % of {names} with a dipole moment of 0, none in the database; at most 0.5 % at 5 mol % (D178)",
            100.0 * no_dipole
        ));
    }
    for (i, (c, &xi)) in st.components.iter().zip(st.x).enumerate() {
        if xi <= 0.0 || (leave_out && c.vc.is_none()) {
            continue;
        }
        let missing = |item| TransportError::MissingData {
            method,
            compound: c.name.clone(),
            item,
        };
        let vc = c.vc.ok_or_else(|| missing("Vc"))?;
        let dipole = match c.dipole {
            Some(d) => d,
            None if polar(c) && !zero_dipole => return Err(missing("dipole moment")),
            None => 0.0,
        };
        let kappa = match c.chung_kappa {
            Some(k) => k,
            None => {
                if hydrogen_bonding(c) {
                    warnings.push(format!(
                        "Chung: {} has no association factor in Chung et al. (1988) Table I; 0 used",
                        c.name
                    ));
                }
                0.0
            }
        };
        x.push(xi);
        idx.push(i);
        comps.push(ChungComponent {
            tc: c.tc,
            vc,
            omega: c.omega,
            molar_mass: c.molar_mass,
            dipole,
            kappa,
        });
    }
    if leave_out {
        for xi in &mut x {
            *xi /= 1.0 - no_vc;
        }
    }
    Ok((x, comps, idx, warnings))
}

/// Chung 1988 on one phase (D143): present components only; Vc and (for a polar compound) the dipole moment are
/// required; kappa 0 with a warning for a hydrogen-bonding compound outside Table I; range warnings Q7.
pub fn chung_phase(st: &PhaseState) -> Result<Transported, TransportError> {
    let (x, comps, _, mut warnings) = chung_inputs(st, CHUNG)?;
    let p = chung_mix(&x, &comps);
    let rho = st.molar_density();
    let tr = st.t / p.tc;
    let rho_r = rho * p.vc * 1e-6;
    if tr < 0.4 {
        warnings.push(format!(
            "Chung: T/Tc of the mixture {tr:.3} is below 0.4 (Chung et al. 1988, p. 673)"
        ));
    }
    if rho_r > 2.5 {
        warnings.push(format!(
            "Chung: reduced density {rho_r:.3} is above 2.5 (Chung et al. 1988, p. 673)"
        ));
    }
    if !(70.0..=973.0).contains(&st.t) {
        warnings.push(format!(
            "Chung: T = {:.2} K is outside the tested 70 to 973 K (Chung et al. 1988, p. 673)",
            st.t
        ));
    }
    if st.p > 344.7e6 {
        warnings.push(format!(
            "Chung: P = {:.4} MPa is above the tested 344.7 MPa (Chung et al. 1988, p. 673)",
            st.p * 1e-6
        ));
    }
    // D153 Q-D6: the fluid-level singularity guard, then the point-level check (G2 and eta positive and finite).
    let r = viscosity_singularity(&p, rho * 1e-6 * p.vc / 6.0).map_err(TransportError::Refused)?;
    if r < R_WARN {
        warnings.push(format!(
            "Chung: near Chung's dense-term singularity (r = {r:.3} < {R_WARN})"
        ));
    }
    let (poise, g2) = chung_poise_g2(&p, st.t, rho * 1e-6);
    if !(g2.is_finite() && g2 > 0.0 && poise.is_finite() && poise > 0.0) {
        return Err(TransportError::Refused(format!(
            "{CHUNG}: Chung dense-fluid term not positive at this state (G2 = {g2:.4e})"
        )));
    }
    Ok(Transported {
        info: Vec::new(),
        value: 0.1 * poise,
        warnings,
    })
}

/// Lee-Gonzalez-Eakin, Eqs. 6 to 9 (D143 Q1), on one phase; range and composition warnings Q7.
pub fn lge_phase(st: &PhaseState) -> Result<Transported, TransportError> {
    let mut warnings = Vec::new();
    // 100 F and 340 F; 8000 psia ([LGE66] p. 997).
    let (t_lo, t_hi) = ((100.0 + 459.67) / 1.8, (340.0 + 459.67) / 1.8);
    if !(t_lo..=t_hi).contains(&st.t) {
        warnings.push(format!(
            "Lee-Gonzalez-Eakin: T = {:.2} K is outside the data range 310.93 to 444.26 K (100 to 340 F; Lee et al. 1966)",
            st.t
        ));
    }
    let p_hi = 8000.0 * 6_894.757_293_168;
    if st.p > p_hi {
        warnings.push(format!(
            "Lee-Gonzalez-Eakin: P = {:.4} MPa is above the data range 55.158 MPa (8000 psia; Lee et al. 1966)",
            st.p * 1e-6
        ));
    }
    let mut non_hc = 0.0;
    for (c, &xi) in st.components.iter().zip(st.x) {
        let alkane = c.hypothetical || c.family == Family::Paraffin;
        let gas = [NITROGEN, CARBON_DIOXIDE, HELIUM].contains(&c.cas.as_str());
        if !alkane {
            non_hc += xi;
        }
        if !alkane && !gas && xi > 0.01 {
            warnings.push(format!(
                "Lee-Gonzalez-Eakin: {} at {:.2} mol % is outside the natural gases of the correlation (above 1 mol %)",
                c.name,
                100.0 * xi
            ));
        }
    }
    if non_hc > 0.05 {
        warnings.push(format!(
            "Lee-Gonzalez-Eakin: non-hydrocarbons {:.2} mol % exceed 5 mol %, outside the natural gases of the correlation",
            100.0 * non_hc
        ));
    }
    Ok(Transported {
        info: Vec::new(),
        value: lge(LgeSet::Eq7To9, st.t, st.density, st.molar_mass),
        warnings,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn c1() -> ChungComponent {
        ChungComponent {
            tc: 190.564,
            vc: 98.6e-6,
            omega: 0.0114,
            molar_mass: 0.016_043,
            dipole: 0.0,
            kappa: 0.0,
        }
    }
    fn water() -> ChungComponent {
        ChungComponent {
            tc: 647.096,
            vc: 55.9e-6,
            omega: 0.3443,
            molar_mass: 0.018_015,
            dipole: 1.8 * DEBYE,
            kappa: 0.075908,
        }
    }
    fn nc4() -> ChungComponent {
        ChungComponent {
            tc: 425.12,
            vc: 255.0e-6,
            omega: 0.200,
            molar_mass: 0.058_123,
            dipole: 0.0,
            kappa: 0.0,
        }
    }

    #[test]
    fn dense_tends_to_dilute() {
        let comps = [c1(), nc4(), water()];
        let x = [0.8, 0.15, 0.05];
        let p = chung_mix(&x, &comps);
        let d = chung_dilute_poise(&p, 350.0);
        // 1 Pa ideal gas at 350 K: rho = P / RT.
        let rho = 1.0 / (8.314_462_618 * 350.0) * 1e-6;
        assert!((chung_poise(&p, 350.0, rho) / d - 1.0).abs() < 1e-6);
        assert!((chung_poise(&p, 350.0, 0.0) / d - 1.0).abs() < 1e-15);
    }

    #[test]
    fn pure_limit_and_order() {
        let a = chung(&[1.0], &[nc4()], 400.0, 2000.0);
        let b = chung(&[0.0, 1.0, 0.0], &[c1(), nc4(), water()], 400.0, 2000.0);
        assert!((a / b - 1.0).abs() < 1e-12, "{a} {b}");
        let p = chung_mix(&[1.0], &[nc4()]);
        assert!((p.vc / 255.0 - 1.0).abs() < 1e-13 && (p.tc / 425.12 - 1.0).abs() < 1e-13);
        let u = chung(&[0.7, 0.2, 0.1], &[c1(), nc4(), water()], 320.0, 5000.0);
        let v = chung(&[0.1, 0.7, 0.2], &[water(), c1(), nc4()], 320.0, 5000.0);
        assert!((u / v - 1.0).abs() < 1e-12);
        assert!(u.is_finite() && u > 0.0);
    }

    #[test]
    fn lge_dilute_is_k() {
        for s in [LgeSet::Eq3To5, LgeSet::Eq7To9] {
            let v = lge(s, 330.0, 0.0, 0.019);
            assert!(v > 0.0 && v.is_finite());
        }
    }

    fn tc(name: &str, cas: &str, family: Family, vc: Option<f64>, dipole: Option<f64>) -> TransportComponent {
        TransportComponent {
            name: name.into(),
            cas: cas.into(),
            family,
            hypothetical: false,
            molar_mass: 0.03,
            tc: 400.0,
            pc: 5e6,
            omega: 0.1,
            vc,
            dipole,
            chung_kappa: None,
            parachor: None,
            cp_ig: None,
            cp_ig_strict: false,
            viscosity_correction: Vec::new(),
            tb: None,
            sg: None,
        }
    }

    fn state<'a>(x: &'a [f64], c: &'a [TransportComponent]) -> PhaseState<'a> {
        PhaseState {
            t: 350.0,
            p: 1e6,
            x,
            components: c,
            density: 10.0,
            molar_mass: 0.03,
        }
    }

    #[test]
    fn chung_refusals_and_kappa_warning() {
        let c1 = tc("A", "1", Family::Paraffin, Some(1e-4), None);
        // Missing Vc, present: refused naming the compound and "Vc"; absent (x = 0): ignored.
        let no_vc = tc("B", "2", Family::Paraffin, None, None);
        let e = chung_phase(&state(&[0.5, 0.5], &[c1.clone(), no_vc.clone()])).unwrap_err();
        assert_eq!(e.text(), "vapour viscosity (Chung): B has no Vc");
        assert!(chung_phase(&state(&[1.0, 0.0], &[c1.clone(), no_vc])).is_ok());
        // H2S (acid gas, polar) without a dipole: refused; CO2 (acid gas, non-polar): mu = 0.
        let h2s = tc("H2S", "7783-06-4", Family::AcidGas, Some(1e-4), None);
        assert!(matches!(
            chung_phase(&state(&[0.5, 0.5], &[c1.clone(), h2s])),
            Err(TransportError::MissingData {
                item: "dipole moment",
                ..
            })
        ));
        let co2 = tc("CO2", "124-38-9", Family::AcidGas, Some(1e-4), None);
        assert!(chung_phase(&state(&[0.5, 0.5], &[c1.clone(), co2])).is_ok());
        // A glycol with a dipole but no Table I kappa: computed, warned; a pseudo-component is non-polar.
        let glycol = tc("G", "3", Family::Glycol, Some(2e-4), Some(2.0 * DEBYE));
        let r = chung_phase(&state(&[0.9, 0.1], &[c1.clone(), glycol])).unwrap();
        assert_eq!(r.warnings.len(), 1, "{:?}", r.warnings);
        assert!(r.warnings[0].contains("G has no association factor"));
        let mut hypo = tc("C7+", "", Family::Other, Some(4e-4), None);
        hypo.hypothetical = true;
        assert!(chung_phase(&state(&[0.9, 0.1], &[c1, hypo])).is_ok());
    }

    #[test]
    fn lge_composition_warnings() {
        let c1 = tc("Methane", "74-82-8", Family::Paraffin, None, None);
        let n2 = tc("Nitrogen", "7727-37-9", Family::Inert, None, None);
        let h2s = tc("H2S", "7783-06-4", Family::AcidGas, None, None);
        let r = lge_phase(&state(&[0.94, 0.06, 0.0], &[c1.clone(), n2.clone(), h2s.clone()])).unwrap();
        assert_eq!(r.warnings.len(), 1, "{:?}", r.warnings);
        assert!(r.warnings[0].contains("non-hydrocarbons 6.00 mol %"));
        let r = lge_phase(&state(&[0.97, 0.01, 0.02], &[c1, n2, h2s])).unwrap();
        assert_eq!(r.warnings.len(), 1, "{:?}", r.warnings);
        assert!(r.warnings[0].contains("H2S at 2.00 mol %"));
    }

    /// A database-like fluid for the D153 guard tests: Tc K, Vc m3/mol, omega, M kg/mol, dipole debye, kappa.
    fn fluid(name: &str, family: Family, c: (f64, f64, f64, f64, f64, Option<f64>)) -> TransportComponent {
        let (tc_k, vc, omega, m, mu, kappa) = c;
        TransportComponent {
            tc: tc_k,
            omega,
            molar_mass: m,
            chung_kappa: kappa,
            ..tc(name, "0", family, Some(vc), Some(mu * DEBYE))
        }
    }
    const H2S: (f64, f64, f64, f64, f64, Option<f64>) = (373.1009, 98.154e-6, 0.1005, 0.034076, 0.97, None);
    const WATER: (f64, f64, f64, f64, f64, Option<f64>) =
        (647.096, 55.948e-6, 0.344292, 0.018015, 1.85, Some(0.075908));
    const METHANE: (f64, f64, f64, f64, f64, Option<f64>) = (190.564, 98.63e-6, 0.01142, 0.016043, 0.0, None);

    /// D153 Q-D6: H2S (mu_r 0.666, G2 through zero at Y = 0.244) is refused at fluid level, even in a dilute gas;
    /// water, with its dipole and kappa, is computed; the reason text names the singularity.
    #[test]
    fn singular_dense_term_refused() {
        let h2s = fluid("Hydrogen sulfide", Family::AcidGas, H2S);
        let e = chung_phase(&state(&[1.0], std::slice::from_ref(&h2s))).unwrap_err();
        let TransportError::Refused(text) = &e else {
            panic!("{e:?}")
        };
        assert!(
            text.starts_with("vapour viscosity (Chung): Chung dense-fluid term singular for this mu_r"),
            "{text}"
        );
        let water = fluid("Water", Family::Water, WATER);
        // Water's r is 0.751: computed, with the Q-D10 warning.
        let r = chung_phase(&state(&[1.0], std::slice::from_ref(&water))).unwrap();
        assert!(
            r.value > 0.0 && r.warnings.iter().any(|w| w.contains("(r = 0.751 < 0.9)")),
            "{:?}",
            r.warnings
        );
        // Helium-like (omega -0.384, non-polar): r = 0.06.
        let he = fluid(
            "Helium",
            Family::Inert,
            (5.1953, 57.521e-6, -0.3835, 0.004003, 0.0, None),
        );
        assert!(chung_phase(&state(&[1.0], std::slice::from_ref(&he))).is_err());
    }

    /// D153 Q-D6, Q-D10: methane + water crosses the G2 pole near x = 0.286. Both sides are refused (the root side by
    /// the scan, the other by r < 0.7), the shoulder is warned (r < 0.9), and away from it nothing is said.
    #[test]
    fn mixture_pole_band() {
        let c = [
            fluid("Methane", Family::Paraffin, METHANE),
            fluid("Water", Family::Water, WATER),
        ];
        let run = |xw: f64| chung_phase(&state(&[1.0 - xw, xw], &c));
        assert!(run(0.27).is_err());
        assert!(run(0.29).is_err());
        let near = (2900..3200).map(|i| f64::from(i) * 1e-4).find_map(|x| {
            run(x)
                .ok()
                .filter(|r| r.warnings.iter().any(|w| w.contains("singularity")))
        });
        assert!(near.is_some(), "no warned composition next to the band");
        let far = run(0.5).unwrap();
        assert!(
            far.warnings.iter().all(|w| !w.contains("singularity")),
            "{:?}",
            far.warnings
        );
        assert!(run(0.05).unwrap().warnings.iter().all(|w| !w.contains("singularity")));
    }

    /// D153 coordinator review: a G2 negative only on a stretch far narrower than a scan step is still refused. At the
    /// methane + water band edge G2 first crosses zero at Y_C88 itself; bisect to the composition where the negative
    /// stretch [Y_root, Y_C88] is under 1e-7 wide (a step is 4.2e-4) and check it is refused, and the composition just
    /// on the other side computed.
    #[test]
    fn narrow_negative_stretch_refused() {
        let c = [
            fluid("Methane", Family::Paraffin, METHANE),
            fluid("Water", Family::Water, WATER),
        ];
        let params = |xw: f64| {
            let x = [1.0 - xw, xw];
            let (xx, comps, _, _) = chung_inputs(&state(&x, &c), CHUNG).unwrap();
            chung_mix(&xx, &comps)
        };
        let g_end = |xw: f64| dense_ratio(&coefficients(&TABLE_II, &params(xw)), Y_C88);
        let (mut lo, mut hi) = (0.245, 0.25);
        assert!(g_end(lo) > 0.0 && g_end(hi) < 0.0);
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            if g_end(mid) > 0.0 { lo = mid } else { hi = mid }
        }
        let a = coefficients(&TABLE_II, &params(hi));
        let first_negative = (0..=1_000_000)
            .map(|k| Y_C88 * (1.0 - f64::from(k) * 1e-9))
            .take_while(|&y| dense_ratio(&a, y) <= 0.0)
            .count();
        assert!((1..100).contains(&first_negative), "{first_negative}");
        assert!(viscosity_singularity(&params(hi), 0.0).is_err());
        assert!(chung_phase(&state(&[1.0 - hi, hi], &c)).is_err());
        assert!(viscosity_singularity(&params(lo), 0.0).is_ok());
    }

    /// The pole proximity is 1 for a non-polar fluid of omega >= 0 (all terms of N(0) positive).
    #[test]
    fn pole_proximity_nonpolar() {
        for w in [0.0, 0.1, 0.3, 0.6, 0.9] {
            let p = ChungParams {
                tc: 400.0,
                vc: 100.0,
                omega: w,
                m: 30.0,
                mu: 0.0,
                kappa: 0.0,
            };
            assert_eq!(
                pole_proximity(&coefficients(&TABLE_II, &p)).to_bits(),
                1.0_f64.to_bits()
            );
            assert!(viscosity_singularity(&p, 0.1).is_ok());
        }
    }
}
