//! Liquid viscosity of petroleum phases cut by cut, from boiling point and specific gravity (D166): the default from API 20 up,
//! and by name.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Page images, values only:
//! - [T85] Twu, Ind. Eng. Chem. Process Des. Dev. 24 (1985) 1287-1293: kinematic viscosity at 100 and 210 F, Eqs. 3 to 16;
//!   temperature by Wright's form of the ASTM chart, Eqs. 17 to 22.
//! - [R05] Riazi 2005 (ASTM MNL50): Chevron blending index, Eq. 8.20; Kouzel's pressure correction, Eq. 8.22; dissolved
//!   gas, Eqs. 8.23, 8.24 (p. 337-338); pure liquids, Eq. 8.17 with Table 8.2 (pp. 335-337).
//! - Density: SG by ideal volume, to temperature by [PCS24] Eq. 5.7.

pub mod tuning;

use crate::PhaseState;
use crate::liquid_viscosity::{
    FluidClass, HEAVY_OIL_LOW_WATSON_K, HEAVY_OIL_T_WAX, LiquidComponent, LiquidViscosityError, average_molar_masses,
    cs_reference,
};
use fs_numerics::math;

/// Upper end of [T85]'s stated boiling points, 1800 R, in K.
pub const TWU_TB_MAX: f64 = 1000.0;
/// Lower end of the boiling points [T85] fitted, 580 R, in K: a compound boiling below it is dissolved gas here, the pentanes
/// excepted (its pure components start at C5).
pub const TWU_TB_MIN: f64 = 580.0 / 1.8;
const T100: f64 = 559.67;
const T210: f64 = 669.67;

/// Critical-point coordinate, SG and viscosities (210 F, 100 F; cSt) of the n-alkane of boiling point `tb`, R (Eqs. 12-16).
pub fn twu_reference(tb: f64) -> (f64, f64, f64) {
    let t13 = math::pow(tb, 13.0);
    let tc =
        tb / (0.533272 + 0.191017e-3 * tb + 0.779681e-7 * tb * tb - 0.284376e-10 * tb * tb * tb + 0.959468e28 / t13);
    let a = 1.0 - tb / tc;
    let sg = 0.843593 - 0.128624 * a - 3.36159 * a * a * a - 13749.5 * math::pow(a, 12.0);
    let v2 = math::exp(4.73227 - 27.0975 * a + 49.4491 * a * a - 50.4706 * a * a * a * a) - 1.5;
    let v1 = math::exp(0.801621 + 1.37179 * math::ln(v2));
    (sg, v2, v1)
}

/// Kinematic viscosity, cSt, at 210 F and 100 F of a petroleum fraction (Eq. 8) or a pure component (Eqs. 9-11);
/// `tb` in R.
pub fn twu(tb: f64, sg: f64, pure: bool) -> (f64, f64) {
    let (a, b) = twu_ln(tb, sg, pure);
    (math::exp(a), math::exp(b))
}

/// As [`twu`], ln cSt. The trace cuts of a long carbon-number split lie far beyond [T85]'s range, where the printed equations
/// pass 1e200 cSt; the blending indices stay finite there, so everything is carried as a logarithm.
fn twu_ln(tb: f64, sg: f64, pure: bool) -> (f64, f64) {
    let (sg0, v20, v10) = twu_reference(tb);
    let r = tb.sqrt();
    let square = |f: f64| {
        let q = (1.0 + 2.0 * f) / (1.0 - 2.0 * f);
        q * q
    };
    let dsg = if pure {
        let d = (sg - sg0) * (1.49546 - sg);
        let h = (-21.6364 + 844.687 / r) * d - (458.199 - 7543.00 / r) * d * d;
        d * square(h)
    } else {
        sg - sg0
    };
    let x = (1.99873 - 56.7394 / r).abs();
    let f2 = x * dsg - 21.1141 * dsg * dsg / r;
    let f1 = 1.33932 * x * dsg - 21.1141 * dsg * dsg / r;
    let k = 450.0 / tb;
    // ln(v + k) = l, so ln v = l + ln(1 - k exp(-l)).
    let ln_v = |reference: f64, f: f64| {
        let l = math::ln(reference + k) * square(f);
        l + math::ln(1.0 - k * math::exp(-l))
    };
    (ln_v(v20, f2), ln_v(v10, f1))
}

/// ln Z from ln v (Eq. 18): ln v + ln(1 + (0.7 + exp(...)) / v).
fn ln_z(ln_v: f64) -> f64 {
    let v = math::exp(ln_v);
    ln_v + math::ln(1.0 + (0.7 + math::exp(-1.47 - 1.84 * v - 0.51 * v * v)) / v)
}

/// ln v from ln Z (Eq. 19); past 1e8 cSt its terms are below 1e-8 of Z.
fn ln_v_of(ln_z: f64) -> f64 {
    if ln_z > 20.0 {
        return ln_z;
    }
    let q = math::exp(ln_z) - 0.7;
    math::ln(q - math::exp(-0.7487 - 3.295 * q + 0.6119 * q * q - 0.3193 * q * q * q))
}

/// Kinematic viscosity, cSt, at `t` K of a fraction or compound (Eqs. 17-22); `tb` in K.
pub fn twu_at(tb: f64, sg: f64, t: f64, pure: bool) -> f64 {
    math::exp(twu_ln_at(tb, sg, t, pure))
}

fn twu_ln_at(tb: f64, sg: f64, t: f64, pure: bool) -> f64 {
    ln_v_of(math::exp(twu_line(tb, sg, pure).at(t)))
}

/// The straight line of Eqs. 17 to 22: W = ln ln Z against ln T; `w1` at 100 F, `slope` below 0.
#[derive(Debug, Clone, Copy)]
struct Line {
    w1: f64,
    slope: f64,
}

impl Line {
    fn at(self, t: f64) -> f64 {
        self.w1 + self.slope * (math::ln(t * 1.8) - math::ln(T100))
    }
}

fn twu_line(tb: f64, sg: f64, pure: bool) -> Line {
    let (v2, v1) = twu_ln(tb * 1.8, sg, pure);
    let (w1, w2) = (math::ln(ln_z(v1)), math::ln(ln_z(v2)));
    let slope = (w1 - w2) / (math::ln(T100) - math::ln(T210));
    Line { w1, slope }
}

/// A row of [R05] Table 8.2: CAS, A to E, T min and max, K.
type Row = (&'static str, [f64; 5], f64, f64);

/// [R05] Table 8.2, the hydrocarbons from C3 up that the engine's database has (`validation/literature/riazi-2005`,
/// `riazi-2005-table-8.2-liquid-viscosity.csv`). n-Dodecane is left out: its A is misprinted.
const TABLE_8_2: &[Row] = &[
    ("74-98-6", [-6.928, 420.8, -0.6328, -1.713e-26, 10.0], 86.0, 360.0),
    ("106-97-8", [-7.247, 534.8, -0.5747, -4.662e-27, 10.0], 135.0, 420.0),
    ("75-28-5", [-18.34, 1020.0, 1.098, -6.1001e-27, 10.0], 190.0, 400.0),
    ("109-66-0", [-20.38, 1050.0, 1.487, -2.017e-27, 10.0], 143.0, 465.0),
    ("78-78-4", [-12.6, 889.11, 0.2047, 0.0, 0.0], 150.0, 310.0),
    ("463-82-1", [-56.06, 3029.0, 6.586, 0.0, 0.0], 257.0, 304.0),
    ("110-54-3", [-20.71, 1208.0, 1.499, 0.0, 0.0], 178.0, 343.0),
    ("142-82-5", [-24.45, 1533.0, 2.009, 0.0, 0.0], 183.0, 373.0),
    ("111-65-9", [-20.46, 1497.0, 1.379, 0.0, 0.0], 216.0, 399.0),
    ("111-84-2", [-21.15, 1658.0, 1.454, 0.0, 0.0], 219.0, 424.0),
    ("124-18-5", [-16.47, 1534.0, 0.7511, 0.0, 0.0], 243.0, 448.0),
    ("1120-21-4", [-19.32, 1793.0, 1.143, 0.0, 0.0], 248.0, 469.0),
    ("629-50-5", [-21.01, 2043.0, 1.369, 0.0, 0.0], 268.0, 509.0),
    ("629-59-4", [-20.49, 2088.0, 1.285, 0.0, 0.0], 279.0, 528.0),
    ("544-76-3", [-20.18, 2204.0, 1.229, 0.0, 0.0], 291.0, 564.0),
    ("112-95-8", [-18.31, 2284.0, 0.9548, 0.0, 0.0], 309.0, 617.0),
    ("287-92-3", [-3.261, 614.22, -1.156, 0.0, 0.0], 225.0, 325.0),
    ("96-37-7", [-1.855, 612.61, -1.377, 0.0, 0.0], 248.0, 353.0),
    ("110-82-7", [-69.31, 4086.0, 8.525, 0.0, 0.0], 285.0, 354.0),
    ("108-87-2", [-15.92, 1444.0, 0.6612, 2.183e-27, 10.0], 200.0, 393.0),
    ("71-43-2", [-7.37, 1038.0, -0.6181, -1.102e-28, 10.0], 279.0, 545.0),
    ("108-88-3", [-60.67, 3149.0, 7.482, -5.7092e-27, 10.0], 178.0, 384.0),
    ("100-41-4", [-10.45, 1048.0, -0.0715, 0.0, 0.0], 248.0, 413.0),
    ("95-47-6", [-15.68, 1404.0, 0.6641, 0.0, 0.0], 248.0, 418.0),
];

/// Last temperature of a compound's row, K.
fn table_end(cas: &str) -> f64 {
    TABLE_8_2.iter().find(|r| r.0 == cas).map_or(f64::INFINITY, |r| r.3)
}

/// Dynamic viscosity, mPa s, of a pure liquid by Eq. 8.17, inside the row's temperatures.
pub fn pure_liquid(cas: &str, t: f64) -> Option<f64> {
    let (_, [a, b, c, d, e], lo, hi) = TABLE_8_2.iter().find(|r| r.0 == cas)?;
    let power = if *d == 0.0 { 0.0 } else { d * math::pow(t, *e) };
    (*lo..=*hi)
        .contains(&t)
        .then(|| 1000.0 * math::exp(a + b / t + c * math::ln(t) + power))
}

/// The blending rules compared; only [`Blend::Chevron`] is the candidate (D166 Q2, fixed on its source).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Blend {
    /// [R05] Eq. 8.20: log v / (3 + log v), by volume.
    Chevron,
    /// ln ln Z (Eq. 18), by volume and by mass: reported beside it, no page in hand prints them as a blending rule.
    WaltherVolume,
    WaltherMass,
}

/// Blend, cSt, of (volume, mass, cSt).
pub fn blend(rule: Blend, parts: &[(f64, f64, f64)]) -> f64 {
    let ln: Vec<_> = parts.iter().map(|p| (p.0, p.1, math::ln(p.2))).collect();
    math::exp(blend_ln(rule, &ln))
}

/// As [`blend`], from and to ln cSt.
fn blend_ln(rule: Blend, parts: &[(f64, f64, f64)]) -> f64 {
    let average = |f: &dyn Fn(f64) -> f64, by_mass: bool| {
        let (mut s, mut w) = (0.0, 0.0);
        for (volume, mass, l) in parts {
            let share = if by_mass { *mass } else { *volume };
            s += share * f(*l);
            w += share;
        }
        s / w
    };
    // log v / (3 + log v), in natural logarithms: 3 decades are 3 ln 10.
    let three = 3.0 * std::f64::consts::LN_10;
    let lnln = |l: f64| math::ln(ln_z(l));
    match rule {
        Blend::Chevron => {
            let b = average(&|l| l / (three + l), false);
            three * b / (1.0 - b)
        }
        Blend::WaltherVolume => ln_v_of(math::exp(average(&lnln, false))),
        Blend::WaltherMass => ln_v_of(math::exp(average(&lnln, true))),
    }
}

/// Kouzel's pressure factor, [R05] Eq. 8.22, for `mu` mPa s at 1 atm and `p` Pa.
pub fn kouzel(mu: f64, p: f64) -> f64 {
    math::pow(
        10.0,
        (p * 1e-5 - 1.0133) / 10_000.0 * (-1.48 + 5.86 * math::pow(mu, 0.181)),
    )
}

/// Factor for dissolved gas, [R05] Eq. 8.23, first line: `mu` mPa s gas-free, `glr` m3/m3. Printed for 100 F, with a second line that
/// carries the result to T; used here at T itself, on the gas-free viscosity at T (this module's arrangement, D166). So the live
/// viscosity rises with the gas-free one at any `glr`, hence falls with T, and falls with `glr` for `mu` above (1.651 / 4.891)^3 = 0.0385.
pub fn dissolved_gas(mu: f64, glr: f64) -> f64 {
    let c = math::cbrt(mu);
    let q = (1.651 * glr + 137.0 * c + 538.4) / (c * (137.0 + 4.891 * glr) + 538.4);
    q * q * q
}

/// Which light components are dissolved gas (Eq. 8.23) and which enter the blend as liquids (D166 R3).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Gas {
    /// Propane and the butanes are liquids of measured viscosity (Table 8.2); everything lighter is gas.
    #[default]
    BelowPropane,
    /// Everything boiling below the pentanes is gas: compared only.
    BelowPentane,
}

/// The gas-free and live viscosity of a phase.
#[derive(Debug, Clone, PartialEq)]
pub struct CutViscosity {
    /// mPa s.
    pub value: f64,
    /// mPa s, gas-free and at 1 atm.
    pub dead: f64,
    /// Dissolved gas, m3/m3, and its mole fraction.
    pub glr: f64,
    pub gas_fraction: f64,
    /// Volume share of the liquid boiling above [`TWU_TB_MAX`].
    pub share_above_range: f64,
    /// Mole fraction left out of the blend: components with no specific gravity in hand (dissolved water, methanol).
    pub left_out: f64,
}

/// The phase at its T and P, or why not.
pub fn cut_by_cut(state: &PhaseState, rule: Blend, light: Gas) -> Result<CutViscosity, String> {
    let (mut gas, mut liquid, mut mass_l) = (0.0, 0.0, 0.0);
    // (volume at 60 F, mass, ln cSt at T)
    let mut cuts: Vec<(f64, f64, f64)> = Vec::new();
    let mut heavy = 0.0;
    let mut left_out = 0.0;
    for (x, c) in state.x.iter().zip(state.components) {
        if *x <= 0.0 {
            continue;
        }
        // Carbon dioxide sublimes: no normal boiling point, a dissolved gas.
        if c.cas == "124-38-9" {
            gas += x;
            continue;
        }
        let tb = c.tb.ok_or_else(|| format!("{} has no boiling point", c.name))?;
        let pentane = matches!(c.cas.as_str(), "109-66-0" | "78-78-4" | "463-82-1");
        let c3_c4 = light == Gas::BelowPropane && matches!(c.cas.as_str(), "74-98-6" | "106-97-8" | "75-28-5");
        if !c.hypothetical && tb < TWU_TB_MIN && !pentane && !c3_c4 {
            gas += x;
            continue;
        }
        let Some(sg) = known_sg(c) else {
            // Dissolved water, methanol and the like.
            left_out += x;
            continue;
        };
        // Above its table's last temperature a C3 or C4, below the range of [T85], keeps the table's last value.
        let table_t = if c3_c4 { state.t.min(table_end(&c.cas)) } else { state.t };
        let v = match pure_liquid(&c.cas, table_t) {
            Some(mu) if !c.hypothetical => math::ln(mu / density(sg, state.t) * 1e3),
            _ if c.hypothetical && !c.viscosity_correction.is_empty() => {
                tuning::corrected_ln_v(tb, sg, state.t, &c.viscosity_correction)
            }
            _ => twu_ln_at(tb, sg, state.t, !c.hypothetical),
        };
        let mass = x * c.molar_mass;
        if tb > TWU_TB_MAX {
            heavy += mass / sg;
        }
        cuts.push((mass / sg, mass, v));
        liquid += x;
        mass_l += mass;
    }
    if cuts.is_empty() {
        return Err("no liquid component".into());
    }
    let volume: f64 = cuts.iter().map(|c| c.0).fold(0.0, |a, b| a + b);
    let sg = mass_l / volume;
    let dead = math::exp(blend_ln(rule, &cuts)) * density(sg, state.t) * 1e-3;
    // [R05] Eq. 8.24; molar mass g/mol.
    let glr = 379.0 * gas / (liquid * (mass_l / liquid * 1e3) / (62.4 * sg));
    let live = dead * dissolved_gas(dead, glr);
    Ok(CutViscosity {
        value: live * kouzel(live, state.p),
        dead,
        glr,
        gas_fraction: gas / (gas + liquid),
        share_above_range: heavy / volume,
        left_out,
    })
}

/// Liquid density, kg/m3, at `t` K from SG 60 F / 60 F ([PCS24] Eq. 5.7 from 15 C).
fn density(sg: f64, t: f64) -> f64 {
    let rho = sg * fs_components::fluid::SG_DIVISOR;
    fs_thermo::density::pedersen_eq_5_7(rho, fs_thermo::density::PEDERSEN_T0, t)
}

/// Mole fraction of dissolved components (gas, water, methanol) up to which a phase takes the cuts alone: the measured live fluids
/// reach 0.71 (D166).
pub const DISSOLVED_MIN: f64 = 0.7;
/// Mole fraction of dissolved components from which it takes corresponding states alone: the coordinator's choice, not from a source.
pub const DISSOLVED_MAX: f64 = 0.9;
/// Mass fraction of petroleum pseudo-components up to which a phase takes corresponding states alone; the cuts alone from
/// [`HEAVY_OIL_MIN_MASS_FRACTION`](crate::liquid_viscosity::HEAVY_OIL_MIN_MASS_FRACTION) (D166: no step at that limit).
pub const PSEUDO_MASS_MIN: f64 = 0.3;
/// Kouzel's range, [R05] p. 337: about 1380 bar; dissolved gas not above 350 bar (p. 337).
const KOUZEL_P_MAX: f64 = 1380e5;
const GAS_P_MAX: f64 = 350e5;
/// Highest temperature of a measured oil compared, K ([PCS24] Table 10.7, 164 C). The correlation interpolates from 100 to 210 F.
const T_MEASURED_MAX: f64 = 437.15;
/// Volume share boiling above [`TWU_TB_MAX`] up to which the measured crudes showed no loss (D166).
const ABOVE_RANGE_WARN: f64 = 0.25;
/// Above this gas-free viscosity, mPa s, Kouzel's slope was up to 1.5 times the measured one (Lindeloff's oils 5 to 7, D166).
const KOUZEL_STEEP_MU: f64 = 1000.0;

/// A viscosity of [`petroleum`], with what gave it.
#[derive(Debug, Clone, PartialEq)]
pub struct PetroleumViscosity {
    /// Pa s.
    pub value: f64,
    /// Methane reference temperature, K.
    pub t0: f64,
    /// Weight of corresponding states, 0 to 1.
    pub cs_weight: f64,
    pub warnings: Vec<String>,
    /// As [`crate::Transported::info`].
    pub info: Vec<String>,
}

/// Specific gravity of a component for the blend, where one is in hand.
fn known_sg(c: &crate::TransportComponent) -> Option<f64> {
    c.sg.or_else(|| fs_components::assay::cut::table_2_1_sg(&c.cas))
        .or_else(|| fs_components::assay::cut::light_end_sg(&c.cas))
}

/// Is component `c` dissolved rather than blended: lighter than propane, or a defined compound with no specific gravity (water,
/// methanol).
fn is_gas(c: &crate::TransportComponent) -> bool {
    let liquid = matches!(
        c.cas.as_str(),
        "74-98-6" | "106-97-8" | "75-28-5" | "109-66-0" | "78-78-4" | "463-82-1"
    );
    !c.hypothetical
        && !liquid
        && (c.cas == "124-38-9" || c.tb.is_some_and(|tb| tb < TWU_TB_MIN) || known_sg(c).is_none())
}

/// Weight of corresponding states in a phase: 0 up to [`DISSOLVED_MIN`] dissolved, 1 from `dissolved_max`, linear between; the same from
/// half to [`PSEUDO_MASS_MIN`] of petroleum by mass. A function of the composition alone, so it cannot bend the curve in T or P.
pub fn cs_weight(state: &PhaseState, dissolved_max: f64) -> f64 {
    let dissolved: f64 = (state.x.iter().zip(state.components))
        .filter(|(_, c)| is_gas(c))
        .fold(0.0, |s, (x, _)| s + x);
    let gas = ((dissolved - DISSOLVED_MIN) / (dissolved_max - DISSOLVED_MIN)).clamp(0.0, 1.0);
    let full = crate::liquid_viscosity::HEAVY_OIL_MIN_MASS_FRACTION;
    let pseudo = crate::liquid_viscosity::pseudo_mass_fraction(state);
    let petroleum = ((pseudo - PSEUDO_MASS_MIN) / (full - PSEUDO_MASS_MIN)).clamp(0.0, 1.0);
    1.0 - (1.0 - gas) * petroleum
}

/// Viscosity of a petroleum phase (D166): cut by cut, with corresponding states averaged in (ln viscosity, by [`cs_weight`]) for very
/// gas-rich liquids and for those with little petroleum.
pub fn petroleum(state: &PhaseState, comps: &[LiquidComponent]) -> Result<PetroleumViscosity, LiquidViscosityError> {
    const NAME: &str = "liquid viscosity (petroleum cuts)";
    let r = cs_reference(state.t, state.p, state.x, comps)?;
    let w = cs_weight(state, DISSOLVED_MAX);
    if w >= 1.0 {
        return Ok(PetroleumViscosity {
            value: r.viscosity()?,
            t0: r.t0,
            cs_weight: 1.0,
            warnings: r.range_warning().into_iter().collect(),
            info: Vec::new(),
        });
    }
    let cuts = cut_by_cut(state, Blend::Chevron, Gas::BelowPropane)
        .map_err(|why| LiquidViscosityError::CutsNotPossible { why })?;
    let new = cuts.value * 1e-3;
    // The classes were measured on gas-free crudes: the class of the phase without its dissolved components.
    let dead: Vec<f64> = (state.x.iter().zip(state.components))
        .map(|(x, c)| if is_gas(c) { 0.0 } else { *x })
        .collect();
    let total = dead.iter().fold(0.0, |s, x| s + x);
    let dead: Vec<f64> = dead.iter().map(|x| x / total).collect();
    let (mn, mw) = average_molar_masses(&dead, comps);
    let gravity = state.pseudo_gravity_and_watson_k();
    let measured = tuning::Measured::of(state);
    let (mut warnings, mut info) = (Vec::new(), Vec::new());
    let mut value = new;
    let mut with_cs = String::new();
    if w > 0.0 {
        let cs = r.viscosity()?;
        value = math::exp(w * math::ln(cs) + (1.0 - w) * math::ln(new));
        with_cs =
            format!(", averaged with corresponding states (weight {w:.2}) for its content of gas and light components");
        warnings.extend(r.range_warning());
        if cs > 2.0 * new || new > 2.0 * cs {
            warnings.push(format!(
                "{NAME}: the two averaged values differ by more than a factor of 2 (corresponding states {cs:.3e} Pa s, cuts {new:.3e} Pa s)"
            ));
        }
    }
    // Inside its class the accuracy is information; outside it, a warning (the coordinator's ruling, 2026-12-23).
    let class = FluidClass::of(mn, mw, gravity.map(|g| g.0));
    let known = matches!(class, FluidClass::Ordinary | FluidClass::Broad);
    if let Some(m) = &measured {
        m.messages(NAME, class == FluidClass::Heavy, &mut warnings, &mut info);
    }
    // With measured viscosities behind (nearly) all of the petroleum, the accuracy of the uncorrected method says nothing.
    let corrected = measured.as_ref().is_some_and(tuning::Measured::covers);
    if corrected && w > 0.0 {
        info.push(format!("{NAME}: the corrected value{with_cs}"));
    }
    if !corrected {
        if known { &mut info } else { &mut warnings }.push(format!(
        "{NAME}: each cut from its boiling point and specific gravity (Twu 1985), blended by the Chevron index{with_cs}; an estimate: {}",
        accuracy(class)
    ));
        match gravity.map(|g| g.1) {
        Some(k) if k < HEAVY_OIL_LOW_WATSON_K => warnings.push(format!(
            "{NAME}: it can also be too low, the unsafe side for pumps and lines. Take that as likely here: the Watson K of the petroleum part is \
             {k:.2}, and of the measured crudes below {HEAVY_OIL_LOW_WATSON_K} it was low by more than a factor of 2 on 15 of 30, against 9 of \
             124 above (a sign found on those same data)"
        )),
        _ => info.push(format!(
            "{NAME}: it can also be too low, the unsafe side for pumps and lines: by more than a factor of 2 on 24 of 154 measured crudes"
        )),
    }
    }
    if cuts.gas_fraction > 0.0 {
        info.push(format!(
            "{NAME}: {:.1} mol % dissolved gas: its effect from Riazi 2005 Eq. 8.23; on 6 measured live oils of API 24 to 35 the value was within \
             a factor of 1.4",
            cuts.gas_fraction * 100.0
        ));
        if corrected {
            info.push(format!(
                "{NAME}: with the gas-free viscosity measured, the gas relation is what is left: on three measured live oils of API 24 to 35 \
                 the value was 0.5 to 0.85 of the measured one, lower the more gas, and on seven below API 20 within a factor of 1.4 (RMS)"
            ));
        }
    }
    if cuts.gas_fraction > DISSOLVED_MIN {
        warnings.push(format!(
            "{NAME}: no measured liquid with more than {:.0} mol % dissolved gas is behind this value; with carbon dioxide it can rise, on \
             some light oils by up to 1.7 times, as more dissolves",
            DISSOLVED_MIN * 100.0
        ));
    }
    if cuts.share_above_range > 0.0 {
        let to = if cuts.share_above_range > ABOVE_RANGE_WARN {
            &mut warnings
        } else {
            &mut info
        };
        to.push(format!(
            "{NAME}: {:.0} % of the liquid volume boils above {TWU_TB_MAX} K, the end of the correlation's range; no loss was seen on measured \
             crudes up to {:.0} %",
            cuts.share_above_range * 100.0,
            ABOVE_RANGE_WARN * 100.0
        ));
    }
    if cuts.left_out > 0.0 {
        info.push(format!(
            "{NAME}: {:.2} mol % of components with no specific gravity in hand (such as dissolved water) left out: their effect on the \
             viscosity is not in the value",
            cuts.left_out * 100.0
        ));
    }
    if !(HEAVY_OIL_T_WAX..=T_MEASURED_MAX).contains(&state.t) {
        let wax = if state.t < HEAVY_OIL_T_WAX {
            "; below it wax can also make it fail"
        } else {
            ""
        };
        warnings.push(format!(
            "{NAME}: {:.1} K is outside {HEAVY_OIL_T_WAX} to {T_MEASURED_MAX} K, the temperatures of the measured oils it was compared with{wax}",
            state.t
        ));
    }
    if state.p > KOUZEL_P_MAX {
        warnings.push(format!(
            "{NAME}: {:.1} MPa is above 138 MPa, the end of the pressure correction (Kouzel)",
            state.p * 1e-6
        ));
    }
    if cuts.dead > KOUZEL_STEEP_MU && state.p > 1e6 {
        warnings.push(format!(
            "{NAME}: for an oil this viscous the pressure correction (Kouzel) was up to 1.5 times steeper than measured"
        ));
    }
    if cuts.gas_fraction > 0.0 && state.p > GAS_P_MAX {
        warnings.push(format!(
            "{NAME}: {:.1} MPa is above 35 MPa, the end of the dissolved-gas relation",
            state.p * 1e-6
        ));
    }
    Ok(PetroleumViscosity {
        value,
        t0: r.t0,
        cs_weight: w,
        warnings,
        info,
    })
}

/// Measured on the crudes of the ADIOS database at 30 C and above (D166), by class of the phase.
fn accuracy(class: FluidClass) -> &'static str {
    match class {
        FluidClass::Ordinary => {
            "on 52 measured crudes of its class it was within a factor of 2 for 83 % and of 5 for 90 %, 30 % low on average"
        }
        FluidClass::Broad => "on 80 measured crudes of its class it was within a factor of 2 for 95 % and of 3 for all",
        FluidClass::Extrapolated => {
            "on 6 measured crudes of its class (molar mass outside 115 to 315) it was within a factor of 2 for all"
        }
        FluidClass::Heavy => {
            "for an oil this heavy (API below 20) it is not reliable: on 16 measured crudes of its class it was within a factor of 2 for 25 % \
             and of 5 for 50 %, 4 times too low on average"
        }
    }
}
