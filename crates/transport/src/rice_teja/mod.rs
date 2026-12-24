//! Rice-Teja corresponding-states thermal conductivity of hydrocarbon liquids with a reference library (task M5-3b,
//! D148 stage 2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Teja and Rice 1981 (Chem. Eng. Sci. 36, 417-422): `phi = M^1/2 Vc^2/3 Tc^-1/2` (eq 3) and
//! `(lambda phi) = (lambda phi)_r1 + (omega - omega_r1)/(omega_r2 - omega_r1) ((lambda phi)_r2 - (lambda phi)_r1)` (eq 6),
//! the references taken at the fluid's reduced temperature and pressure; mixtures by the one-fluid rules eqs 7-12 with
//! psi = 1 and the one-fluid Pcm = Zcm R Tcm/Vcm, Zcm = sum x Zc (Q-RT10). Rulings (D148): a pure library member takes
//! its own reference (Q-RT13); any other fluid takes its rule R-L pair (same family, nearest omega below and above,
//! never the fluid itself), which is also the leave-one-out validation path for every pure fluid;
//! a reference state at or below its saturation pressure takes the saturated liquid (Q-RT2); every reference state above
//! Tr 0.9, or outside its correlation and EOS range, is refused (Q-RT6, rule R-L 3); database Tc, Pc, Vc, omega and M
//! for the fluid and the references alike (Q-RT7).

mod eos_data;
pub(crate) mod helmholtz;
pub(crate) mod references;

use crate::{PhaseState, TransportError, Transported};
use fs_components::Family;
use fs_numerics::math;
use references::Reference;

pub const RICE_TEJA: &str = "Rice-Teja";

/// Highest reduced temperature at which a reference is used (D148 Q-RT6).
pub const TR_MAX: f64 = 0.9;

/// Database constants (Q-RT7) of a fluid: kg/mol, K, Pa, m3/mol.
#[derive(Debug, Clone, Copy)]
struct Fluid {
    m: f64,
    tc: f64,
    pc: f64,
    vc: f64,
    omega: f64,
}

impl Fluid {
    /// eq 3, SI units throughout (the units cancel in eq 6).
    fn phi(&self) -> f64 {
        math::pow(self.m, 0.5) * math::pow(self.vc, 2.0 / 3.0) / math::pow(self.tc, 0.5)
    }
}

fn refused(why: String) -> TransportError {
    TransportError::Refused(format!(
        "{RICE_TEJA} (D148): {why}; Chung or Pedersen CS can be chosen explicitly"
    ))
}

/// A library member with its database constants and family.
#[derive(Clone, Copy)]
struct Member {
    name: &'static str,
    cas: &'static str,
    /// `None` for a member the rulings place in the library but that is not built yet ([`references::PENDING`]).
    reference: Option<&'static Reference>,
    fluid: Fluid,
    family: Family,
}

fn members() -> Result<Vec<Member>, TransportError> {
    let db = fs_components::Database::builtin();
    let built = references::LIBRARY.iter().map(|r| (r.name, r.cas, Some(r)));
    let pending = references::PENDING.iter().map(|&(name, cas, _)| (name, cas, None));
    built
        .chain(pending)
        .map(|(name, cas, reference)| {
            let c = db.find(cas).ok_or_else(|| TransportError::MissingData {
                method: RICE_TEJA,
                compound: name.to_string(),
                item: "database entry (reference fluid)",
            })?;
            let vc = c.vc.map(|v| v.value).ok_or_else(|| TransportError::MissingData {
                method: RICE_TEJA,
                compound: name.to_string(),
                item: "critical volume (reference fluid)",
            })?;
            Ok(Member {
                name,
                cas,
                reference,
                fluid: Fluid {
                    m: c.molar_mass.value,
                    tc: c.tc.value,
                    pc: c.pc.value,
                    vc,
                    omega: c.omega.value,
                },
                family: c.family,
            })
        })
        .collect()
}

/// Rule R-L: the member of `family` with the largest omega below `omega` and the one with the smallest above, never
/// the fluid itself (`cas`).
fn pair(lib: &[Member], family: Family, omega: f64, cas: &str, name: &str) -> Result<(Member, Member), TransportError> {
    let pool = lib
        .iter()
        .filter(|m| m.family == family && !m.cas.eq_ignore_ascii_case(cas));
    let lo = pool
        .clone()
        .filter(|m| m.fluid.omega < omega)
        .max_by(|a, b| a.fluid.omega.total_cmp(&b.fluid.omega));
    let hi = pool
        .filter(|m| m.fluid.omega > omega)
        .min_by(|a, b| a.fluid.omega.total_cmp(&b.fluid.omega));
    match (lo, hi) {
        (Some(a), Some(b)) => Ok((*a, *b)),
        _ => Err(refused(format!(
            "{name} (acentric factor {omega:.4}, family {}) has no library reference on both sides in its family",
            family_name(family)
        ))),
    }
}

fn family_name(f: Family) -> &'static str {
    match f {
        Family::Paraffin => "paraffin",
        Family::Aromatic => "aromatic",
        Family::Naphthene => "naphthene",
        Family::Olefin => "olefin",
        _ => "other",
    }
}

fn not_built(m: &Member) -> TransportError {
    let why = references::PENDING.iter().find(|p| p.1 == m.cas).map_or("", |p| p.2);
    refused(format!("the reference {} is not built yet ({why})", m.name))
}

/// (lambda phi) of one reference at reduced `tr`, `pr`: W/(m K) times its phi.
fn reference_lphi(m: &Member, tr: f64, pr: f64) -> Result<f64, TransportError> {
    let Some(r) = m.reference else {
        return Err(not_built(m));
    };
    if tr > TR_MAX {
        return Err(refused(format!(
            "reduced temperature {tr:.3} is above {TR_MAX} for the reference {}",
            r.name
        )));
    }
    let t = tr * m.fluid.tc;
    let p = pr * m.fluid.pc;
    if t < r.t_min || p > r.p_max {
        return Err(refused(format!(
            "the reference {} would be at {t:.2} K and {:.3} MPa, outside its range ({} K, {} MPa)",
            r.name,
            p / 1e6,
            r.t_min,
            r.p_max / 1e6
        )));
    }
    let sat = r
        .eos
        .saturation(t)
        .ok_or_else(|| refused(format!("no saturation for the reference {} at {t:.2} K", r.name)))?;
    let rho = if p <= sat.p {
        sat.rho_liquid
    } else {
        r.eos
            .liquid_density(t, p, sat.rho_liquid)
            .ok_or_else(|| refused(format!("no liquid root for the reference {} at {t:.2} K", r.name)))?
    };
    Ok((r.conductivity)(t, rho) * m.fluid.phi())
}

/// eq 6 between the two references.
fn interpolate(omega: f64, a: &Member, b: &Member, tr: f64, pr: f64) -> Result<f64, TransportError> {
    let la = reference_lphi(a, tr, pr)?;
    let lb = reference_lphi(b, tr, pr)?;
    Ok(la + (omega - a.fluid.omega) / (b.fluid.omega - a.fluid.omega) * (lb - la))
}

/// One component of the phase as the method sees it.
struct Component<'a> {
    name: &'a str,
    cas: &'a str,
    family: Family,
    fluid: Fluid,
}

fn component<'a>(c: &'a crate::TransportComponent) -> Result<Component<'a>, TransportError> {
    let vc = c.vc.ok_or_else(|| TransportError::MissingData {
        method: RICE_TEJA,
        compound: c.name.clone(),
        item: "critical volume",
    })?;
    Ok(Component {
        name: &c.name,
        cas: &c.cas,
        family: c.family,
        fluid: Fluid {
            m: c.molar_mass,
            tc: c.tc,
            pc: c.pc,
            vc,
            omega: c.omega,
        },
    })
}

/// Can the library stand for this component, by its own reference or a family pair?
pub(crate) fn has_reference(c: &crate::TransportComponent) -> bool {
    let (Ok(lib), Ok(c)) = (members(), component(c)) else {
        return false;
    };
    references_of(&lib, &c).is_ok()
}

/// (lambda phi) of a mixture key component (D148 (ii)): its own reference if it is a library member, else its family
/// pair by eq 6.
fn key_lphi(lib: &[Member], c: &Component, tr: f64, pr: f64) -> Result<f64, TransportError> {
    if let Some(m) = lib.iter().find(|m| m.cas.eq_ignore_ascii_case(c.cas)) {
        return reference_lphi(m, tr, pr);
    }
    let (a, b) = pair(lib, c.family, c.fluid.omega, c.cas, c.name)?;
    interpolate(c.fluid.omega, &a, &b, tr, pr)
}

/// Thermal conductivity, W/(m K), of a hydrocarbon liquid phase by Rice-Teja.
pub fn rice_teja_phase(st: &PhaseState) -> Result<Transported, TransportError> {
    phase(st, false)
}

/// Validation only (D148 Q-RT13): as [`rice_teja_phase`], except that a pure fluid always takes its rule R-L pair,
/// never its own reference (leave-one-out), so the method is measured on fluids it has no reference for.
pub fn rice_teja_leave_one_out(st: &PhaseState) -> Result<Transported, TransportError> {
    phase(st, true)
}

/// The components present with their mole fractions, and the sum of these.
fn present<'a>(st: &PhaseState<'a>) -> Result<(Vec<(Component<'a>, f64)>, f64), TransportError> {
    let mut comps = Vec::new();
    for (c, &x) in st.components.iter().zip(st.x) {
        if x > 0.0 {
            comps.push((component(c)?, x));
        }
    }
    let total: f64 = comps.iter().map(|(_, x)| x).sum();
    if comps.is_empty() || total <= 0.0 {
        return Err(refused("the phase has no components".to_string()));
    }
    Ok((comps, total))
}

fn phase(st: &PhaseState, leave_one_out: bool) -> Result<Transported, TransportError> {
    let lib = members()?;
    let (comps, total) = present(st)?;
    let value = if comps.len() == 1 {
        let c = &comps[0].0;
        let (tr, pr) = (st.t / c.fluid.tc, st.p / c.fluid.pc);
        let lphi = if leave_one_out {
            let (a, b) = pair(&lib, c.family, c.fluid.omega, c.cas, c.name)?;
            interpolate(c.fluid.omega, &a, &b, tr, pr)?
        } else {
            // A library member takes its own reference (Q-RT13), the mixture rule's pure limit.
            key_lphi(&lib, c, tr, pr)?
        };
        lphi / c.fluid.phi()
    } else {
        mixture(&lib, &comps, total, st.t, st.p)?
    };
    Ok(Transported {
        info: Vec::new(),
        value,
        warnings: Vec::new(),
    })
}

/// The one fluid of a mixture (D148 (ii)): eqs 7-12 with psi = 1, M mole-averaged, Pcm one-fluid (Q-RT10); every component
/// must be representable.
struct OneFluid {
    tcm: f64,
    pcm: f64,
    phi: f64,
}

fn one_fluid(lib: &[Member], comps: &[(Component, f64)], total: f64) -> Result<OneFluid, TransportError> {
    for (c, _) in comps {
        let member = lib.iter().any(|m| m.cas.eq_ignore_ascii_case(c.cas));
        if !member {
            pair(lib, c.family, c.fluid.omega, c.cas, c.name)?;
        }
    }
    let x: Vec<f64> = comps.iter().map(|(_, x)| x / total).collect();
    let f: Vec<Fluid> = comps.iter().map(|(c, _)| c.fluid).collect();
    let (mut vcm, mut tvm) = (0.0, 0.0);
    for i in 0..f.len() {
        for j in 0..f.len() {
            // eqs 11 and 12, psi_ij = 1.
            let s = math::cbrt(f[i].vc) + math::cbrt(f[j].vc);
            let vij = s * s * s / 8.0;
            vcm += x[i] * x[j] * vij;
            tvm += x[i] * x[j] * math::pow(f[i].tc * f[i].vc * f[j].tc * f[j].vc, 0.5);
        }
    }
    let tcm = tvm / vcm;
    let mm: f64 = x.iter().zip(&f).map(|(x, f)| x * f.m).sum();
    // Q-RT10: Zc,i = Pc,i Vc,i/(R Tc,i) from the database; R cancels in Pcm = (sum x Zc,i) R Tcm/Vcm.
    let zc_over_r: f64 = x.iter().zip(&f).map(|(x, f)| x * f.pc * f.vc / f.tc).sum();
    let pcm = zc_over_r * tcm / vcm;
    let phi = math::pow(mm, 0.5) * math::pow(vcm, 2.0 / 3.0) / math::pow(tcm, 0.5);
    Ok(OneFluid { tcm, pcm, phi })
}

/// Eq 6 for any number of components (D172): the value of each component's reference at the mixture's reduced state,
/// weighted by mole fraction. For two components it is eq 6 between them, since omega is mole-averaged too. A
/// component whose reference does not cover the state takes its value at the nearest state it covers.
fn mixture(lib: &[Member], comps: &[(Component, f64)], total: f64, t: f64, p: f64) -> Result<f64, TransportError> {
    let OneFluid { tcm, pcm, phi } = one_fluid(lib, comps, total)?;
    let (tr, pr) = (t / tcm, p / pcm);
    if tr > TR_MAX {
        return Err(refused(format!(
            "reduced temperature {tr:.3} of the mixture is above {TR_MAX}"
        )));
    }
    let limits = limits(lib, comps, total)?;
    if tr < limits.tr_min || pr > limits.pr_max {
        return Err(refused(format!(
            "the mixture at {t:.2} K and {:.3} MPa is outside the range of its references ({:.2} K, {:.1} MPa)",
            p / 1e6,
            limits.tr_min * tcm,
            limits.pr_max * pcm / 1e6
        )));
    }
    let mut lphi = 0.0;
    for (c, x) in comps {
        lphi += x / total * held_lphi(lib, c, tr, pr)?;
    }
    Ok(lphi / phi)
}

/// The references of a component: its own if it is a library member, else its family pair.
fn references_of(lib: &[Member], c: &Component) -> Result<Vec<Member>, TransportError> {
    if let Some(m) = lib.iter().find(|m| m.cas.eq_ignore_ascii_case(c.cas)) {
        return Ok(vec![*m]);
    }
    let (a, b) = pair(lib, c.family, c.fluid.omega, c.cas, c.name)?;
    Ok(vec![a, b])
}

/// The reduced states a component's references cover.
#[derive(Clone, Copy)]
struct Limits {
    tr_min: f64,
    pr_max: f64,
}

fn component_limits(lib: &[Member], c: &Component) -> Result<Limits, TransportError> {
    let mut out = Limits {
        tr_min: 0.0,
        pr_max: f64::INFINITY,
    };
    for m in references_of(lib, c)? {
        let r = m.reference.ok_or_else(|| not_built(&m))?;
        out.tr_min = out.tr_min.max(r.t_min / m.fluid.tc);
        out.pr_max = out.pr_max.min(r.p_max / m.fluid.pc);
    }
    Ok(out)
}

/// The limits of a mixture: those of its components, weighted by mole fraction, so that they change smoothly with the
/// composition and a trace does not set them.
fn limits(lib: &[Member], comps: &[(Component, f64)], total: f64) -> Result<Limits, TransportError> {
    let (mut tr_min, mut per_pr_max) = (0.0, 0.0);
    for (c, x) in comps {
        let l = component_limits(lib, c)?;
        tr_min += x / total * l.tr_min;
        per_pr_max += x / total / l.pr_max;
    }
    Ok(Limits {
        tr_min,
        pr_max: 1.0 / per_pr_max,
    })
}

/// [`key_lphi`] at the nearest state the component's references cover.
fn held_lphi(lib: &[Member], c: &Component, tr: f64, pr: f64) -> Result<f64, TransportError> {
    // Just inside, so that rounding does not put the state outside.
    const IN: f64 = 1e-12;
    let l = component_limits(lib, c)?;
    key_lphi(lib, c, tr.max(l.tr_min * (1.0 + IN)), pr.min(l.pr_max * (1.0 - IN)))
}

/// The states this composition can be calculated at (D171): temperatures `t_min` to `t_max`, K, and pressures up to
/// `p_max`, Pa. An error when the composition itself is refused.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct Range {
    pub t_min: f64,
    pub t_max: f64,
    pub p_max: f64,
}

pub(crate) fn range(st: &PhaseState) -> Result<Range, TransportError> {
    let lib = members()?;
    let (comps, total) = present(st)?;
    let (tc, pc) = if comps.len() == 1 {
        (comps[0].0.fluid.tc, comps[0].0.fluid.pc)
    } else {
        let f = one_fluid(&lib, &comps, total)?;
        (f.tcm, f.pcm)
    };
    let l = limits(&lib, &comps, total)?;
    Ok(Range {
        t_min: l.tr_min * tc,
        t_max: TR_MAX * tc,
        p_max: l.pr_max * pc,
    })
}

#[cfg(test)]
mod tests;
