//! Density of dense phases with pseudo-components (D164).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! A pseudo-component is defined by its own density (SG at 60 F, or the density at 15 C), so a phase made of
//! them must give it back. No constant here is fitted.
//!
//! - **Characteristic volume.** V* of each pseudo-component is solved so that COSTALD ([HT79] Eqs. 16-18 with the
//!   pressure effect of [T82] Eqs. 5-8) returns its density at its datum temperature and 1 atm.
//!   For a light cut it is the volume at its vapour pressure, and close to its critical temperature there is none (D173).
//! - **Critical constants.** Tc, Pc and omega for this method come from each pseudo-component's boiling point and SG
//!   (Kesler-Lee, with the Lee-Kesler omega), not from its equation of state: a characterisation set's omega can be a
//!   mere parameter (Pedersen's falls to 0 at C80 for PR), and the density then depends on no EOS.
//! - **Mixture.** The COSTALD mixing rules of a wide-boiling oil do not add its cuts' volumes (Hondo: 2.65 % at
//!   60 F). One factor on the V* of all pseudo-components of a phase makes them, by themselves at 60 F and 1 atm, have
//!   the sum of their own volumes, which is how an assay defines its bulk SG.
//! - **Pressure.** [T82], not the default Chueh-Prausnitz 1969 correction: that one carries the factor
//!   `1 - 0.89 sqrt(omega)`, negative above omega 1.26, where density would fall with pressure. Two measured bitumens
//!   confirm it (D164).
//! - **Range.** COSTALD up to `Tr_m` 0.90 (D9). Above it the EOS volume is stretched linearly along the isobar: its
//!   value at `Tr_m` 0.90 is mapped to COSTALD's there, and the EOS critical volume of the composition to itself. The
//!   result is continuous, rises with T wherever the EOS volume does, and is the EOS volume at the critical one.
//! - **By state, not label.** The method applies to a phase denser than that critical volume, whatever its label: a
//!   label that changes along a supercritical path then changes no density, and two phases that merge at a critical
//!   point have the same volume there.
//!
//! - **Components without COSTALD constants.** Hydrogen, helium, methanol and ethanol take theirs from [HT79] Table 6 (the
//!   first two with the temperature-dependent critical constants it used). Glycols, amines
//!   and R134a take a V* solved from one measured density (D169). Any other component without constants (a user's
//!   component without density data) adds `x_i` times its EOS partial molar volume in the phase to COSTALD of the rest:
//!   continuous as it goes to nothing, and without a constant. Above [`EOS_SHARE_MAX`] of such components the EOS volume
//!   stands.
//!
//! Sources [HT79], [T82]: see `density`.

use crate::ThermoError;
use crate::cubic::{CubicEos, RootChoice};
use crate::density::{
    COSTALD_BLEND_START, COSTALD_TR_MIN, CostaldConstants, VolumeShift, costald_constants, costald_mixture,
    costald_saturated, costald_volume, critical_volume_ratio, fallback_note, riedel_reduced_vp,
};
use fs_components::{Compound, Family, Origin};

/// The constants and mole fractions of a phase's present components.
type PhaseConstants = (Vec<CostaldConstants>, Vec<f64>);

/// 60 F, K, and 1 atm, Pa: the state the pseudo-components' volumes are added at.
const T_60F: f64 = (60.0 - 32.0) / 1.8 + 273.15;
const ATM: f64 = 101_325.0;
/// Acentric factor above which the pressure effect is known to be too weak (D164: 55 to 79 % of the measured one on
/// two bitumens, omega 1.11 to 1.38).
pub const OMEGA_WARNING: f64 = 1.0;
/// Fixed-point passes for V*: it enters the pressure term through Pc only, so each pass gains about four digits.
const PASSES: usize = 20;

/// Note of a phase whose density came from this method.
pub const NOTE_PSEUDO_COSTALD: &str = "phase density: COSTALD with each pseudo-component's characteristic volume from \
     its own density, pressure effect Thomson et al. 1982 (D164)";
/// Note above `Tr_m` 0.90.
pub const NOTE_PSEUDO_STRETCH: &str = "phase density: above Tr_m 0.90 the EOS volume, stretched to meet COSTALD at \
     Tr_m 0.90 and unchanged at the EOS critical volume (D164)";
/// Note when COSTALD's volume at `Tr_m` 0.90 is not below the EOS critical volume: the stretch would run backwards.
/// It takes a density at 60 F far too low for the critical constants given with it (test
/// `an_inconsistent_density_falls_back`); no cut of the characterisations reaches it.
pub const NOTE_PSEUDO_INCONSISTENT: &str = "phase density: from the equation of state above Tr_m 0.90: the \
     given density of the pseudo-components is too low for their critical temperature and pressure, so the two \
     volumes cannot be joined; check these inputs (D164)";
/// Mass share of the pseudo-components in a phase below which the choice of method, not the fluid, sets the density
/// (D164, [`NOTE_PSEUDO_MINOR`]). A reporting limit with no source: below a tenth, a component whose density differs
/// by 20 % from the rest moves the phase's by about 2 %, less than the two methods differ (up to 4.3 % PR, 3.9 % SRK since D167; 8.5 and 20 before).
pub const MINOR_SHARE: f64 = 0.10;
/// Note when the pseudo-components are a small part of the phase.
pub const NOTE_PSEUDO_MINOR: &str = "phase density: the pseudo-components are less than 10 % of this phase by mass. The same \
     phase without them is calculated by another method, and between the two the density can step by several percent \
     (calculated: up to 4 %): do not read a difference between such streams as an \
     effect of composition (D164, D167)";
/// Mole fraction of components without COSTALD constants above which a phase keeps the EOS volume. A choice without a
/// source: past one half they are the solvent, and COSTALD of the rest is no longer the volume of the phase.
pub const EOS_SHARE_MAX: f64 = 0.5;
/// Mole fraction of such components above which the reader is told that the limit is near (coordinator's ruling).
pub const EOS_SHARE_NOTICE: f64 = 0.25;
/// Note when some components enter by their EOS partial molar volume.
pub const NOTE_PSEUDO_PARTIAL: &str = "phase density: a component without a COSTALD characteristic volume adds its partial molar volume from the equation of state (D164)";
/// Note between [`EOS_SHARE_NOTICE`] and [`EOS_SHARE_MAX`].
pub const NOTE_PSEUDO_NEAR_EOS: &str = "phase density: components without a COSTALD characteristic volume make up more than a quarter of this phase. Above one half the density comes from the equation of \
     state and steps by up to 15 % (Peng-Robinson) or 22 % (SRK): do not read a difference across that limit as an \
     effect of composition (D164)";
/// Note when a pseudo-component's density constants are its EOS's.
pub const NOTE_PSEUDO_OWN: &str = "phase density: a pseudo-component without a usable boiling point and SG takes the critical \
     constants of its equation of state for the effect of temperature and pressure (D164)";
/// Note when most of the phase has no COSTALD constants.
pub const NOTE_PSEUDO_EOS: &str = "phase density: from the equation of state, because components without a COSTALD \
     characteristic volume make up more than half of the phase; the pseudo-components' own density is not reproduced \
     (D164)";

/// Critical constants and acentric factor for the density method only.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DensityConstants {
    /// K.
    pub tc: f64,
    /// Pa.
    pub pc: f64,
    pub omega: f64,
}

/// The density a pseudo-component is defined by: kg/m3 at `t` (K) and 1 atm.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DensityDatum {
    pub rho: f64,
    pub t: f64,
    /// Constants from the pseudo-component's boiling point and SG, so that its density depends on no equation of state or
    /// characterisation set (coordinator's ruling, D164). `None`: the compound's own, with [`NOTE_PSEUDO_OWN`].
    pub constants: Option<DensityConstants>,
}

/// COSTALD constants of a component set with pseudo-components.
#[derive(Debug, Clone, PartialEq)]
pub struct PseudoDensity {
    /// `None`: no COSTALD constants (hydrogen, helium, glycols, ...).
    consts: Vec<Option<CostaldConstants>>,
    pseudo: Vec<bool>,
    /// Pseudo-components whose density constants are the compound's own.
    own: Vec<bool>,
    water: Vec<bool>,
    /// Molar volume of each pseudo-component at 60 F and 1 atm, m3/mol (0 for the others).
    v60: Vec<f64>,
    /// kg/mol.
    molar_mass: Vec<f64>,
    /// Why a pseudo-component has no constants although its density should give them (D173).
    failure: Vec<Option<String>>,
}

/// V* of a pseudo-component, its volume at 60 F, and the note of a failure (D173). No constants and no failure: it is no
/// liquid at its datum.
#[derive(Default)]
struct Solved {
    k: Option<CostaldConstants>,
    v60: f64,
    failure: Option<String>,
}

/// Reduced temperature at the datum from which a pseudo-component has no liquid volume there (D173): COSTALD ends at its
/// critical temperature, and its volume rises without a measured density to hold on to. Such a component has no constants.
const DATUM_TR_MAX: f64 = 0.98;

/// COSTALD's volume at `t` and 1 atm, or at the vapour pressure where that is higher (D173): the density of a light cut is that of
/// its saturated liquid, and [T82]'s pressure term has no value far below the vapour pressure close to the critical
/// temperature. `None` from [`DATUM_TR_MAX`] on.
fn volume_at_datum(c: &[CostaldConstants], x: &[f64], t: f64) -> Result<Option<f64>, ThermoError> {
    let m = costald_mixture(c, x);
    let tr = t / m.tcm;
    if tr >= DATUM_TR_MAX {
        return Ok(None);
    }
    if m.pcm * riedel_reduced_vp(tr, m.omega_m) >= ATM {
        return Ok(Some(costald_saturated(tr, m.vstar_m, m.omega_m)));
    }
    costald_volume(t, ATM, c, x).map(|v| Some(v.v))
}

/// Whether a density note, of this module or of `density`, is a warning to the user, not information.
pub fn is_warning(note: &str) -> bool {
    crate::density::is_warning(note)
        || [
            NOTE_PSEUDO_INCONSISTENT,
            NOTE_PSEUDO_EOS,
            NOTE_PSEUDO_MINOR,
            NOTE_PSEUDO_NEAR_EOS,
        ]
        .contains(&note)
}

impl PseudoDensity {
    /// `data`: the density datum of each pseudo-component, `None` for database compounds.
    pub fn new<'a>(
        set: impl IntoIterator<Item = &'a Compound>,
        data: &[Option<DensityDatum>],
    ) -> Result<Self, ThermoError> {
        let mut out = Self {
            consts: Vec::new(),
            pseudo: Vec::new(),
            own: Vec::new(),
            water: Vec::new(),
            v60: Vec::new(),
            molar_mass: Vec::new(),
            failure: Vec::new(),
        };
        for (i, c) in set.into_iter().enumerate() {
            let datum = data.get(i).copied().flatten();
            let is_pseudo = c.origin == Origin::Hypothetical && datum.is_some();
            let Solved { k, v60, failure } = match datum {
                Some(d) if is_pseudo => solve_vstar(c, d)?,
                _ => Solved {
                    k: costald_constants(c),
                    ..Solved::default()
                },
            };
            out.failure.push(failure);
            out.consts.push(k);
            out.pseudo.push(is_pseudo);
            out.own.push(is_pseudo && datum.is_some_and(|d| d.constants.is_none()));
            out.water.push(c.family == Family::Water);
            out.v60.push(v60);
            out.molar_mass.push(c.molar_mass.value);
        }
        Ok(out)
    }

    /// The constants for the default COSTALD method: pseudo-components included, so that a phase without any of them,
    /// or an aqueous phase with traces, keeps the default method and not the EOS volume.
    pub fn constants(&self, set: &fs_components::ComponentSet) -> Vec<Option<CostaldConstants>> {
        set.iter()
            .zip(&self.consts)
            .zip(&self.pseudo)
            .map(|((c, k), pseudo)| if *pseudo { *k } else { costald_constants(c) })
            .collect()
    }

    /// Whether this method gives the density of a phase of composition `x`: it holds pseudo-components and is not
    /// aqueous (water at most 0.5, D91).
    pub fn applies(&self, x: &[f64]) -> bool {
        let water = x.iter().zip(&self.water).any(|(x, w)| *w && *x > 0.5);
        !water && x.iter().zip(&self.pseudo).any(|(x, p)| *p && *x > 0.0)
    }

    /// The failure notes of the components present.
    fn failures(&self, x: &[f64]) -> impl Iterator<Item = String> {
        x.iter()
            .zip(&self.failure)
            .filter(|(x, _)| **x > 0.0)
            .filter_map(|(_, f)| f.clone())
    }

    /// Constants at `t` of the present components that have them, the pseudo-components' V* multiplied by the phase's
    /// volume factor, with their mole fractions among themselves.
    fn phase_constants(&self, t: f64, x: &[f64]) -> Result<PhaseConstants, ThermoError> {
        let mut c = Vec::new();
        let mut z = Vec::new();
        let mut is = Vec::new();
        let (mut cp, mut zp, mut ideal) = (Vec::new(), Vec::new(), Vec::new());
        for (i, &xi) in x.iter().enumerate() {
            if !(xi > 0.0) {
                continue;
            }
            let Some(k) = self.consts[i].map(|k| k.at(t)) else {
                continue;
            };
            c.push(k);
            z.push(xi);
            is.push(self.pseudo[i]);
            if self.pseudo[i] {
                cp.push(k);
                zp.push(xi);
                ideal.push(xi * self.v60[i]);
            }
        }
        if cp.len() > 1 {
            let total = fs_numerics::sum(&zp);
            for q in &mut zp {
                *q /= total;
            }
            let want = fs_numerics::sum(&ideal) / total;
            let base: Vec<f64> = cp.iter().map(|k| k.vstar).collect();
            let mut f = 1.0;
            for _ in 0..PASSES {
                for (k, b) in cp.iter_mut().zip(&base) {
                    k.vstar = b * f;
                }
                // Pseudo-components of which most are no liquid at 60 F: their volumes are not added there.
                let Some(v) = volume_at_datum(&cp, &zp, T_60F)? else {
                    f = 1.0;
                    break;
                };
                let next = f * want / v;
                let done = (next - f).abs() <= 1e-15 * f;
                f = next;
                if done {
                    break;
                }
            }
            for (k, p) in c.iter_mut().zip(&is) {
                if *p {
                    k.vstar *= f;
                }
            }
        }
        let total = fs_numerics::sum(&z);
        for q in &mut z {
            *q /= total;
        }
        Ok((c, z))
    }

    /// COSTALD of the components with constants plus the EOS partial molar volumes of the others, m3/mol of phase.
    fn joined(
        &self,
        eos: &CubicEos,
        shift: &VolumeShift,
        (t, p): (f64, f64),
        x: &[f64],
        (c, z): (&[CostaldConstants], &[f64]),
    ) -> Result<f64, ThermoError> {
        let v = costald_volume(t, p, c, z)?.v;
        let others: Vec<usize> = (0..x.len())
            .filter(|&i| x[i] > 0.0 && self.consts[i].is_none())
            .collect();
        if others.is_empty() {
            return Ok(v);
        }
        let partial = eos.partial_molar_volumes(t, &eos.solve(t, p, x, RootChoice::Liquid)?);
        let share = fs_numerics::sum(&others.iter().map(|&i| x[i]).collect::<Vec<_>>());
        let own: Vec<f64> = others.iter().map(|&i| x[i] * (partial[i] - shift.c_i(t, i))).collect();
        Ok((1.0 - share) * v + fs_numerics::sum(&own))
    }

    /// The reported molar volume of a phase this method [applies](Self::applies) to, with notes; `None` when the phase
    /// is not denser than the EOS critical volume of its composition (the EOS volume then stands). `v` is the EOS
    /// volume of the phase, untranslated; `shift` the volume translation.
    pub fn volume(
        &self,
        eos: &CubicEos,
        shift: &VolumeShift,
        t: f64,
        p: f64,
        x: &[f64],
        (v, b): (f64, f64),
    ) -> Result<Option<(f64, Vec<String>)>, ThermoError> {
        let v_crit = b * critical_volume_ratio(eos.config().family);
        if !(v < v_crit) {
            return Ok(None);
        }
        let v_t = v - shift.c(t, x);
        let without = fs_numerics::sum(
            &(0..x.len())
                .filter(|&i| self.consts[i].is_none())
                .map(|i| x[i])
                .collect::<Vec<_>>(),
        );
        if without > EOS_SHARE_MAX {
            let mut notes = vec![NOTE_PSEUDO_EOS.to_string()];
            notes.extend(self.failures(x));
            return Ok(Some((v_t, notes)));
        }
        let (c, z) = self.phase_constants(t, x)?;
        let mut tcm = costald_mixture(&c, &z).tcm;
        let tr = t / tcm;
        let mut notes = vec![NOTE_PSEUDO_COSTALD.to_string()];
        notes.extend(self.failures(x));
        if without > 0.0 {
            notes.push(NOTE_PSEUDO_PARTIAL.into());
        }
        if without > EOS_SHARE_NOTICE {
            notes.push(NOTE_PSEUDO_NEAR_EOS.into());
        }
        if x.iter().zip(&self.own).any(|(x, o)| *o && *x > 0.0) {
            notes.push(NOTE_PSEUDO_OWN.into());
        }
        let mass = |only: bool| -> f64 {
            fs_numerics::sum(
                &(0..x.len())
                    .filter(|&i| !only || self.pseudo[i])
                    .map(|i| x[i] * self.molar_mass[i])
                    .collect::<Vec<_>>(),
            )
        };
        if mass(true) < MINOR_SHARE * mass(false) {
            notes.push(NOTE_PSEUDO_MINOR.into());
        }
        if tr <= COSTALD_BLEND_START {
            if tr < COSTALD_TR_MIN {
                notes.push(format!("COSTALD extrapolated below Tr_m {COSTALD_TR_MIN}"));
            }
            return Ok(Some((self.joined(eos, shift, (t, p), x, (&c, &z))?, notes)));
        }
        // Tcm depends on T through hydrogen and helium only.
        let (mut t9, mut c9) = (COSTALD_BLEND_START * tcm, (c, z));
        if (0..x.len()).any(|i| x[i] > 0.0 && self.consts[i].is_some_and(|k| k.quantum.is_some())) {
            for _ in 0..PASSES {
                c9 = self.phase_constants(t9, x)?;
                tcm = costald_mixture(&c9.0, &c9.1).tcm;
                let next = COSTALD_BLEND_START * tcm;
                let done = (next - t9).abs() <= 1e-14 * t9;
                t9 = next;
                if done {
                    break;
                }
            }
        }
        let e9 = eos.solve(t9, p, x, RootChoice::Liquid)?.v;
        if !(e9 < v_crit) {
            return Ok(None);
        }
        let v9 = self.joined(eos, shift, (t9, p), x, (&c9.0, &c9.1))?;
        let (end, e9) = (v_crit - shift.c(t, x), e9 - shift.c(t9, x));
        if !(v9 < end) {
            return Ok(Some((v_t, vec![NOTE_PSEUDO_INCONSISTENT.into()])));
        }
        notes.push(NOTE_PSEUDO_STRETCH.into());
        let slope = (end - v9) / (end - e9);
        Ok(Some((end - (end - v_t) * slope, notes)))
    }
}

/// V* of a pseudo-component from its datum, and its volume at 60 F and 1 atm. No constants (`None`) when the datum
/// is not below its critical temperature: it is then no liquid there.
fn solve_vstar(c: &Compound, d: DensityDatum) -> Result<Solved, ThermoError> {
    for (what, v) in [
        ("density of a pseudo-component", d.rho),
        ("temperature of its density", d.t),
    ] {
        if !(v.is_finite() && v > 0.0) {
            return Err(ThermoError::InvalidInput { what, value: v });
        }
    }
    let want = c.molar_mass.value / d.rho;
    let own = DensityConstants {
        tc: c.tc.value,
        pc: c.pc.value,
        omega: c.omega.value,
    };
    let q = d.constants.unwrap_or(own);
    let mut k = CostaldConstants {
        tc: q.tc,
        pc: q.pc,
        vstar: want,
        omega_srk: q.omega,
        omega_ps: q.omega,
        estimated: true,
        polar: false,
        quantum: None,
        in_water: crate::density::InWater::Other,
    };
    let failed = |why: String| {
        Ok(Solved {
            k: None,
            v60: 0.0,
            failure: Some(fallback_note(
                &c.name,
                &format!("no characteristic volume from its density, {why}"),
                "It enters by its partial molar volume from the equation of state",
            )),
        })
    };
    for _ in 0..PASSES {
        let v = match volume_at_datum(&[k], &[1.0], d.t) {
            Ok(Some(v)) => v,
            Ok(None) => return Ok(Solved::default()),
            Err(e) => return failed(e.to_string()),
        };
        let next = k.vstar * want / v;
        let done = (next - k.vstar).abs() <= 1e-15 * next;
        k.vstar = next;
        if done {
            break;
        }
    }
    if !(k.vstar.is_finite() && k.vstar > 0.0) {
        return failed(format!("V* {}", k.vstar));
    }
    match volume_at_datum(&[k], &[1.0], T_60F) {
        Ok(Some(v60)) => Ok(Solved {
            k: Some(k),
            v60,
            failure: None,
        }),
        Ok(None) => Ok(Solved::default()),
        Err(e) => failed(e.to_string()),
    }
}
