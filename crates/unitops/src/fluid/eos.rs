//! A fluid by an equation of state: today Peng-Robinson, PR78 and SRK (docs/M6-DESIGN.md 3.2). Per mole, on the package's own enthalpy basis.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The free-water choice, the liquid density, the volume shift and the transport methods are inside. Only this file and its two parts
//! (`eos_transport`, `saturation`) know that the package is a cubic; the later packages take its place here (docs/PACKAGES-DESIGN.md 2.3).

use super::{
    AmountBasis, Capabilities, Fluid, FluidError, FluidPhase, FluidState, Hint, Needed, PhaseData, StateSpec, chosen,
};
use crate::notice::{Notice, NoticeCode, Reason, ReasonCode};
use crate::stream::PhaseKey;
use fs_flash::{
    EnergyFlashOptions, FlashError, FlashOptions, PtFlash, SaturationOptions, SaturationResult, WaterContentResult,
    WaterDewResult, WaterHandling, flash_ph_water, flash_ps_water, flash_pt_water, incomplete_present, stream_props,
    stream_props_without_energy,
};
use fs_numerics::consts::R;
use fs_thermo::ideal::{self, T_REF};
use fs_thermo::{CubicPackage, EosFamily, PhaseLabel, PhaseProps, WaterAlpha, overall};

const PT: &str = "PT flash";
const PH: &str = "PH flash";
const PS: &str = "PS flash";
const P_VF: &str = "flash at pressure and vapour fraction";
const T_VF: &str = "flash at temperature and vapour fraction";
const PROPS: &str = "stream properties";

/// What an [`EosFluid`] is made of.
#[derive(Debug, Clone)]
pub struct EosParts {
    /// The property package as the user knows it.
    pub name: String,
    /// The compounds as the request spelled them.
    pub names: Vec<String>,
    pub pkg: CubicPackage,
    pub water: WaterHandling,
    pub content_basis: fs_flash::ContentBasis,
    pub transport: fs_transport::TransportConfig,
    /// In the order of `names`.
    pub transport_components: Vec<fs_transport::TransportComponent>,
}

#[derive(Debug, Clone)]
pub struct EosFluid {
    name: String,
    names: Vec<String>,
    pub(super) pkg: CubicPackage,
    pub(super) water: WaterHandling,
    content_basis: fs_flash::ContentBasis,
    pub(super) transport: fs_transport::TransportConfig,
    pub(super) transport_components: Vec<fs_transport::TransportComponent>,
}

/// The water dew point, the water dew pressure and the saturated water content of a stream (D113), each or its reason.
#[derive(Debug, Clone, PartialEq)]
pub struct StreamWaterDew {
    pub dew: Result<WaterDewResult, Reason>,
    pub dew_pressure: Result<WaterDewResult, Reason>,
    pub content: Result<WaterContentResult, Reason>,
}

/// Which liquid is which.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(super) struct Liquids {
    /// `liquid2`.
    second: Option<usize>,
    /// `liquid3`.
    third: Option<usize>,
    /// The aqueous one, if there is one: it takes the water methods of the transport properties (D141 Q5). A `liquid2` that is the
    /// denser of two hydrocarbon liquids (D91) is not aqueous (D145).
    pub(super) aqueous: Option<usize>,
}

impl EosFluid {
    pub fn new(p: EosParts) -> Self {
        Self {
            name: p.name,
            names: p.names,
            pkg: p.pkg,
            water: p.water,
            content_basis: p.content_basis,
            transport: p.transport,
            transport_components: p.transport_components,
        }
    }

    pub fn into_package(self) -> CubicPackage {
        self.pkg
    }

    /// The component of a name, as the request or the database spells it.
    pub fn index_of(&self, name: &str) -> Option<usize> {
        self.pkg.set.index_of(name)
    }

    pub fn water_handling(&self) -> WaterHandling {
        self.water
    }

    /// The indices of water.
    pub fn water_components(&self) -> impl Iterator<Item = usize> + '_ {
        (0..self.names.len()).filter(|&i| self.pkg.eos.constants(i).water)
    }

    pub(super) fn water_fraction(&self, x: &[f64]) -> f64 {
        self.water_components().map(|i| x[i]).sum::<f64>()
    }

    /// D91 as amended by D106 (owner's ruling): an aqueous phase is always liquid2, in both modes: the free-water phase always;
    /// otherwise the liquid of most water when its water mole fraction is above 0.5. With two liquids and neither above 0.5, liquid2 is
    /// the denser (D91). liquid1 is the hydrocarbon-rich liquid, absent when there is none; with three liquids, liquid1 and liquid3 are
    /// the other two by density, the lighter liquid1 (D101). `phases`: whether it is a vapour, its composition and its density.
    pub(super) fn liquids(&self, phases: &[(bool, &[f64], f64)], free_water: Option<usize>) -> Liquids {
        let liquids: Vec<usize> = (0..phases.len()).filter(|&k| !phases[k].0).collect();
        let water = |k: usize| self.water_fraction(phases[k].1);
        let by_density = |&p: &usize, &q: &usize| phases[p].2.total_cmp(&phases[q].2);
        let wettest = liquids
            .iter()
            .copied()
            .max_by(|&p, &q| water(p).total_cmp(&water(q)))
            .filter(|&k| water(k) > 0.5);
        let aqueous = free_water.filter(|k| liquids.contains(k)).or(wettest);
        let second = aqueous.or_else(|| {
            if liquids.len() >= 2 {
                liquids.iter().copied().max_by(by_density)
            } else {
                None
            }
        });
        let third = (liquids.len() == 3)
            .then(|| {
                liquids
                    .iter()
                    .copied()
                    .filter(|&k| Some(k) != second)
                    .max_by(by_density)
            })
            .flatten();
        Liquids { second, third, aqueous }
    }

    /// [`Self::liquids`] of a finished state.
    pub(super) fn liquids_of(&self, s: &FluidState) -> Liquids {
        let phases: Vec<_> = s
            .phases
            .iter()
            .map(|p| (p.key == PhaseKey::Vapour, &p.x[..], p.data.density()))
            .collect();
        self.liquids(&phases, s.free_water)
    }

    /// Which component sets the limit of [`fs_flash::alpha_limit`], and where (D160).
    fn alpha_text(&self, l: fs_flash::AlphaLimit) -> String {
        format!(
            "the alpha function of {} (critical temperature {:.1} K) reaches zero at {:.1} K, and the attraction it gives \
             above that is not physical",
            self.pkg.set.requested_name(l.component).unwrap_or("a component"),
            self.pkg.eos.constants(l.component).tc,
            l.t
        )
    }

    /// The error of a failed flash at a vapour fraction. For a solution past the alpha function's zero (D160) the temperature found and
    /// the component go to an info message, so that they do not read as a result.
    fn saturation_error(&self, what: &'static str, error: FlashError) -> FluidError {
        let mut notices = Vec::new();
        if let FlashError::NoPhysicalSaturation { t, limit, .. } = &error {
            notices.push(Notice::info(
                NoticeCode::AlphaLimit,
                format!(
                    "{what}: the equations have a solution only at {t:.1} K, which is not reported: {}",
                    self.alpha_text(*limit)
                ),
            ));
        }
        FluidError::Flash { what, error, notices }
    }

    fn saturated(
        &self,
        what: &'static str,
        r: Result<SaturationResult, FlashError>,
        notices: &mut Vec<Notice>,
    ) -> Result<PtFlash, FluidError> {
        let r = r.map_err(|e| self.saturation_error(what, e))?;
        for other in &r.others {
            notices.push(Notice::info(
                NoticeCode::OtherState,
                format!(
                    "{what}: another state has this vapour fraction, at {:.6} K and {:.3} Pa (the primary follows D11)",
                    other.t, other.p
                ),
            ));
        }
        fs_flash::saturation_state(&self.pkg.eos, &r.primary).map_err(|error| FluidError::Flash {
            what,
            error,
            notices: std::mem::take(notices),
        })
    }

    /// The flash result with its properties, keys and notes.
    fn state(&self, r: &PtFlash, z: &[f64], mut notices: Vec<Notice>) -> Result<FluidState, FluidError> {
        // A stream fixed by T and P or by a vapour fraction may hold an incomplete compound (D81 ruling B): its volumetric properties are
        // there and every energy value is a reason. One fixed by H or S was already refused by its PH or PS flash.
        let missing = incomplete_present(&self.pkg, r).map(|e| e.to_string());
        let props = match &missing {
            None => stream_props(&self.pkg, r),
            Some(_) => stream_props_without_energy(&self.pkg, r),
        };
        let sp = match props {
            Ok(s) => s,
            Err(error) => {
                return Err(FluidError::Flash {
                    what: PROPS,
                    error,
                    notices,
                });
            }
        };
        if let Some(why) = &missing {
            notices.push(Notice::warning(
                NoticeCode::MissingData,
                format!("enthalpy, entropy and heat capacity not calculated: {why}"),
            ));
        }
        notices.extend(sp.notes.into_iter().map(note));
        let vapour_fraction: f64 = sp
            .phases
            .iter()
            .filter(|p| p.label == PhaseLabel::Vapour)
            .map(|p| p.fraction)
            // fold from +0.0: an empty f64 sum is -0.0, which would serialise as "-0.0"
            .fold(0.0, |a, b| a + b);
        let rows: Vec<_> = sp
            .phases
            .iter()
            .map(|p| (p.label == PhaseLabel::Vapour, &p.x[..], p.props.density))
            .collect();
        let keys = keys(&rows, self.liquids(&rows, r.free_water));
        let energy = |v: f64| match &missing {
            None => Ok(v),
            Some(why) => Err(Reason::new(ReasonCode::MissingData, why.clone())),
        };
        let o = &sp.overall;
        Ok(FluidState {
            t: sp.t,
            p: sp.p,
            z: z.to_vec(),
            vapour_fraction,
            h: energy(o.h),
            s: energy(o.s),
            cp: energy(o.cp_mole_weighted),
            v: o.molar_volume,
            density: o.density,
            molar_mass: o.molar_mass,
            compressibility: o.z.clone(),
            phases: sp
                .phases
                .into_iter()
                .zip(keys)
                .map(|(p, key)| FluidPhase {
                    key,
                    fraction: p.fraction,
                    x: p.x,
                    data: PhaseData::Eos(Box::new(p.props)),
                })
                .collect(),
            free_water: r.free_water,
            notices,
        })
    }

    /// The water dew point at the stream's P, the dew pressure at its T, and the saturated content of its dry gas at its T and P (D113),
    /// with the flowsheet's water handling (free-water mode inherits its refusals and warnings).
    pub fn water_dew(&self, s: &FluidState) -> StreamWaterDew {
        let no_water = |text: &str| Reason::new(ReasonCode::NoWater, text);
        let failed = |e: FlashError| Reason::new(ReasonCode::WaterDewFailed, e.to_string());
        let Some(w) = self.water_components().next() else {
            let r = no_water("water is not a compound of this flowsheet");
            return StreamWaterDew {
                dew: Err(r.clone()),
                dew_pressure: Err(r.clone()),
                content: Err(r),
            };
        };
        let o = fs_flash::WaterDewOptions {
            content_basis: self.content_basis,
            ..fs_flash::WaterDewOptions::default()
        };
        let (dew, dew_pressure) = if s.z[w] > 0.0 {
            (
                fs_flash::water_dew_t(&self.pkg, s.p, &s.z, self.water, &o).map_err(failed),
                fs_flash::water_dew_p(&self.pkg, s.t, &s.z, self.water, &o).map_err(failed),
            )
        } else {
            let r = no_water("the stream has no water");
            (Err(r.clone()), Err(r))
        };
        StreamWaterDew {
            dew,
            dew_pressure,
            content: fs_flash::water_content(&self.pkg, s.t, s.p, &s.z, self.water, &o).map_err(failed),
        }
    }
}

/// A note of a flash: those of the density (D164, D167, D173), of the glycols (D180) and of a phase that could not be told a gas or
/// a liquid (D231) are warnings.
fn note(text: String) -> Notice {
    if fs_thermo::pseudo_density::is_warning(&text) {
        Notice::warning(NoticeCode::Density, text)
    } else if fs_flash::is_glycol_warning(&text) {
        Notice::warning(NoticeCode::Glycol, text)
    } else if fs_flash::is_undecided_warning(&text) {
        Notice::warning(NoticeCode::Flash, text)
    } else {
        Notice::info(NoticeCode::Flash, text)
    }
}

fn keys(phases: &[(bool, &[f64], f64)], l: Liquids) -> Vec<PhaseKey> {
    phases
        .iter()
        .enumerate()
        .map(|(k, p)| match p.0 {
            true => PhaseKey::Vapour,
            false if l.second == Some(k) => PhaseKey::Liquid2,
            false if l.third == Some(k) => PhaseKey::Liquid3,
            false => PhaseKey::Liquid1,
        })
        .collect()
}

fn eos_props(p: &FluidPhase) -> Result<&PhaseProps, FluidError> {
    match &p.data {
        PhaseData::Eos(q) => Ok(q),
        PhaseData::Steam(_) => Err(FluidError::Input("a steam state given to an equation of state".into())),
    }
}

fn flash_error(what: &'static str) -> impl Fn(FlashError) -> FluidError {
    move |error| FluidError::Flash {
        what,
        error,
        notices: Vec::new(),
    }
}

impl Fluid for EosFluid {
    fn name(&self) -> &str {
        &self.name
    }

    fn basis(&self) -> AmountBasis {
        AmountBasis::Mole
    }

    fn n_components(&self) -> usize {
        self.names.len()
    }

    fn component(&self, i: usize) -> &str {
        &self.names[i]
    }

    fn molar_mass(&self, i: usize) -> f64 {
        self.pkg.set.iter().nth(i).map_or(f64::NAN, |c| c.molar_mass.value)
    }

    fn capabilities(&self) -> Capabilities {
        Capabilities {
            energy: true,
            entropy: true,
            composition: true,
            bubble_point: true,
        }
    }

    fn flash(&self, spec: StateSpec, z: &[f64], hint: Option<&Hint>) -> Result<FluidState, FluidError> {
        let (pkg, eos) = (&self.pkg, &self.pkg.eos);
        let fw = self.water == WaterHandling::FreeWater;
        let fo = FlashOptions {
            k_start: hint.and_then(|h| h.k.clone()),
            ..FlashOptions::default()
        };
        let eo = EnergyFlashOptions {
            t_guess: hint.and_then(|h| h.t),
            ..EnergyFlashOptions::default()
        };
        let so = SaturationOptions::default();
        let mut notices = Vec::new();
        let r = match spec {
            StateSpec::Pt { p, t } => {
                if let Some(l) = fs_flash::alpha_limit(eos, z)
                    && t > l.t
                {
                    notices.push(Notice::info(
                        NoticeCode::AlphaLimit,
                        format!(
                            "{t} K is beyond the range where the equation of state is meaningful: {}",
                            self.alpha_text(l)
                        ),
                    ));
                }
                match flash_pt_water(pkg, t, p, z, &fo, self.water) {
                    Ok(r) => r,
                    Err(error) => {
                        return Err(FluidError::Flash {
                            what: PT,
                            error,
                            notices,
                        });
                    }
                }
            }
            // Free-water mode (D114): the vapour fraction of the whole stream, free water included.
            StateSpec::PVf { p, vf } if fw => {
                fs_flash::flash_p_vf_free_water(pkg, p, vf, z, &fo).map_err(|e| self.saturation_error(P_VF, e))?
            }
            StateSpec::TVf { t, vf } if fw => {
                fs_flash::flash_t_vf_free_water(pkg, t, vf, z, &fo).map_err(|e| self.saturation_error(T_VF, e))?
            }
            StateSpec::PVf { p, vf } => self.saturated(P_VF, fs_flash::flash_p_vf(eos, p, vf, z, &so), &mut notices)?,
            StateSpec::TVf { t, vf } => self.saturated(T_VF, fs_flash::flash_t_vf(eos, t, vf, z, &so), &mut notices)?,
            StateSpec::Ph { p, h } => {
                flash_ph_water(pkg, p, h, z, &eo, self.water)
                    .map_err(flash_error(PH))?
                    .flash
            }
            StateSpec::Ps { p, s } => {
                flash_ps_water(pkg, p, s, z, &eo, self.water)
                    .map_err(flash_error(PS))?
                    .flash
            }
        };
        self.state(&r, z, notices)
    }

    fn phase_as_state(&self, s: &FluidState, phases: &[usize]) -> Result<FluidState, FluidError> {
        let sum = chosen(s, phases)?;
        let picked: Vec<&FluidPhase> = phases.iter().map(|&k| &s.phases[k]).collect();
        let fractions: Vec<f64> = picked.iter().map(|p| p.fraction / sum).collect();
        let props = picked.iter().map(|p| eos_props(p)).collect::<Result<Vec<_>, _>>()?;
        let pairs: Vec<(f64, &PhaseProps)> = fractions.iter().copied().zip(props).collect();
        let o = overall(&pairs).map_err(|e| flash_error(PROPS)(e.into()))?;
        let z = match &picked[..] {
            [one] => one.x.clone(),
            _ => (0..s.z.len())
                .map(|i| picked.iter().zip(&fractions).map(|(p, f)| f * p.x[i]).sum())
                .collect(),
        };
        let free_water = s.free_water.and_then(|w| phases.iter().position(|&k| k == w));
        let rows: Vec<_> = picked
            .iter()
            .map(|p| (p.key == PhaseKey::Vapour, &p.x[..], p.data.density()))
            .collect();
        let keys = keys(&rows, self.liquids(&rows, free_water));
        let energy = |of: &Result<f64, Reason>, v: f64| of.as_ref().map(|_| v).map_err(Clone::clone);
        Ok(FluidState {
            t: s.t,
            p: s.p,
            z,
            vapour_fraction: picked
                .iter()
                .zip(&fractions)
                .filter(|(p, _)| p.key == PhaseKey::Vapour)
                .fold(0.0, |a, (_, f)| a + f),
            h: energy(&s.h, o.h),
            s: energy(&s.s, o.s),
            cp: energy(&s.cp, o.cp_mole_weighted),
            v: o.molar_volume,
            density: o.density,
            molar_mass: o.molar_mass,
            compressibility: o.z,
            phases: picked
                .iter()
                .zip(&fractions)
                .zip(keys)
                .map(|((p, &fraction), key)| FluidPhase {
                    key,
                    fraction,
                    ..(*p).clone()
                })
                .collect(),
            free_water,
            notices: s.notices.clone(),
        })
    }

    fn bubble_pressure(&self, t: f64, z: &[f64]) -> Result<f64, FluidError> {
        match self.water {
            WaterHandling::Rigorous => {
                fs_flash::flash_t_vf(&self.pkg.eos, t, 0.0, z, &SaturationOptions::default()).map(|r| r.primary.p)
            }
            WaterHandling::FreeWater => {
                fs_flash::flash_t_vf_free_water(&self.pkg, t, 0.0, z, &FlashOptions::default()).map(|r| r.p)
            }
        }
        .map_err(|e| self.saturation_error("bubble point", e))
    }

    fn reference_enthalpy(&self, z: &[f64]) -> Result<f64, FluidError> {
        ideal::h(&self.pkg.set, T_REF, z, self.pkg.basis)
            .map(|v| v.value)
            .map_err(|e| flash_error("ideal-gas enthalpy")(e.into()))
    }

    fn critical_pressure(&self, i: usize) -> Option<f64> {
        (i < self.names.len()).then(|| self.pkg.eos.constants(i).pc)
    }

    fn ideal_gas_gamma(&self, t: f64, z: &[f64]) -> Result<f64, FluidError> {
        let cp = ideal::cp(&self.pkg.set, t, z)
            .map_err(|e| flash_error("ideal-gas heat capacity")(e.into()))?
            .value;
        Ok(cp / (cp - R))
    }

    /// The switch of water's alpha function in Peng-Robinson (THERMO-DESIGN 1.2; 0.85 Tc by default, about 550 K).
    fn enthalpy_switches(&self, z: &[f64]) -> Vec<f64> {
        let config = self.pkg.eos.config();
        let WaterAlpha::PengRobinson1980 { tr_switch, .. } = config.water_alpha else {
            return Vec::new();
        };
        if !matches!(config.family, EosFamily::PengRobinson | EosFamily::PengRobinson78) {
            return Vec::new();
        }
        self.water_components()
            .filter(|&i| z.get(i).is_some_and(|x| *x > 0.0))
            .map(|i| tr_switch * self.pkg.eos.constants(i).tc)
            .collect()
    }

    fn viscosity(&self, s: &FluidState, phase: usize) -> Needed {
        self.phase_viscosity(s, phase)
    }

    fn conductivity(&self, s: &FluidState, phase: usize) -> Needed {
        self.phase_conductivity(s, phase)
    }

    fn surface_tension(&self, s: &FluidState, phase: usize) -> Needed {
        self.phase_tension(s, phase)
    }
}

#[cfg(test)]
mod tests;
