//! Phase equilibrium.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md section 4.5, docs/THERMO-DESIGN.md sections 7 to 10. Built so far: stream properties of a
//! flash result ([`stream`], task M3-7); the PT flash ([`pt`], M3-3) and its free-water mode ([`free_water`], M4-2); phase
//! stability analysis ([`stability`], task M3-2); the Rachford-Rice equation ([`rachford_rice`], task M3-1); the water
//! dew point, frost point and water content ([`water_dew`], M4-3).

pub mod envelope;
pub mod free_water;
pub mod free_water_flash;
pub mod gas_or_liquid;
mod glycol_warnings;
pub mod hydrate;
mod multiphase;
pub mod ph;
pub mod pt;
pub mod rachford_rice;
pub mod saturation;
pub mod stability;
pub mod stream;
pub mod tv;
pub mod water_dew;

pub use envelope::{
    BOUNDARY_TM, CriticalOrigin, CriticalPoint, Envelope, EnvelopeOptions, EnvelopePoint, LimitPoint, MetastableRoot,
    ThreePhaseFlag, TpPoint, critical_point_near, critical_points, criticality, phase_envelope, stability_limit,
    three_phase_check,
};
pub use free_water::{FREE_WATER_NOTE, NO_WATER_NOTE, SOUR_WARNING, WaterHandling, flash_pt_water};
pub use free_water_flash::{
    DENSE_GAS_NOTE, FREE_WATER_VF_NOTE, FREE_WATER_VF_OTHERS_NOTE, flash_p_vf_free_water, flash_t_vf_free_water,
};
pub use gas_or_liquid::{
    DenseFluid, Expansion, critical_temperature_below, dense_fluid, dense_fluid_at_pressure, expansion,
    expansion_at_pressure, is_undecided_warning, name_phase,
};
pub use glycol_warnings::{DEG_WATER_WARNING, TEG_CP_WARNING, TEG_WATER_WARNING, is_glycol_warning};
pub use hydrate::{
    FREE_WATER_PRESENT_NOTE, HydrateOptions, HydrateResult, METHANOL_HC_KIJ_WARNING, METHANOL_ICE_NOTE,
    METHANOL_REFUSAL, MSR88_RANGE_NOTE, MSR88_SI, MSR88_SII, MethanolSplit, Occupancy, QUADRUPLE_NOTE, SH_WARNING,
    Structure, StructureProps, WaterReference, hydrate_p, hydrate_p_report_only, hydrate_t, hydrate_t_report_only,
    inhibitor_refusal,
};
pub use ph::{
    AlternativeState, EnergyFlash, EnergyFlashOptions, EnergyRoute, EnergySpec, flash_energy_of, flash_ph,
    flash_ph_water, flash_ps, flash_ps_water,
};
pub use pt::{FlashDiagnostics, FlashOptions, FlashPhase, PtFlash, PureSaturation, Route, flash_pt, pure_saturation};
pub use rachford_rice::{
    Formulation, RachfordRice, RachfordRiceOptions, RachfordRiceSolution, rachford_rice, rachford_rice_f,
};
pub use saturation::{
    AlphaLimit, Fixed, SatRoute, SaturationOptions, SaturationPoint, SaturationPoints, SaturationResult, alpha_limit,
    flash_p_vf, flash_t_vf, saturation_points, saturation_state, scan_range,
};
pub use stability::{
    StabilityAnalysis, StabilityOptions, StabilityVerdict, TrialOutcome, TrialReport, TrialStart, UnstableTrial,
    stability, tm, wilson_ln_k,
};
pub use stream::{SOLID_CO2, StreamPhase, StreamProps, incomplete_present, stream_props, stream_props_without_energy};
pub use tv::{
    VolumeFlash, VolumeFlashOptions, VolumeRoute, flash_internal_energy_of, flash_tv, flash_uv, flash_volume_of,
};
pub use water_dew::{
    ContentBasis, DewBasis, EOS_BASIS_NOTE, FROST_NOTE, HC_LIQUID_NOTE, ISO_13443, NORMAL_DIN_1343, STD_60F,
    SUBCOOLED_NOTE, StandardReference, WaterContent, WaterContentResult, WaterDew, WaterDewOptions, WaterDewResult,
    ice_specific_volume, lb_per_mmscf, mg_per_nm3, mg_per_sm3, sublimation_pressure, water_content, water_dew_p,
    water_dew_t,
};

use core::fmt;
use fs_numerics::NumericsError;
use fs_thermo::ThermoError;

/// Why a phase-equilibrium calculation was refused or failed.
#[derive(Debug, Clone, PartialEq)]
pub enum FlashError {
    /// An input outside its domain (composition of the wrong length, negative or not finite, all zero, ...).
    InvalidInput { what: &'static str, value: f64 },
    /// The thermodynamic model refused a state.
    Thermo(ThermoError),
    /// A linear-algebra step failed (not expected: reported, never hidden).
    Numerics(NumericsError),
    /// An iteration reached its limit (THERMO-DESIGN section 11, "On limit: error").
    NotConverged { what: &'static str, iterations: u32 },
    /// The specification has no solution for this fluid (THERMO-DESIGN 8.4), with the reason.
    SpecNotReachable {
        spec: &'static str,
        value: f64,
        reason: String,
    },
    /// The only solutions with the specified vapour fraction lie past the temperature where the model's alpha
    /// function reaches zero ([`AlphaLimit`]), so there is no physical one (D160). `t`: the lowest of them, K.
    NoPhysicalSaturation {
        spec: &'static str,
        value: f64,
        vf: f64,
        t: f64,
        limit: AlphaLimit,
    },
    /// The specified state is so close to the mixture's critical point (`t` K, `p` Pa) that its two phases cannot be told
    /// apart at the precision of the solver: whether it exists is not known (D168).
    NearCritical {
        spec: &'static str,
        value: f64,
        vf: f64,
        t: f64,
        p: f64,
    },
    /// A compound of the feed is in the incomplete tier (D81): energy calculations are refused for it.
    IncompleteCompound { compound: String, property: &'static str },
    /// The calculation was refused for this feed or state, with the reason (free-water mode, D93).
    Refused { reason: String },
}

impl fmt::Display for FlashError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::InvalidInput { what, value } => write!(f, "invalid {what}: {value}"),
            Self::Thermo(e) => write!(f, "{e}"),
            Self::Numerics(e) => write!(f, "{e}"),
            Self::NotConverged { what, iterations } => {
                write!(f, "{what} did not converge in {iterations} iterations")
            }
            Self::SpecNotReachable { spec, value, reason } => write!(f, "{spec} {value}: {reason}"),
            Self::NoPhysicalSaturation { spec, value, vf, .. } => write!(
                f,
                "a state with vapour fraction {vf} was asked for at {spec} {value} {}. No physical saturation state was \
                 found there",
                if *spec == "pressure" { "Pa" } else { "K" }
            ),
            Self::NearCritical { spec, value, vf, t, p } => write!(
                f,
                "a state with vapour fraction {vf} was asked for at {spec} {value} {}. That is too close to the critical \
                 point of this fluid ({t:.4} K, {p:.6e} Pa) to resolve: the two phases cannot be told apart, so \
                 whether the state exists is not known",
                if *spec == "pressure" { "Pa" } else { "K" }
            ),
            Self::Refused { reason } => write!(f, "{reason}"),
            Self::IncompleteCompound { compound, property } => write!(
                f,
                "{compound} has no {property} in the database (incomplete compound, D81): enthalpy, entropy, PH, \
                 PS and energy balances are refused; TP flashes and VLE are available"
            ),
        }
    }
}

impl std::error::Error for FlashError {}

impl From<ThermoError> for FlashError {
    fn from(e: ThermoError) -> Self {
        Self::Thermo(e)
    }
}

impl From<NumericsError> for FlashError {
    fn from(e: NumericsError) -> Self {
        Self::Numerics(e)
    }
}
