//! The cubic package of a characterised reservoir fluid (task M5A-3, D152; D69 items 3 and 4 wired): the
//! equation of state the Pedersen properties belong to, the engine's k_ij, and optionally the Pedersen C7+ volume
//! shift ([PCS24] Eq. 5.6, or Eq. 5.9 temperature-dependent) for the pseudo-components with Eq. 4.46 / 4.49 for the
//! defined compounds.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::density::VolumeShift;
use crate::ideal::Basis;
use crate::kij::{HydrocarbonKij, database_kij};
use crate::phase::CubicPackage;
use crate::{CubicEos, EosFamily, ThermoError};
use fs_components::PedersenSet;
use fs_components::fluid::CharacterisedFluid;

/// Volume shift of a characterised fluid.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum C7PlusShift {
    /// No shift (the engine default, D8).
    #[default]
    None,
    /// [PCS24] Eq. 5.6 (constant) for the pseudo-components, Eq. 4.46 / 4.49 for the others.
    Constant,
    /// [PCS24] Eq. 5.9 (linear in T, c1 from Eq. 5.7 at 353.15 K) for the pseudo-components.
    TemperatureDependent,
}

/// The EOS family a characterised fluid belongs to: SRK for the SRK set; PR76 for the PR set, or PR78 once its
/// acentric factors are back-solved (`CharacterisedFluid::for_pr78`, D152 Q-B10).
pub fn family_of(fluid: &CharacterisedFluid) -> EosFamily {
    match (fluid.eos, fluid.pr78) {
        (PedersenSet::Srk, _) => EosFamily::Srk,
        (PedersenSet::PengRobinson, false) => EosFamily::PengRobinson,
        (PedersenSet::PengRobinson, true) => EosFamily::PengRobinson78,
    }
}

/// The package of a characterised fluid.
pub fn characterised_package(
    fluid: &CharacterisedFluid,
    family: EosFamily,
    shift: C7PlusShift,
    hc: HydrocarbonKij,
    basis: Basis,
) -> Result<CubicPackage, ThermoError> {
    if family != family_of(fluid) {
        return Err(ThermoError::InvalidInput {
            what: "equation of state: the fluid was characterised for another family (the SRK set with SRK, the PR \
                   set with PR76, the PR set back-solved by for_pr78 with PR78)",
            value: 0.0,
        });
    }
    let base = CubicEos::from_set(&fluid.set, family)?;
    let mut config = base.config().clone();
    config.kij = database_kij(&fluid.set, hc)?.matrix;
    let consts = fluid
        .set
        .iter()
        .map(|c| crate::CubicConstants {
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
            water: c.family == fs_components::Family::Water,
        })
        .collect();
    let eos = CubicEos::new(consts, config)?;
    let mut pkg = CubicPackage::new(fluid.set.clone(), eos, basis);
    if shift != C7PlusShift::None {
        let consts: Vec<(f64, f64, f64)> = fluid
            .set
            .iter()
            .map(|c| (c.tc.value, c.pc.value, c.omega.value))
            .collect();
        let mw: Vec<f64> = fluid.set.iter().map(|c| c.molar_mass.value).collect();
        let rho: Vec<Option<f64>> = (0..fluid.set.len())
            .map(|i| {
                i.checked_sub(fluid.n_defined)
                    .and_then(|k| fluid.pseudos.get(k))
                    .map(|p| p.rho15)
            })
            .collect();
        pkg.volume_shift = VolumeShift::pedersen_c7plus(
            &pkg.eos,
            family != EosFamily::Srk,
            &consts,
            &mw,
            &rho,
            shift == C7PlusShift::TemperatureDependent,
        )?;
    }
    Ok(pkg)
}
