//! The example fluid of docs/M6-DESIGN.md section 14, for the tests of every unit: Peng-Robinson 1976, all k_ij 0, a constant ideal-gas
//! heat capacity, h = s = 0 for the ideal gas of each component at 298.15 K and 101325 Pa.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::fluid::eos::{EosFluid, EosParts};
use crate::fluid::{Fluid, StateSpec};
use crate::stream::{FlowSpec, StreamState};
use fs_components::{ComponentSet, CpIdealGas, Database, Origin};
use fs_flash::{ContentBasis, WaterHandling};
use fs_thermo::ideal::{Basis, EnthalpyBasis};
use fs_thermo::{CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, LiquidDensityMethod};

/// Tc, K; Pc, Pa; omega; M, kg/mol; cp0, J/(mol K): C1, C2, C3, n-C4.
const CONSTANTS: [(&str, f64, f64, f64, f64, f64); 4] = [
    ("Methane", 190.564, 4_599_200.0, 0.01142, 0.016_042_8, 36.0),
    ("Ethane", 305.322, 4_872_200.0, 0.0995, 0.030_069, 53.0),
    ("Propane", 369.89, 4_251_200.0, 0.1521, 0.044_095_6, 74.0),
    ("N-butane", 425.125, 3_796_000.0, 0.201, 0.058_122_2, 99.0),
];

pub(crate) fn fluid() -> EosFluid {
    let mut set = ComponentSet::new_empty();
    let mut constants = Vec::new();
    for (name, tc, pc, omega, m, cp) in CONSTANTS {
        let mut c = Database::builtin().find(name).unwrap().clone();
        c.name = format!("{name} (example)").into();
        c.origin = Origin::Hypothetical;
        c.tc.value = tc;
        c.pc.value = pc;
        c.omega.value = omega;
        c.molar_mass.value = m;
        c.cp_ig.as_mut().unwrap().value = CpIdealGas::Polynomial {
            a: [cp / fs_numerics::consts::R, 0.0, 0.0, 0.0, 0.0],
            t_min: 1.0,
            t_max: 5000.0,
        };
        set.push_hypothetical(c).unwrap();
        constants.push(CubicConstants {
            tc,
            pc,
            omega,
            water: false,
        });
    }
    let eos = CubicEos::new(constants, EosConfig::new(EosFamily::PengRobinson, 4)).unwrap();
    let basis = Basis {
        enthalpy: EnthalpyBasis::IdealGas298,
        ..Basis::default()
    };
    let transport_components = set
        .iter()
        .map(fs_transport::TransportComponent::from_compound)
        .collect();
    let mut pkg = CubicPackage::new(set, eos, basis);
    pkg.liquid_density = LiquidDensityMethod::Eos;
    EosFluid::new(EosParts {
        name: "example".into(),
        names: ["C1", "C2", "C3", "C4"].map(String::from).to_vec(),
        pkg,
        water: WaterHandling::Rigorous,
        content_basis: ContentBasis::WetGas,
        transport: Default::default(),
        transport_components,
    })
}

/// A stream of `n` mol/s at K and Pa.
pub(crate) fn stream(f: &dyn Fluid, n: f64, z: &[f64], t: f64, p: f64) -> StreamState {
    let state = f.flash(StateSpec::Pt { p, t }, z, None).unwrap();
    StreamState::new(Some(FlowSpec::Molar(n).flow(state.molar_mass, f.basis())), state)
}
