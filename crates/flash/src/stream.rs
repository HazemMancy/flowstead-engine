//! A flash result turned into stream properties (task M3-7; THERMO-DESIGN 4.1, 4.2; ARCHITECTURE 4.7).
//!
//! Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.
//!
//! Each phase of a [`PtFlash`] gets the full property set of the package ([`CubicPackage`]): its enthalpy basis,
//! liquid density method and volume shift. The flash's own numbers (phase fractions, compositions, the root of
//! each phase) are not recomputed, only evaluated. Overall properties follow THERMO-DESIGN 4.2 and the reporting
//! rules of 4.1 ([`fs_thermo::overall`]). Notes of the flash and of every phase are kept, each once.

use crate::{FlashError, PtFlash};
use fs_thermo::{CubicPackage, OverallProps, PhaseLabel, PhaseProps, overall};

/// One phase of a stream.
#[derive(Debug, Clone, PartialEq)]
pub struct StreamPhase {
    pub label: PhaseLabel,
    /// Phase fraction, mole basis (moles of the phase per mole of stream).
    pub fraction: f64,
    /// Phase fraction, mass basis.
    pub mass_fraction: f64,
    /// Phase fraction, actual-volume basis (with the reported molar volumes: the liquid density method applies).
    pub volume_fraction: f64,
    /// Mole fractions of the phase.
    pub x: Vec<f64>,
    pub props: PhaseProps,
}

/// Properties of a stream at the flash's T and P: its phases (vapour first, as the flash orders them) and the
/// overall values.
#[derive(Debug, Clone, PartialEq)]
pub struct StreamProps {
    pub t: f64,
    pub p: f64,
    pub phases: Vec<StreamPhase>,
    pub overall: OverallProps,
    pub notes: Vec<String>,
}

fn push_unique(notes: &mut Vec<String>, more: &[String]) {
    for n in more {
        if !notes.contains(n) {
            notes.push(n.clone());
        }
    }
}

/// Stream properties of a flash result. `r` must come from a flash with `pkg.eos` as the model (same component
/// order). A single phase is labelled by the package's own convention (rules 1 and 2 of THERMO-DESIGN 4.5); two
/// phases keep the labels the flash gave them (rule 3). Each phase is evaluated on the root the flash used.
pub fn stream_props(pkg: &CubicPackage, r: &PtFlash) -> Result<StreamProps, FlashError> {
    let n = pkg.set.len();
    if r.phases.is_empty() || r.phases.iter().any(|ph| ph.x.len() != n) {
        return Err(FlashError::InvalidInput {
            what: "flash result for this package (number of components)",
            value: n as f64,
        });
    }
    let (t, p) = (r.t, r.p);
    let mut props = Vec::with_capacity(r.phases.len());
    for ph in &r.phases {
        let pp = if r.phases.len() == 1 {
            pkg.phase_props(t, p, &ph.x, ph.eval.root)?
        } else {
            pkg.phase_props_as(t, p, &ph.x, ph.eval.root, ph.label)?
        };
        props.push(pp);
    }
    let pairs: Vec<(f64, &PhaseProps)> = r.phases.iter().map(|ph| ph.fraction).zip(props.iter()).collect();
    let ov = overall(&pairs)?;
    let mut notes = r.notes.clone();
    for pp in &props {
        push_unique(&mut notes, &pp.notes);
    }
    let phases = r
        .phases
        .iter()
        .zip(props)
        .map(|(ph, pp)| StreamPhase {
            label: if r.phases.len() == 1 { pp.label } else { ph.label },
            fraction: ph.fraction,
            mass_fraction: ph.fraction * pp.molar_mass / ov.molar_mass,
            volume_fraction: ph.fraction * pp.molar_volume / ov.molar_volume,
            x: ph.x.clone(),
            props: pp,
        })
        .collect();
    Ok(StreamProps {
        t,
        p,
        phases,
        overall: ov,
        notes,
    })
}
