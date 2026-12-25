//! A flash result turned into stream properties (task M3-7; THERMO-DESIGN 4.1, 4.2; ARCHITECTURE 4.7).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Each phase of a [`PtFlash`] gets the full property set of the package ([`CubicPackage`]): its enthalpy basis,
//! liquid density method and volume shift. The flash's own numbers (phase fractions, compositions, the root of
//! each phase) are not recomputed, only evaluated. Overall properties follow THERMO-DESIGN 4.2 and the reporting
//! rules of 4.1 ([`fs_thermo::overall`]). Notes of the flash and of every phase are kept, each once.

use crate::{FlashError, PtFlash};
use fs_thermo::{CubicPackage, LabelConvention, OverallProps, PhaseLabel, PhaseProps, overall};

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
    props_of(pkg, r, true)
}

/// As [`stream_props`] for a stream with a compound of the incomplete tier (D81 ruling B): the same phases,
/// fractions, compositions, Z and densities, but every energy quantity of the phases and the overall (h, s, cp
/// and what follows from cp) is NaN and must not be reported. [`incomplete_present`] gives the reason.
pub fn stream_props_without_energy(pkg: &CubicPackage, r: &PtFlash) -> Result<StreamProps, FlashError> {
    props_of(pkg, r, false)
}

/// The first compound present in the flash result whose energy data are incomplete (D81), as the error an
/// energy calculation would give.
pub fn incomplete_present(pkg: &CubicPackage, r: &PtFlash) -> Option<FlashError> {
    pkg.set.iter().enumerate().find_map(|(i, c)| {
        let present = r.phases.iter().any(|ph| ph.x.get(i).is_some_and(|&x| x > 0.0));
        let property = c.missing_energy_property()?;
        present.then(|| FlashError::IncompleteCompound {
            compound: c.name.to_string(),
            property,
        })
    })
}

fn props_of(pkg: &CubicPackage, r: &PtFlash, energy: bool) -> Result<StreamProps, FlashError> {
    let n = pkg.set.len();
    if r.phases.is_empty() || r.phases.iter().any(|ph| ph.x.len() != n) {
        return Err(FlashError::InvalidInput {
            what: "flash result for this package (number of components)",
            value: n as f64,
        });
    }
    let (t, p) = (r.t, r.p);
    // Several phases: the reported labels first (D91), then each phase's properties as its label's (D99).
    let mut notes = r.notes.clone();
    let (labels, demoted) = if r.phases.len() > 1 {
        labels(pkg, r, &mut notes)?
    } else {
        (Vec::new(), Vec::new())
    };
    let mut props = Vec::with_capacity(r.phases.len());
    for (k, ph) in r.phases.iter().enumerate() {
        let pp = if r.phases.len() == 1 {
            let pp = if energy {
                pkg.phase_props(t, p, &ph.x, ph.eval.root)?
            } else {
                pkg.phase_props_without_energy(t, p, &ph.x, ph.eval.root, None, None)?
            };
            if pp.label == PhaseLabel::Liquid && dense_gas(pkg, r, k, &mut notes)? {
                let mut gas = if energy {
                    pkg.phase_props_as(t, p, &ph.x, ph.eval.root, PhaseLabel::Vapour)?
                } else {
                    pkg.phase_props_without_energy(t, p, &ph.x, ph.eval.root, Some(PhaseLabel::Vapour), None)?
                };
                // The notes of the label by itself, among them that of a supercritical pure component.
                push_unique(&mut gas.notes, &pp.notes);
                gas
            } else if pp.label == PhaseLabel::Liquid && pkg.needs_bubble_pressure(&ph.x) {
                single_liquid(pkg, t, p, &ph.x, ph.eval.root, pp, energy)?
            } else {
                pp
            }
        } else if energy {
            pkg.phase_props_as(t, p, &ph.x, ph.eval.root, labels[k])?
        } else {
            pkg.phase_props_without_energy(t, p, &ph.x, ph.eval.root, Some(labels[k]), None)?
        };
        props.push(pp);
    }
    let pairs: Vec<(f64, &PhaseProps)> = r.phases.iter().map(|ph| ph.fraction).zip(props.iter()).collect();
    let ov = overall(&pairs)?;
    for pp in &props {
        push_unique(&mut notes, &pp.notes);
    }
    if let Some(n) = water_pair_warning(pkg, r) {
        push_unique(&mut notes, &[n]);
    }
    push_unique(&mut notes, &water_placeholder_warnings(pkg, r));
    push_unique(&mut notes, &water_below_standard_warnings(pkg, r));
    push_unique(&mut notes, &crate::glycol_warnings::glycol_warnings(pkg, r, energy));
    if let Some(n) = sw92_alpha_warning(pkg, r) {
        push_unique(&mut notes, &[n]);
    }
    if solid_co2_warning(pkg, r) {
        push_unique(&mut notes, &[SOLID_CO2.to_string()]);
    }
    for &(light, dense) in &demoted {
        push_unique(
            &mut notes,
            &[format!(
                "two vapour-like phases: the more loosely packed (v/b) is the vapour, {:.4} kg/m3, the other the \
                 liquid, {:.4} kg/m3 (D91, D163)",
                props[light].density, props[dense].density
            )],
        );
    }
    let labels = if labels.is_empty() {
        props.iter().map(|pp| pp.label).collect()
    } else {
        labels
    };
    let phases = r
        .phases
        .iter()
        .zip(props)
        .zip(labels)
        .map(|((ph, pp), label)| StreamPhase {
            label,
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

/// For every phase demoted to liquid: (the vapour, the demoted phase).
type Demoted = Vec<(usize, usize)>;

/// A dense fluid the phase identification parameter calls a liquid, but above its critical temperature: a gas (D170). Not
/// with the HYSYS-style labels, which are that program's rule.
/// A name that could not be decided is a warning in `notes` (D231).
fn dense_gas(pkg: &CubicPackage, r: &PtFlash, k: usize, notes: &mut Vec<String>) -> Result<bool, FlashError> {
    if pkg.label_convention != LabelConvention::PhaseIdentification {
        return Ok(false);
    }
    let (x, v) = (&r.phases[k].x, r.phases[k].eval.v);
    let name = crate::dense_fluid(&pkg.eos, x, r.t, v);
    let (name, warning) = crate::gas_or_liquid::name_or_warn(&pkg.eos, r.t, r.p, x, v, name)?;
    push_unique(notes, warning.as_slice());
    Ok(name == crate::DenseFluid::Gas)
}

/// The reported label of every phase of a multiphase result (D91, amended by D163). Only the loosest packed phase, by
/// v / b, can be the vapour. It is, if it is a gas on its own: by THERMO-DESIGN 4.5 rules 1 and 2 (the package's label
/// convention), or because it is above its critical temperature. The others are liquids. Each phase then gets the properties of its label (owner's ruling, D99): a liquid the
/// liquid density method and no Z, a vapour its Z.
fn labels(pkg: &CubicPackage, r: &PtFlash, notes: &mut Vec<String>) -> Result<(Vec<PhaseLabel>, Demoted), FlashError> {
    let mut out = Vec::with_capacity(r.phases.len());
    for ph in &r.phases {
        let s = pkg.eos.solve(r.t, r.p, &ph.x, ph.eval.root)?;
        out.push(pkg.eos.phase_label_with(r.t, r.p, &ph.x, &s, pkg.label_convention)?.0);
    }
    let loose = |k: usize| crate::pt::looseness(&pkg.eos, &r.phases[k].eval, &r.phases[k].x);
    let light = (0..out.len())
        .max_by(|&a, &b| loose(a).total_cmp(&loose(b)))
        .unwrap_or(0);
    if out[light] == PhaseLabel::Liquid && dense_gas(pkg, r, light, notes)? {
        out[light] = PhaseLabel::Vapour;
    }
    let gas = out[light] == PhaseLabel::Vapour;
    let mut demoted = Vec::new();
    for (k, label) in out.iter_mut().enumerate() {
        if k != light && *label == PhaseLabel::Vapour {
            *label = PhaseLabel::Liquid;
            if gas {
                demoted.push((light, k));
            }
        }
    }
    if out.len() == 3 && out.iter().all(|l| *l == PhaseLabel::Liquid) {
        push_unique(
            notes,
            &["three liquid phases; liquid1/liquid3 ordered by density".to_string()],
        );
    }
    for (k, (ph, l)) in r.phases.iter().zip(&out).enumerate() {
        if *l != ph.label {
            push_unique(
                notes,
                &[format!(
                    "phase {} of the flash ({:?} by the larger v/b) is reported as {:?} by its phase identification \
                     parameter and critical temperature (D91, D163), with the properties of a {:?} phase (D99)",
                    k + 1,
                    ph.label,
                    l,
                    l
                )],
            );
        }
    }
    Ok((out, demoted))
}

/// Compounds that are miscible with water but split from it into two liquids with k_ij = 0 (D84, D86): water-pair
/// k_ij arrive with milestone 4 (owner's ruling, D88). Propylene glycol left the list with its own k_ij (D180).
const WATER_MISCIBLE: &[&str] = &["Sulfolane"];

/// D88 (owner's ruling): a result with water and a compound of [`WATER_MISCIBLE`] that has two dense phases (both
/// Z < 0.3) carries a warning; the split may be an artefact of the missing k_ij. The labels are not changed.
fn water_pair_warning(pkg: &CubicPackage, r: &PtFlash) -> Option<String> {
    let present = |i: usize| r.phases.iter().any(|ph| ph.x.get(i).is_some_and(|&x| x > 0.0));
    let mut water = false;
    let mut partner = None;
    for (i, c) in pkg.set.iter().enumerate() {
        if !present(i) {
            continue;
        }
        if pkg.eos.constants(i).water {
            water = true;
        } else if WATER_MISCIBLE.contains(&&*c.name) {
            partner = Some(c.name.to_string());
        }
    }
    let dense = r.phases.iter().filter(|ph| ph.eval.z < 0.3).count() >= 2;
    (water && dense).then_some(())?;
    let partner = partner?;
    Some(format!(
        "water / {partner}: water pair k_ij not available; a liquid split may be false (two dense phases; \
         labelled by the phase identification parameter, D88, D91)"
    ))
}

/// D130 (owner's ruling Q4): a result with water and a hydrocarbon whose water k_ij is the 0.5 placeholder (no
/// accepted water-side data, or a fit that failed its test) carries the D88 warning, with the reason.
fn water_placeholder_warnings(pkg: &CubicPackage, r: &PtFlash) -> Vec<String> {
    let present = |i: usize| r.phases.iter().any(|ph| ph.x.get(i).is_some_and(|&x| x > 0.0));
    if !(0..pkg.eos.len()).any(|i| pkg.eos.constants(i).water && present(i)) {
        return Vec::new();
    }
    pkg.set
        .iter()
        .enumerate()
        .filter(|&(i, _)| present(i))
        .filter_map(|(_, c)| {
            fs_thermo::water_placeholder_reason(c).map(|why| {
                format!(
                    "water / {}: water pair k_ij not available (0.5 placeholder: {why}, D130); the water content                      of the hydrocarbon phase and any liquid split are not validated",
                    c.name
                )
            })
        })
        .collect()
}

/// D131 (owner's ruling 3): a result with water and ethanol, MEA or MDEA, whose water k_ij is fitted but below the
/// D130 standard, carries a warning. D134 (owner's ruling): water and methanol (on the CPA list for the water
/// activity) carry the same kind of warning.
fn water_below_standard_warnings(pkg: &CubicPackage, r: &PtFlash) -> Vec<String> {
    let present = |i: usize| r.phases.iter().any(|ph| ph.x.get(i).is_some_and(|&x| x > 0.0));
    if !(0..pkg.eos.len()).any(|i| pkg.eos.constants(i).water && present(i)) {
        return Vec::new();
    }
    pkg.set
        .iter()
        .enumerate()
        .filter(|&(i, _)| present(i))
        .filter_map(|(_, c)| {
            if fs_thermo::water_below_standard_reason(c).is_some() {
                Some(format!(
                    "water / {}: water pair k_ij fitted but below the D130 standard (on the CPA list, D131); \
                     bubble points and vapour compositions are approximate",
                    c.name
                ))
            } else {
                fs_thermo::water_cpa_listed_reason(c).map(|_| {
                    format!(
                        "water / {}: water pair k_ij fitted to bubble P, but its water activity coefficient is \
                         4-7 % high (on the CPA list, D134); water activities are approximate",
                        c.name
                    )
                })
            }
        })
        .collect()
}

/// D90 (owner's ruling 4): with the SW92 water alpha (the named SW92 option), a stream with water below 75 C carries
/// the warning; the alpha's vapour pressure is -7.5 % at 25 C against IAPWS-95 (SW92-NOTES, check 1).
fn sw92_alpha_warning(pkg: &CubicPackage, r: &PtFlash) -> Option<String> {
    let sw92 = matches!(
        pkg.eos.config().water_alpha,
        fs_thermo::WaterAlpha::SoreideWhitson1992 { .. }
    );
    let water = (0..pkg.eos.len())
        .any(|i| pkg.eos.constants(i).water && r.phases.iter().any(|ph| ph.x.get(i).is_some_and(|&x| x > 0.0)));
    (sw92 && water && r.t < 348.15)
        .then(|| "SW92 water alpha underpredicts water vapour pressure below 75 C (-7.5 % at 25 C)".to_string())
}

/// The warning of the owner's ruling on D100 (D101).
pub const SOLID_CO2: &str = "solid CO2 may form; not modelled";

/// D101 (owner's ruling on D100): a CO2-rich phase (CO2 mole fraction above 0.5) below CO2's triple-point
/// temperature (the database's `tm`, CoolProp / Span-Wagner 216.592 K) would be solid; the engine has no solid
/// CO2, so the state is outside the model.
fn solid_co2_warning(pkg: &CubicPackage, r: &PtFlash) -> bool {
    pkg.set.iter().enumerate().any(|(i, c)| {
        c.cas == "124-38-9"
            && c.tm.as_ref().is_some_and(|tm| r.t < tm.value)
            && r.phases.iter().any(|ph| ph.x.get(i).is_some_and(|&x| x > 0.5))
    })
}

/// A single-phase liquid whose density method needs it (water-rich with the default, D167): its bubble pressure at T by
/// `flash_t_vf` at vapour fraction 0, then the Chueh-Prausnitz correction from it. When no bubble point exists at
/// T (above the mixture's critical region, for example) the saturated density stays, with the note of D65 and
/// the reason.
fn single_liquid(
    pkg: &CubicPackage,
    t: f64,
    p: f64,
    x: &[f64],
    root: fs_thermo::RootChoice,
    pp: PhaseProps,
    energy: bool,
) -> Result<PhaseProps, FlashError> {
    match crate::flash_t_vf(&pkg.eos, t, 0.0, x, &crate::SaturationOptions::default()) {
        Ok(b) if energy => Ok(pkg.phase_props_bubble(t, p, x, root, b.primary.p)?),
        Ok(b) => Ok(pkg.phase_props_without_energy(t, p, x, root, None, Some(b.primary.p))?),
        Err(e) => {
            let mut pp = pp;
            pp.notes.push(format!("bubble pressure of the liquid not found ({e})"));
            Ok(pp)
        }
    }
}
