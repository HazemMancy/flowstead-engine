//! From the request to what the solver takes: the fluid, the graph, the feeds and the units (docs/M6-DESIGN.md 3.1).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::contract::{self, Flowsheet, MessageLevel, SimObject, SolverMessage, TransportSelection};
use crate::hypothetical::{self, flowsheet_rho15, flowsheet_set};
use crate::{message, packages, steam, stream_keys};
use fs_components::ComponentSet;
use fs_flash::WaterHandling;
use fs_solver::Object;
use fs_solver::graph::{self, Connection, Graph, GraphError};
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, LiquidDensityMethod};
use fs_unitops::fluid::eos::{EosFluid, EosParts};
use fs_unitops::fluid::steam::SteamFluid;
use fs_unitops::fluid::{AmountBasis, Fluid, StateSpec};
use fs_unitops::registry;
use fs_unitops::spec::SpecSet;
use fs_unitops::stream::{Feed, FlowSpec};
use fs_unitops::unit::{CurveDef, CurvePointDef, ObjectKind, PipeSectionDef, UnitDef};

/// The fluid by its concrete type, for the report; the solver and the units see a [`Fluid`].
#[derive(Debug)]
pub(crate) enum Package {
    Eos(Box<EosFluid>),
    Steam(SteamFluid),
}

/// The fluid of a request, and what the report needs beside it.
#[derive(Debug)]
pub(crate) struct Model {
    pub(crate) package: Package,
    /// `waterDew` (D113): the water dew point and content of every solved material stream.
    pub(crate) water_dew: bool,
    /// Ideal-liquid molar volumes at 60 F (D191).
    pub(crate) std_volumes: Vec<Result<f64, String>>,
    /// The request names its enthalpy basis.
    basis_named: bool,
}

impl Model {
    pub(crate) fn fluid(&self) -> &dyn Fluid {
        match &self.package {
            Package::Eos(f) => f.as_ref(),
            Package::Steam(f) => f,
        }
    }
}

/// The model of a request, with its messages; or why the request cannot be modelled.
pub(crate) fn model(fs: &Flowsheet, messages: &mut Vec<SolverMessage>) -> Result<Model, String> {
    // Steam Tables (IAPWS-IF97), pure water (D125).
    if packages::find(fs.property_package.as_deref()) == Ok(packages::Package::SteamTables) {
        let water = steam::check(fs)?;
        messages.extend(steam::messages(fs));
        return Ok(Model {
            package: Package::Steam(SteamFluid::new(water)),
            water_dew: false,
            std_volumes: vec![Ok(steam::std_molar_volume())],
            basis_named: true,
        });
    }
    let mut info = Vec::new();
    let m = build_model(fs, &mut info)?;
    messages.extend(info.into_iter().map(|t| message(MessageLevel::Info, t, None)));
    messages.extend((m.density_warnings.into_iter()).map(|t| message(MessageLevel::Warning, t, None)));
    messages.extend(contract::unread::activity_parameters(fs));
    Ok(Model {
        package: Package::Eos(Box::new(EosFluid::new(EosParts {
            name: fs.property_package.clone().unwrap_or_default(),
            names: m.names,
            pkg: m.pkg,
            water: m.water,
            content_basis: m.content_basis,
            transport: m.transport,
            transport_components: m.transport_components,
        }))),
        water_dew: m.water_dew,
        std_volumes: m.std_volumes,
        basis_named: m.basis_named,
    })
}

/// The graph of the request (docs/M6-DESIGN.md 11.2).
pub(crate) fn graph(fs: &Flowsheet) -> Result<Graph, GraphError> {
    let objects: Vec<(&str, ObjectKind)> = fs
        .objects
        .iter()
        .map(|o| (o.id.as_str(), ObjectKind::of(&o.kind)))
        .collect();
    let connections: Vec<Connection> = fs
        .connections
        .iter()
        .map(|c| Connection {
            from: &c.from_object,
            from_port: c.from_port,
            to: &c.to_object,
            to_port: c.to_port,
        })
        .collect();
    graph::build(&objects, &connections)
}

/// A feed stream as it was read, with what is to be said before and after its state's own messages.
#[derive(Debug, Default)]
pub(crate) struct ReadFeed {
    pub(crate) before: Vec<SolverMessage>,
    pub(crate) after: Vec<SolverMessage>,
    /// Why it could not be read.
    pub(crate) refused: Option<String>,
}

/// Every object of the request for the solver, and, by object, the feeds that the graph found as they were read.
pub(crate) fn objects(fs: &Flowsheet, model: &Model, graph: &Graph) -> (Vec<Object>, Vec<Option<ReadFeed>>) {
    let mut feeds: Vec<Option<ReadFeed>> = fs.objects.iter().map(|_| None).collect();
    let mut objects: Vec<Object> = fs
        .objects
        .iter()
        .map(|o| match ObjectKind::of(&o.kind) {
            k if k.is_stream() || k == ObjectKind::ReliefValve => Object::Other,
            k => Object::Unit(k, registry::build(unit(o, k))),
        })
        .collect();
    for &i in &graph.feeds {
        let o = &fs.objects[i];
        let mut read = ReadFeed::default();
        match read_feed(model, o, &mut read.before) {
            Ok(f) => {
                objects[i] = Object::Feed(f);
                read.after = surplus_flow(o);
            }
            Err(why) => read.refused = Some(why),
        }
        feeds[i] = Some(read);
    }
    (objects, feeds)
}

fn unit(o: &SimObject, kind: ObjectKind) -> UnitDef {
    let points = |p: &[contract::CurvePoint]| -> Vec<CurvePointDef> {
        p.iter()
            .map(|p| CurvePointDef {
                flow: p.flow,
                head: p.head,
                efficiency: p.efficiency,
                npshr: p.npshr,
            })
            .collect()
    };
    UnitDef {
        id: o.id.clone(),
        kind,
        specs: SpecSet::new(o.specs.iter().map(|(k, s)| (k.clone(), s.si)).collect()),
        refs: o.refs.clone(),
        curve: o.curve.as_ref().map(|c| CurveDef {
            points: points(&c.points),
            speed: c.speed,
            speed_lines: c.speed_lines.iter().map(|l| (l.speed, points(&l.points))).collect(),
            operating_speed: c.operating_speed,
            fit: c.fit.clone(),
            order: c.order,
            path: c.path.clone(),
        }),
        pipe_sections: o
            .pipe_sections
            .iter()
            .flatten()
            .map(|s| PipeSectionDef {
                fitting: s.fitting.clone(),
                length: s.length,
                elevation_change: s.elevation_change,
                count: s.count,
                inner_diameter: s.inner_diameter,
                outer_diameter: s.outer_diameter,
                roughness: s.roughness,
                increments: s.increments,
                k: s.k,
            })
            .collect(),
    }
}

fn spec(o: &SimObject, key: &str) -> Option<f64> {
    o.specs.get(key).map(|s| s.si)
}

fn read_feed(model: &Model, o: &SimObject, messages: &mut Vec<SolverMessage>) -> Result<Feed, String> {
    if let Some(e) = negative_flow(o) {
        return Err(e);
    }
    let z = match &model.package {
        Package::Eos(f) => composition(f, o, messages)?,
        Package::Steam(f) => {
            steam::check_composition(f.component(0), o)?;
            vec![1.0]
        }
    };
    let spec_ = state_spec(model, o, &z, messages)?;
    let flow = match (spec(o, "molarFlow"), spec(o, "massFlow")) {
        (Some(n), _) => Some(FlowSpec::Molar(n)),
        (None, Some(m)) => Some(FlowSpec::Mass(m)),
        (None, None) => None,
    };
    Ok(Feed { z, spec: spec_, flow })
}

fn surplus_flow(o: &SimObject) -> Vec<SolverMessage> {
    if o.specs.contains_key("molarFlow") && o.specs.contains_key("massFlow") {
        vec![message(
            MessageLevel::Warning,
            "massFlow is ignored: molarFlow already fixes the flow",
            Some(&o.id),
        )]
    } else {
        Vec::new()
    }
}

/// A flow below zero is an error; zero is a flow (docs/M6-DESIGN.md 5.5, 7.1).
fn negative_flow(o: &SimObject) -> Option<String> {
    ["molarFlow", "massFlow"].into_iter().find_map(|k| {
        let v = o.specs.get(k)?.si;
        (v < 0.0).then(|| format!("{k} {v} is negative: a flow is zero or more"))
    })
}

/// Composition in the flowsheet's compound order; unknown names refused; normalised with a warning when the
/// fractions do not sum to one.
fn composition(fluid: &EosFluid, o: &SimObject, messages: &mut Vec<SolverMessage>) -> Result<Vec<f64>, String> {
    let mut z = vec![0.0; fluid.n_components()];
    for (name, x) in &o.composition {
        let Some(i) = fluid.index_of(name) else {
            return Err(format!("composition: '{name}' is not a compound of this flowsheet"));
        };
        if !(x.is_finite() && *x >= 0.0) {
            return Err(format!("composition: {name} = {x} is not a mole fraction"));
        }
        z[i] = *x;
    }
    let sum: f64 = z.iter().sum();
    if !(sum > 0.0) {
        return Err("composition: no compound has a positive fraction".into());
    }
    if (sum - 1.0).abs() > 1e-9 {
        messages.push(message(
            MessageLevel::Warning,
            format!("composition summed to {sum}; normalised"),
            Some(&o.id),
        ));
    }
    Ok(z.into_iter().map(|x| x / sum).collect())
}

/// What fixes a feed stream, from two of its specifications (D73), in this order of precedence: temperature and pressure; pressure or
/// temperature with `vapourFraction` (THERMO-DESIGN 8.4; at 0 or 1 only the bulk phase is reported); pressure with `massEnthalpy` or
/// `massEntropy` (8.5). A specification left over is ignored with a warning. The contract's values are per kilogram; here they become the
/// fluid's, per unit of its amount.
fn state_spec(model: &Model, o: &SimObject, z: &[f64], messages: &mut Vec<SolverMessage>) -> Result<StateSpec, String> {
    let fluid = model.fluid();
    let per_amount = |v: f64| match fluid.basis() {
        AmountBasis::Mole => {
            let mw: f64 = z.iter().enumerate().map(|(i, x)| x * fluid.molar_mass(i)).sum();
            v * mw
        }
        AmountBasis::Mass => v,
    };
    let (t, p, vf, h, s) = (
        spec(o, "temperature"),
        spec(o, "pressure"),
        spec(o, "vapourFraction"),
        spec(o, "massEnthalpy"),
        spec(o, "massEntropy"),
    );
    let (used, state): ([&str; 2], _) = match (t, p, vf, h, s) {
        (Some(t), Some(p), ..) => (["temperature", "pressure"], StateSpec::Pt { p, t }),
        (_, Some(p), Some(vf), ..) => (["pressure", "vapourFraction"], StateSpec::PVf { p, vf }),
        (Some(t), None, Some(vf), ..) => (["temperature", "vapourFraction"], StateSpec::TVf { t, vf }),
        (_, Some(p), None, Some(h), _) => (["pressure", "massEnthalpy"], StateSpec::Ph { p, h: per_amount(h) }),
        (_, Some(p), None, None, Some(s)) => (["pressure", "massEntropy"], StateSpec::Ps { p, s: per_amount(s) }),
        _ => {
            let given: Vec<&str> = o.specs.keys().map(String::as_str).collect();
            return Err(format!(
                "a feed stream needs temperature and pressure, pressure or temperature with vapourFraction, or \
                 pressure with massEnthalpy or massEntropy; given: {}",
                given.join(", ")
            ));
        }
    };
    for k in [
        "temperature",
        "pressure",
        "vapourFraction",
        "massEnthalpy",
        "massEntropy",
    ] {
        if !used.contains(&k) && o.specs.contains_key(k) {
            messages.push(message(
                MessageLevel::Warning,
                format!("{k} is ignored: {} already fix the stream", used.join(" and ")),
                Some(&o.id),
            ));
        }
    }
    if !model.basis_named
        && let ["pressure", key @ ("massEnthalpy" | "massEntropy")] = used
    {
        messages.push(message(
            MessageLevel::Warning,
            format!(
                "{key} is read on this engine's basis, heats of formation included, because the request names no enthalpyBasis. A \
                 value from a basis where the ideal gas at 298.15 K has none gives a wrong temperature here; give enthalpyBasis \
                 \"formation\" to confirm this one"
            ),
            Some(&o.id),
        ));
    }
    Ok(state)
}

/// The fluid of a request with a cubic package, and what the report needs beside it.
pub(crate) struct CubicModel {
    pub(crate) pkg: CubicPackage,
    names: Vec<String>,
    /// `waterHandling` (D105).
    water: WaterHandling,
    /// `waterDew` (D113): the water dew point and content of every solved material stream.
    water_dew: bool,
    /// `waterContentBasis` (D113); the default, wet gas, is decided by HYSYS R15 (D119).
    content_basis: fs_flash::ContentBasis,
    /// `transport` (D142): the transport-property methods.
    transport: fs_transport::TransportConfig,
    /// The component data the transport methods take, in the order of `names` (D143).
    pub(crate) transport_components: Vec<fs_transport::TransportComponent>,
    /// What the user should know about the density of heavy pseudo-components (D164).
    density_warnings: Vec<String>,
    /// Ideal-liquid molar volumes at 60 F (D191).
    std_volumes: Vec<Result<f64, String>>,
    /// The request names its enthalpy basis.
    basis_named: bool,
}

/// End of the stated range of the density constants' correlation, kg/mol (Riazi 2005, Table 2.16, p. 83).
const DENSITY_CONSTANTS_M_MAX: f64 = 0.700;

/// D164: the pressure effect is too weak for very heavy pseudo-components, and their constants are extrapolated.
fn heavy_density_warning(set: &ComponentSet, data: &[Option<fs_thermo::DensityDatum>]) -> Option<String> {
    let names = |test: &dyn Fn(&fs_components::Compound, f64) -> bool| -> Vec<&str> {
        set.iter()
            .zip(data)
            .filter(|(c, d)| d.is_some_and(|d| test(c, d.constants.map_or(c.omega.value, |k| k.omega))))
            .map(|(c, _)| &*c.name)
            .collect()
    };
    let heavy = names(&|_, omega| omega > fs_thermo::pseudo_density::OMEGA_WARNING);
    if heavy.is_empty() {
        return None;
    }
    let mut text = format!(
        "liquid density: {} {} an acentric factor above 1. A liquid rich in such heavy components becomes denser \
         with pressure more slowly here than it really does: on two measured bitumens the method gave 55 to 79 % \
         of the real increase, a density up to 1.5 % low at 10 MPa. At low pressure it follows the given density \
         (D164)",
        heavy.join(", "),
        if heavy.len() == 1 { "has" } else { "have" }
    );
    let beyond = names(&|c, _| c.molar_mass.value > DENSITY_CONSTANTS_M_MAX);
    if !beyond.is_empty() {
        text += &format!(
            ". The critical constants behind its temperature and pressure effect (Kesler-Lee) are extrapolated for {}: \
             their stated range ends at a molar mass of 700",
            beyond.join(", ")
        );
    }
    Some(text)
}

/// The one thing `solve` leaves out of [`EosConfig::of`]: the effective critical constants of hydrogen and helium (D75). Their
/// k_ij were not fitted with them, and alone they make mixtures worse (D233). D232 removes this together with new k_ij.
fn without_quantum_gases(cfg: &mut EosConfig) {
    cfg.quantum.fill(None);
}

pub(crate) fn build_model(fs: &Flowsheet, info: &mut Vec<String>) -> Result<CubicModel, String> {
    let family = family_of(fs.property_package.as_deref())?;
    let mut completed = fs.clone();
    for h in &mut completed.hypotheticals {
        let (c, estimates) = hypothetical::complete(h)?;
        *h = c;
        info.extend(estimates);
    }
    let fs = &completed;
    let (set, data) = flowsheet_set(fs, family)?;
    let consts: Vec<CubicConstants> = set
        .iter()
        .map(|c| CubicConstants {
            tc: c.tc.value,
            pc: c.pc.value,
            omega: c.omega.value,
            water: c.family == fs_components::Family::Water,
        })
        .collect();
    let mut cfg = EosConfig::of(&set, family);
    without_quantum_gases(&mut cfg);
    // D156: a flowsheet whose hypotheticals are all Pedersen-characterised (`eosSet`) takes Pedersen et al.'s whole
    // k_ij set; assay cuts and ordinary mixtures keep D63; with both kinds of hypothetical, D63 (said in the info).
    let pedersen = fs.hypotheticals.iter().filter(|h| h.eos_set.is_some()).count();
    let hc = if pedersen > 0 && pedersen == fs.hypotheticals.len() {
        fs_thermo::HydrocarbonKij::Pedersen2024 { family }
    } else {
        if pedersen > 0 {
            info.push(
                "k_ij: Pedersen-characterised and other hypotheticals together: the engine's set (D63) for all, not \
                 Pedersen et al. 2024's (D156)"
                    .into(),
            );
        }
        fs_thermo::HydrocarbonKij::default()
    };
    let mut table = fs_thermo::database_kij(&set, hc).map_err(|e| e.to_string())?;
    for bp in &fs.interaction_parameters {
        let (Some(i), Some(j)) = (set.index_of(&bp.a), set.index_of(&bp.b)) else {
            return Err(format!(
                "interaction parameter {} / {}: not a compound of this flowsheet",
                bp.a, bp.b
            ));
        };
        if i == j {
            return Err(format!("interaction parameter {} / {}: the same compound", bp.a, bp.b));
        }
        table.set_request(i, j, bp.kij).map_err(|e| e.to_string())?;
    }
    let count = |f: fn(&fs_thermo::KijSource) -> bool| table.entries.iter().filter(|e| f(&e.source)).count();
    let n_pcs24 = count(|s| matches!(s, fs_thermo::KijSource::Pedersen2024 { .. }));
    if n_pcs24 > 0 {
        info.push(format!(
            "k_ij (D156): {n_pcs24} pair(s) from Pedersen et al. 2024 (p. 138, hydrocarbon pairs zero; Table 4.2 for \
             N2, CO2, H2S, with the CO2-C7+ and PR N2-CO2 misprints corrected); the rest as follows"
        ));
    }
    info.push(format!(
        "k_ij (D63): {} pair(s) Chueh-Prausnitz 1967 n = 1 (HYSYS parity, D25), {} Nishiumi et al. 1988, {} from \
         the request, {} with no source (0)",
        count(|s| matches!(s, fs_thermo::KijSource::ChuehPrausnitz1967 { .. })),
        count(|s| {
            matches!(
                s,
                fs_thermo::KijSource::Nishiumi1988 { .. } | fs_thermo::KijSource::Nishiumi1988Extrapolated { .. }
            )
        }),
        count(|s| matches!(s, fs_thermo::KijSource::Request)),
        count(|s| matches!(s, fs_thermo::KijSource::NotCovered { .. })),
    ));
    if family == EosFamily::Srk && n_pcs24 == 0 {
        info.push("k_ij: the sources were fitted with Peng-Robinson; used for SRK as they are".into());
    }
    // Water pairs (D90, D130): each one with its source, fitted, tested, provisional or a placeholder.
    for e in table.entries.iter().filter(|e| {
        matches!(
            e.source,
            fs_thermo::KijSource::WaterFitted { .. }
                | fs_thermo::KijSource::WaterTested { .. }
                | fs_thermo::KijSource::WaterBelowStandard { .. }
                | fs_thermo::KijSource::WaterCpaListed { .. }
                | fs_thermo::KijSource::WaterPlaceholder { .. }
                | fs_thermo::KijSource::Glycol { .. }
                | fs_thermo::KijSource::SoreideWhitson1992 { .. }
        )
    }) {
        let (a, b) = (
            set.requested_name(e.i).unwrap_or("?"),
            set.requested_name(e.j).unwrap_or("?"),
        );
        // A temperature-dependent pair (k1 or k2 set) has no single value; its label gives the form.
        let (_, d1, _) = table.matrix.at(e.i, e.j, 300.0);
        if d1 == 0.0 {
            info.push(format!("k_ij {a} / {b} = {}: {}", e.k, e.source.label()));
        } else {
            info.push(format!("k_ij {a} / {b} (temperature-dependent): {}", e.source.label()));
        }
    }
    for e in table.not_covered() {
        let (a, b) = (
            set.requested_name(e.i).unwrap_or("?"),
            set.requested_name(e.j).unwrap_or("?"),
        );
        info.push(format!("k_ij {a} / {b}: {}", e.source.label()));
    }
    cfg.kij = table.matrix;
    let eos = CubicEos::new(consts, cfg).map_err(|e| e.to_string())?;
    let mut pkg = CubicPackage::new(set, eos, Basis::default());
    let mut density_warnings = Vec::new();
    if data.iter().any(Option::is_some) {
        let d = fs_thermo::PseudoDensity::new(pkg.set.iter(), &data).map_err(|e| e.to_string())?;
        pkg.liquid_density = LiquidDensityMethod::Costald(d.constants(&pkg.set));
        pkg.pseudo_density = Some(d);
    }
    match fs.liquid_density.as_deref() {
        None | Some("costald") => {
            info.push(
                "liquid density: COSTALD (Hankinson-Thomson 1979), pressure correction Chueh-Prausnitz 1969 with V* \
                 and omega_SRK from the mole-fraction sum of the components' vapour pressures (HYSYS's rule); above a \
                 reduced temperature of 0.95 the equation of state's volume, stretched to meet it; for every phase denser \
                 than the critical volume, whatever its label (D167). Phases of more than half water: from their \
                 bubble pressure (D70)"
                    .into(),
            );
            if pkg.pseudo_density.is_some() {
                info.push(
                    "phases with pseudo-components: COSTALD with each one's characteristic volume from its own \
                     density and the pressure effect of Thomson et al. 1982, in every phase denser than the EOS \
                     critical volume; critical constants for density from its boiling point and SG, not the EOS's \
                     (D164)"
                        .into(),
                );
                density_warnings.extend(heavy_density_warning(&pkg.set, &data));
            }
        }
        Some("costaldHysys") => {
            if let LiquidDensityMethod::Costald(c) = pkg.liquid_density {
                pkg.liquid_density = LiquidDensityMethod::CostaldHysys(c);
            }
            info.push(
                "liquid density: HYSYS's rule at every temperature. Up to a reduced temperature of 0.95 it is the \
                 engine's default; from there it blends to the plain volume of the equation of state at 1.0. In that \
                 range the density can rise with temperature, by up to 14 % with Peng-Robinson and 8 % with SRK, and above \
                 it the volume is that of the equation of state, up to 11 % off for methane at 300 bar (D167)"
                    .into(),
            );
        }
        Some("eos") => {
            pkg.liquid_density = LiquidDensityMethod::Eos;
            pkg.pseudo_density = None;
            info.push("liquid density: from the equation of state".into());
        }
        Some(o) => {
            return Err(format!(
                "liquid density method '{o}' is not available (costald, costaldHysys, eos)"
            ));
        }
    }
    match fs.volume_shift.as_deref() {
        None | Some("none") => info.push("volume shift: none".into()),
        Some(m @ ("pedersen" | "pedersenT")) => {
            let consts: Vec<(f64, f64, f64)> = pkg
                .set
                .iter()
                .map(|c| (c.tc.value, c.pc.value, c.omega.value))
                .collect();
            let mw: Vec<f64> = pkg.set.iter().map(|c| c.molar_mass.value).collect();
            pkg.volume_shift = fs_thermo::VolumeShift::pedersen_c7plus(
                &pkg.eos,
                family != EosFamily::Srk,
                &consts,
                &mw,
                &flowsheet_rho15(fs, &pkg.set),
                m == "pedersenT",
            )
            .map_err(|e| format!("volume shift '{m}': {e}"))?;
            info.push(format!(
                "volume shift: Pedersen et al. (2024) {} for the hypotheticals (density at 15 C, or 1000 SG; applied \
                 to assay cuts as to C7+ fractions), Eq. 4.46 / 4.49 for the database compounds (D156 Q-G3){}",
                if m == "pedersenT" {
                    "Eq. 5.9 (linear in T)"
                } else {
                    "Eq. 5.6"
                },
                if pkg.liquid_density == LiquidDensityMethod::Eos {
                    ""
                } else {
                    "; the liquid density reported is COSTALD's (liquidDensity \"eos\" for the shifted EOS)"
                }
            ));
        }
        Some(o) => {
            return Err(format!(
                "volume shift '{o}' is not available (none, pedersen, pedersenT)"
            ));
        }
    }
    match fs.enthalpy_basis.as_deref() {
        None | Some("formation") => {
            info.push("enthalpy and entropy: formation basis, HYSYS-compatible heats of formation and datum".into())
        }
        Some(o) => return Err(format!("enthalpy basis '{o}' is not available (formation)")),
    }
    let water = match fs.water_handling.as_deref() {
        None | Some("rigorous") => WaterHandling::Rigorous,
        Some("free_water") => {
            info.push(
                "water handling: free water in every flash of feed streams (PT, PH, PS, P-VF, T-VF) and in valve \
                 outlets; vapour fraction of the whole stream; outside the PT flash no aqueous phase where pure \
                 liquid water cannot exist (D105, D114)"
                    .into(),
            );
            WaterHandling::FreeWater
        }
        Some(o) => return Err(format!("water handling '{o}' is not available (rigorous, free_water)")),
    };
    if water == WaterHandling::Rigorous {
        info.push("water handling: rigorous three-phase flash".into());
    }
    let content_basis = match fs.water_content_basis.as_deref() {
        None | Some("wet_gas") => fs_flash::ContentBasis::WetGas,
        Some("dry_gas") => fs_flash::ContentBasis::DryGas,
        Some(o) => return Err(format!("water content basis '{o}' is not available (wet_gas, dry_gas)")),
    };
    let transport = transport_config(fs.transport.as_ref(), fs.vapour_viscosity.as_deref())?;
    let water_dew = fs.water_dew.unwrap_or(false);
    if water_dew {
        info.push(format!(
            "water dew point and water content (D95, D111, D113): {} for every solved material stream; below 0 C \
             against subcooled liquid water (B1) and ice Ih (B2); content {}",
            match water {
                WaterHandling::Rigorous => "rigorous (W1)",
                WaterHandling::FreeWater => "free water",
            },
            content_basis.label(),
        ));
    }
    Ok(CubicModel {
        names: fs.compounds.clone(),
        water,
        water_dew,
        content_basis,
        transport,
        transport_components: transport_components(fs, &pkg.set)?,
        density_warnings,
        std_volumes: stream_keys::std_molar_volumes(&pkg.set),
        basis_named: fs.enthalpy_basis.is_some(),
        pkg,
    })
}

/// The component data of the transport methods, each hypothetical with its viscosity correction (D176).
fn transport_components(fs: &Flowsheet, set: &ComponentSet) -> Result<Vec<fs_transport::TransportComponent>, String> {
    let key = |s: &str| s.trim().to_ascii_lowercase();
    set.iter()
        .map(|c| {
            let mut t = fs_transport::TransportComponent::from_compound(c);
            let given = fs.hypotheticals.iter().find(|h| key(&h.name) == key(&c.name));
            if let Some(h) = given.filter(|h| !h.viscosity_correction.is_empty()) {
                t.viscosity_correction = (h.viscosity_correction.iter())
                    .map(|k| (k.temperature, k.value))
                    .collect();
                if let (Some(tb), Some(sg)) = (t.tb, t.sg) {
                    fs_transport::cut_viscosity::tuning::check(tb, sg, &t.viscosity_correction)
                        .map_err(|why| format!("hypothetical '{}': viscosityCorrection: {why} (D176)", h.name))?;
                }
            }
            Ok(t)
        })
        .collect()
}

/// The `transport` object to the engine's method selection (D142). An unknown value is an error naming the choices.
/// `app`: the flowsheet's own `vapourViscosity`, the app's name for one of them (D191).
fn transport_config(
    sel: Option<&TransportSelection>,
    app: Option<&str>,
) -> Result<fs_transport::TransportConfig, String> {
    use fs_transport::{Conductivity, LiquidConductivity, LiquidViscosity, SurfaceTension, VapourViscosity};
    let mut cfg = fs_transport::TransportConfig::default();
    match app {
        None => {}
        Some("lge") => cfg.vapour_viscosity = VapourViscosity::LeeGonzalezEakin,
        Some(o) => return Err(format!("vapourViscosity '{o}' is not available (lge)")),
    }
    let Some(s) = sel else { return Ok(cfg) };
    if let (Some(a), Some(t)) = (app, s.vapour_viscosity.as_deref())
        && t != "leeGonzalezEakin"
    {
        return Err(format!(
            "vapourViscosity '{a}' and transport.vapourViscosity '{t}' are different methods: give one"
        ));
    }
    match s.vapour_viscosity.as_deref() {
        None => {}
        Some("chung") => cfg.vapour_viscosity = VapourViscosity::Chung,
        Some("leeGonzalezEakin") => cfg.vapour_viscosity = VapourViscosity::LeeGonzalezEakin,
        Some(o) => {
            return Err(format!(
                "transport vapourViscosity '{o}' is not available (chung, leeGonzalezEakin)"
            ));
        }
    }
    match s.liquid_viscosity.as_deref() {
        None | Some("pedersenCs") => cfg.liquid_viscosity = LiquidViscosity::PedersenCs,
        // The heavy-oil form by name (D162); "pedersenCs" takes the default one.
        Some("pedersenCsTwu1985") => cfg.liquid_viscosity = LiquidViscosity::PedersenCsTwu1985,
        Some("pedersenCsPedersen2024") => cfg.liquid_viscosity = LiquidViscosity::PedersenCsPedersen2024,
        Some("pedersenCsLindeloff2004") => cfg.liquid_viscosity = LiquidViscosity::PedersenCsLindeloff2004,
        Some("lbc") => cfg.liquid_viscosity = LiquidViscosity::Lbc,
        Some(o) => {
            return Err(format!(
                "transport liquidViscosity '{o}' is not available (pedersenCs, pedersenCsTwu1985, pedersenCsPedersen2024, pedersenCsLindeloff2004, lbc)"
            ));
        }
    }
    // D148: Chung is the vapour default (Q-D1) and Rice-Teja the hydrocarbon-liquid default (stage 2).
    match s.thermal_conductivity.as_deref() {
        None => cfg.thermal_conductivity = Conductivity::default(),
        Some("chung") => cfg.thermal_conductivity = Conductivity::Chung,
        Some("pedersenCs") => cfg.thermal_conductivity = Conductivity::PedersenCs,
        Some(o) => {
            return Err(format!(
                "transport thermalConductivity '{o}' is not available (chung, pedersenCs)"
            ));
        }
    }
    match s.liquid_thermal_conductivity.as_deref() {
        None => cfg.liquid_thermal_conductivity = LiquidConductivity::default(),
        Some("chung") => cfg.liquid_thermal_conductivity = LiquidConductivity::Chung,
        Some("pedersenCs") => cfg.liquid_thermal_conductivity = LiquidConductivity::PedersenCs,
        Some("riceTeja") => cfg.liquid_thermal_conductivity = LiquidConductivity::RiceTeja,
        Some(o) => {
            return Err(format!(
                "transport liquidThermalConductivity '{o}' is not available (chung, pedersenCs, riceTeja)"
            ));
        }
    }
    match s.surface_tension.as_deref() {
        None | Some("macleodSugden") => cfg.surface_tension = SurfaceTension::MacleodSugden,
        Some(o) => {
            return Err(format!(
                "transport surfaceTension '{o}' is not available (macleodSugden)"
            ));
        }
    }
    Ok(cfg)
}

/// The cubic equation of a package name (ARCHITECTURE 6).
pub(crate) fn family_of(name: Option<&str>) -> Result<EosFamily, String> {
    match packages::find(name)? {
        packages::Package::Cubic(f) => Ok(f),
        packages::Package::SteamTables => Err("the Steam Tables are not a cubic equation of state".into()),
    }
}
