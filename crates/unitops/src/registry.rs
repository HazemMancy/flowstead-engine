//! Which module calculates which object type. A task fills its own module's [`Module`]; this table does not change.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::unit::{ObjectKind, Port, UnitDef, UnitError, UnitOp};
use crate::{
    component_splitter, compressor, expander, heat_exchanger, heater_cooler, mixer, orifice, pipe, pump, separator,
    splitter, tank, valve,
};

/// What a unit's module tells about itself.
#[derive(Debug, Clone, Copy)]
pub struct Module {
    /// The task that builds it.
    pub task: &'static str,
    pub built: bool,
    pub ports: &'static [Port],
    /// The keys of `specs` and `refs`, and the fields (`curve`, `pipeSections`), that the unit uses. A key ending in `:` stands for all
    /// that begin with it. The contract's message "not used by this build yet" ends for a key as soon as it is here.
    pub takes: &'static [&'static str],
    pub build: fn(&UnitDef) -> Result<Box<dyn UnitOp>, UnitError>,
}

impl Module {
    /// A module its task has not built yet.
    pub const fn stub(
        task: &'static str,
        ports: &'static [Port],
        build: fn(&UnitDef) -> Result<Box<dyn UnitOp>, UnitError>,
    ) -> Self {
        Self {
            task,
            built: false,
            ports,
            takes: &[],
            build,
        }
    }
}

/// The recycles are the solver's (task M6-7); their ports are here with the others.
const RECYCLE: Module = Module::stub(
    "M6-7",
    &[Port::inlet(0, "calculated"), Port::outlet(0, "assumed")],
    |_| Err(UnitError::NotBuilt("M6-7")),
);
const ENERGY_RECYCLE: Module = Module::stub(
    "M6-7",
    &[Port::energy_in(0, "calculated"), Port::energy_out(0, "assumed")],
    |_| Err(UnitError::NotBuilt("M6-7")),
);

/// `None`: streams, Set, Adjust, controller, relief valve, and the types this engine has no unit for.
pub fn module(kind: ObjectKind) -> Option<&'static Module> {
    use ObjectKind as K;
    Some(match kind {
        K::Heater => &heater_cooler::HEATER,
        K::Cooler => &heater_cooler::COOLER,
        K::AirCooler => &heater_cooler::AIR_COOLER,
        K::HeatExchanger => &heat_exchanger::MODULE,
        K::Pump => &pump::MODULE,
        K::Compressor => &compressor::MODULE,
        K::Expander => &expander::MODULE,
        K::Valve => &valve::MODULE,
        K::PipeSegment => &pipe::MODULE,
        K::OrificePlate => &orifice::MODULE,
        K::Mixer => &mixer::MODULE,
        K::Splitter => &splitter::MODULE,
        K::ComponentSplitter => &component_splitter::MODULE,
        K::Separator => &separator::TWO_PHASE,
        K::ThreePhaseSeparator => &separator::THREE_PHASE,
        K::Tank => &tank::MODULE,
        K::Recycle => &RECYCLE,
        K::EnergyRecycle => &ENERGY_RECYCLE,
        K::MaterialStream | K::EnergyStream | K::ReliefValve | K::Adjust | K::Set | K::Controller | K::Other => {
            return None;
        }
    })
}

pub fn build(def: &UnitDef) -> Result<Box<dyn UnitOp>, UnitError> {
    match module(def.kind) {
        Some(m) => (m.build)(def),
        None => Err(UnitError::NotBuilt(match def.kind {
            ObjectKind::Adjust | ObjectKind::Set | ObjectKind::Controller => "M6-7",
            ObjectKind::EnergyStream => "M6-2",
            _ => "milestone 8",
        })),
    }
}

/// Whether the unit of this type uses the key.
pub fn takes(kind: ObjectKind, key: &str) -> bool {
    module(kind).is_some_and(|m| {
        m.takes
            .iter()
            .any(|k| *k == key || (k.ends_with(':') && key.starts_with(k) && key.len() > k.len()))
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::unit::{PortKind, Side, find_port};

    const UNITS: [ObjectKind; 18] = [
        ObjectKind::Heater,
        ObjectKind::Cooler,
        ObjectKind::AirCooler,
        ObjectKind::HeatExchanger,
        ObjectKind::Pump,
        ObjectKind::Compressor,
        ObjectKind::Expander,
        ObjectKind::Valve,
        ObjectKind::PipeSegment,
        ObjectKind::OrificePlate,
        ObjectKind::Mixer,
        ObjectKind::Splitter,
        ObjectKind::ComponentSplitter,
        ObjectKind::Separator,
        ObjectKind::ThreePhaseSeparator,
        ObjectKind::Tank,
        ObjectKind::Recycle,
        ObjectKind::EnergyRecycle,
    ];

    #[test]
    fn a_unit_is_built_or_names_its_task() {
        for kind in UNITS {
            let m = module(kind).unwrap();
            let def = UnitDef {
                id: "u".into(),
                kind,
                specs: Default::default(),
                refs: Default::default(),
                curve: None,
                pipe_sections: Vec::new(),
            };
            match build(&def) {
                Ok(_) => assert!(m.built, "{kind:?}"),
                Err(UnitError::NotBuilt(t)) => {
                    assert!(!m.built && t == m.task && t.starts_with("M6-"), "{kind:?}");
                    assert!(m.takes.is_empty(), "{kind:?}");
                }
                Err(e) => panic!("{kind:?}: {e}"),
            }
        }
    }

    /// docs/M6-DESIGN.md 5.1; the numbers are the app's.
    #[test]
    fn ports_are_the_apps() {
        for kind in UNITS {
            let ports = module(kind).unwrap().ports;
            for (i, p) in ports.iter().enumerate() {
                assert!(
                    !ports[..i].iter().any(|q| (q.side, q.index) == (p.side, p.index)),
                    "{kind:?}"
                );
            }
        }
        let count = |k, side, kind| {
            let m = module(k).unwrap();
            m.ports.iter().filter(|p| p.side == side && p.kind == kind).count()
        };
        use {PortKind::*, Side::*};
        assert_eq!(count(ObjectKind::ThreePhaseSeparator, Outlet, Material), 3);
        assert_eq!(count(ObjectKind::HeatExchanger, Inlet, Material), 2);
        assert_eq!(count(ObjectKind::Pump, Inlet, Energy), 1);
        assert_eq!(count(ObjectKind::Expander, Outlet, Energy), 1);
        assert_eq!(count(ObjectKind::AirCooler, Outlet, Energy), 0);
        let mixer = module(ObjectKind::Mixer).unwrap().ports;
        assert!(find_port(mixer, Inlet, 7).is_some() && find_port(mixer, Outlet, 1).is_none());
        assert!(find_port(mixer, Inlet, -1).is_none());
    }

    #[test]
    fn takes_only_what_it_uses() {
        assert!(takes(ObjectKind::Valve, "outletPressure") && !takes(ObjectKind::Valve, "ratedCv"));
        assert!(!takes(ObjectKind::Pump, "outletPressure") && !takes(ObjectKind::Set, "offset"));
    }
}
