//! Which keys each object type takes (docs/M6-DESIGN.md 4.2 to 4.4, 5.2; D191).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! One table: a key a build uses, or the milestone that will use it. [`super::unread`] turns what is left over into
//! messages. A unit's task does not edit this table: a key marked [`Used::Later`] counts as used once the unit's own module lists it
//! ([`fs_unitops::registry::takes`]). Units are SI and are named beside each key.

/// Whether this build uses a key.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Used {
    Now,
    /// The milestone that brings it.
    Later(u8),
    /// The app's own: never used in a solve.
    AppOnly,
}
use Used::{AppOnly, Later, Now};

/// The keys of `specs` and `refs` of one or more object types. A specification key that ends in `:` stands for every key that starts
/// with it.
pub(crate) struct TypeKeys {
    pub types: &'static [&'static str],
    pub specs: &'static [(&'static str, Used)],
    pub refs: &'static [(&'static str, Used)],
}

pub(crate) const TYPES: &[TypeKeys] = &[
    TypeKeys {
        types: &["material_stream"],
        specs: &[
            ("temperature", Now),    // K
            ("pressure", Now),       // Pa
            ("vapourFraction", Now), // mole
            ("massEnthalpy", Now),   // J/kg
            ("massEntropy", Now),    // J/(kg K)
            ("molarFlow", Now),      // mol/s
            ("massFlow", Now),       // kg/s
        ],
        refs: &[],
    },
    TypeKeys {
        types: &["energy_stream"],
        specs: &[("energyFlow", Later(6))], // W
        refs: &[],
    },
    TypeKeys {
        types: &["valve"],
        specs: &[
            ("outletPressure", Now), // Pa
            ("pressureDrop", Now),   // Pa
            ("ratedCv", Later(6)),   // US units
            ("valveFl", Later(6)),   // -
            ("valveXt", Later(6)),   // -
        ],
        refs: &[],
    },
    TypeKeys {
        types: &["heater", "cooler", "air_cooler"],
        specs: &[
            ("outletTemperature", Later(6)), // K
            ("duty", Later(6)),              // W
            ("pressureDrop", Later(6)),      // Pa
        ],
        refs: &[],
    },
    TypeKeys {
        types: &["mixer", "separator", "three_phase_separator", "energy_recycle"],
        specs: &[],
        refs: &[],
    },
    TypeKeys {
        types: &["splitter"],
        specs: &[("split1", Later(6)), ("split2", Later(6))], // fractions
        refs: &[],
    },
    TypeKeys {
        types: &["component_splitter"],
        specs: &[("split:", Later(6))], // fraction of the compound's flow
        refs: &[],
    },
    TypeKeys {
        types: &["tank"],
        specs: &[("volume", Later(6))], // m3
        refs: &[],
    },
    TypeKeys {
        types: &["pump"],
        specs: &[
            ("outletPressure", Later(6)), // Pa
            ("pressureRise", Later(6)),   // Pa
            ("efficiency", Later(6)),     // 0 to 1
        ],
        refs: &[],
    },
    TypeKeys {
        types: &["compressor"],
        specs: &[
            ("outletPressure", Later(6)), // Pa
            ("pressureRise", Later(6)),   // Pa
            ("pressureRatio", Later(6)),  // -
            ("efficiency", Later(6)),     // 0 to 1
        ],
        refs: &[("efficiencyBasis", Later(6))], // "adiabatic" (default), "polytropic"
    },
    TypeKeys {
        types: &["expander"],
        specs: &[
            ("outletPressure", Later(6)), // Pa
            ("pressureDrop", Later(6)),   // Pa
            ("pressureRatio", Later(6)),  // inlet over outlet
            ("efficiency", Later(6)),     // 0 to 1
        ],
        refs: &[("efficiencyBasis", Later(6))],
    },
    TypeKeys {
        types: &["heat_exchanger"],
        specs: &[
            ("duty", Later(6)),                    // W
            ("hotOutletTemperature", Later(6)),    // K
            ("coldOutletTemperature", Later(6)),   // K
            ("hotPressureDrop", Later(6)),         // Pa
            ("coldPressureDrop", Later(6)),        // Pa
            ("overallUA", Later(6)),               // W/K
            ("heatTransferCoefficient", Later(6)), // W/(m2 K)
            ("area", Later(6)),                    // m2
            ("shellPasses", Later(6)),             // -
        ],
        refs: &[("flowArrangement", Later(6))], // "counter_current" (default), "co_current", "shell_tube"
    },
    TypeKeys {
        types: &["pipe_segment"],
        specs: &[
            ("length", Later(6)),                  // m
            ("innerDiameter", Later(6)),           // m
            ("outerDiameter", Later(6)),           // m
            ("elevationChange", Later(6)),         // m
            ("roughness", Later(6)),               // m
            ("increments", Later(6)),              // -
            ("heatTransferCoefficient", Later(6)), // W/(m2 K)
            ("ambientTemperature", Later(6)),      // K
            ("liquidViscosity", Later(6)),         // Pa s
            ("gasViscosity", Later(6)),            // Pa s
            ("surfaceTension", Later(6)),          // N/m
        ],
        refs: &[
            ("correlation", Later(6)),    // "beggs_brill" (default)
            ("flowPatternMap", Later(6)), // "original" (default, Beggs and Brill 1973), "transition"
            ("nps", AppOnly),
            ("schedule", AppOnly),
            ("service", AppOnly),
        ],
    },
    TypeKeys {
        types: &["orifice_plate"],
        specs: &[
            ("orificeDiameter", Later(6)), // m
            ("pipeDiameter", Later(6)),    // m
            ("liquidViscosity", Later(6)), // Pa s
            ("gasViscosity", Later(6)),    // Pa s
            ("surfaceTension", Later(6)),  // N/m
        ],
        refs: &[("taps", Later(6))], // "flange" (default), "corner", "radius"
    },
    TypeKeys {
        types: &["recycle"],
        specs: &[("maximumIterations", Later(6)), ("tolerance", Later(6))],
        refs: &[("method", Later(6))],
    },
    TypeKeys {
        types: &["set"],
        specs: &[("multiplier", Later(6)), ("offset", Later(6))],
        refs: &[
            ("targetObject", Later(6)),
            ("sourceObject", Later(6)),
            ("variable", Later(6)),
        ],
    },
    TypeKeys {
        types: &["adjust", "controller"],
        specs: &[
            ("target", Later(6)),
            ("tolerance", Later(6)),
            ("minimum", Later(6)),
            ("maximum", Later(6)),
        ],
        refs: &[
            ("manipulatedObject", Later(6)),
            ("manipulatedSpec", Later(6)),
            ("controlledObject", Later(6)),
            ("controlledProperty", Later(6)),
            ("steadyState", Later(6)), // controller: "off"
        ],
    },
];

/// The keys of a type; `None` for one whose keys are not listed (columns, reactors, relief and solids: the object is refused or left
/// out with its reason, and a list of its keys would add nothing).
pub(crate) fn of_type(kind: &str) -> Option<&'static TypeKeys> {
    TYPES.iter().find(|t| t.types.contains(&kind))
}

/// How a key of a list is used; `None` when the list does not have it.
pub(crate) fn used(list: &[(&str, Used)], key: &str) -> Option<Used> {
    list.iter()
        .find(|(k, _)| {
            if k.ends_with(':') {
                key.starts_with(k) && key.len() > k.len()
            } else {
                *k == key
            }
        })
        .map(|(_, u)| *u)
}

/// Fields of a flowsheet the app keeps for itself.
pub(crate) const FLOWSHEET_APP_ONLY: &[&str] = &[
    "sizingCriteria",
    "documentInfo",
    "solverActive",
    "caseStudies",
    "safety",
    "tables",
    "dynamics",
    "spreadsheet",
    "watch",
    "scenarios",
    "subflowsheets",
];

/// Fields of an object the app keeps for itself.
pub(crate) const OBJECT_APP_ONLY: &[&str] = &["x", "y", "sheet", "sizing", "equipmentSizing", "parent"];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn every_type_and_key_once() {
        let mut types: Vec<&str> = TYPES.iter().flat_map(|t| t.types.iter().copied()).collect();
        let n = types.len();
        types.sort_unstable();
        types.dedup();
        assert_eq!(types.len(), n);
        for t in TYPES {
            for list in [t.specs, t.refs] {
                let mut k: Vec<&str> = list.iter().map(|x| x.0).collect();
                let n = k.len();
                k.sort_unstable();
                k.dedup();
                assert_eq!(k.len(), n, "{:?}", t.types);
            }
        }
    }

    #[test]
    fn a_prefix_needs_a_name_after_it() {
        let s = of_type("component_splitter").map(|t| t.specs).unwrap_or_default();
        assert_eq!(used(s, "split:Methane"), Some(Later(6)));
        assert_eq!(used(s, "split:"), None);
        assert_eq!(used(s, "splitMethane"), None);
    }
}
