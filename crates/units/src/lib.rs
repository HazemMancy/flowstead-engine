//! Quantities and unit conversions for Flowstead Engine.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md section 4.2. The table is the one of the Flowstead app
//! (`android/core/.../units/Units.kt`, the owner's code, DECISIONS D15), so the engine and the app convert
//! identically; it is checked against the shared vectors in `reference/flowstead/shared/units/test-vectors.json`
//! (VALIDATION V001). Units live at the edges only: every engine calculation is in SI.
//!
//! Every unit is affine in its SI base: `si = value * factor + offset (+ p_atm for gauge pressures)`.

mod table;

pub use table::{conv, standard};

use core::fmt;

/// Physical quantities. The SI unit of each is [`Quantity::si_unit`].
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub enum Quantity {
    Temperature,
    TemperatureDifference,
    Pressure,
    PressureDifference,
    MolarFlow,
    MassFlow,
    VolumeFlow,
    Power,
    MassEnthalpy,
    MolarEnthalpy,
    MassEntropy,
    MassHeatCapacity,
    Density,
    MolecularWeight,
    Viscosity,
    Fraction,
    /// Dimensionless ratio that can exceed 1 (e.g. a compressor pressure ratio).
    Ratio,
    /// Whole numbers such as iteration counts.
    Count,
    Length,
    HeatTransferCoefficient,
    Volume,
    Time,
    Velocity,
    /// Pressure change per length of pipe.
    PressureGradient,
    /// rho v^2, used in line sizing (kg/(m s^2), numerically Pa).
    MomentumFlux,
    ThermalConductivity,
    KinematicViscosity,
    SurfaceTension,
}

impl Quantity {
    /// Every quantity, in declaration order.
    pub const ALL: [Quantity; 28] = [
        Self::Temperature,
        Self::TemperatureDifference,
        Self::Pressure,
        Self::PressureDifference,
        Self::MolarFlow,
        Self::MassFlow,
        Self::VolumeFlow,
        Self::Power,
        Self::MassEnthalpy,
        Self::MolarEnthalpy,
        Self::MassEntropy,
        Self::MassHeatCapacity,
        Self::Density,
        Self::MolecularWeight,
        Self::Viscosity,
        Self::Fraction,
        Self::Ratio,
        Self::Count,
        Self::Length,
        Self::HeatTransferCoefficient,
        Self::Volume,
        Self::Time,
        Self::Velocity,
        Self::PressureGradient,
        Self::MomentumFlux,
        Self::ThermalConductivity,
        Self::KinematicViscosity,
        Self::SurfaceTension,
    ];

    /// Id of the SI unit (factor 1, no offset). Molecular weight is carried in kg/kmol, as on the wire.
    pub fn si_unit(self) -> &'static str {
        match self {
            Self::Temperature => "K",
            Self::TemperatureDifference => "dK",
            Self::Pressure => "Pa",
            Self::PressureDifference => "dPa",
            Self::MolarFlow => "mol/s",
            Self::MassFlow => "kg/s",
            Self::VolumeFlow => "m3/s",
            Self::Power => "W",
            Self::MassEnthalpy => "J/kg",
            Self::MolarEnthalpy => "J/mol",
            Self::MassEntropy => "J/kg.K",
            Self::MassHeatCapacity => "cp:J/kg.K",
            Self::Density => "kg/m3",
            Self::MolecularWeight => "kg/kmol",
            Self::Viscosity => "Pa.s",
            Self::Fraction => "frac",
            Self::Ratio => "ratio",
            Self::Count => "count",
            Self::Length => "m",
            Self::HeatTransferCoefficient => "W/m2.K",
            Self::Volume => "m3",
            Self::Time => "s",
            Self::Velocity => "m/s",
            Self::PressureGradient => "Pa/m",
            Self::MomentumFlux => "kg/m.s2",
            Self::ThermalConductivity => "W/m.K",
            Self::KinematicViscosity => "m2/s",
            Self::SurfaceTension => "N/m",
        }
    }

    /// The quantity's name as the wire format and the test vectors spell it ("Temperature", ...).
    pub fn name(self) -> &'static str {
        match self {
            Self::Temperature => "Temperature",
            Self::TemperatureDifference => "TemperatureDifference",
            Self::Pressure => "Pressure",
            Self::PressureDifference => "PressureDifference",
            Self::MolarFlow => "MolarFlow",
            Self::MassFlow => "MassFlow",
            Self::VolumeFlow => "VolumeFlow",
            Self::Power => "Power",
            Self::MassEnthalpy => "MassEnthalpy",
            Self::MolarEnthalpy => "MolarEnthalpy",
            Self::MassEntropy => "MassEntropy",
            Self::MassHeatCapacity => "MassHeatCapacity",
            Self::Density => "Density",
            Self::MolecularWeight => "MolecularWeight",
            Self::Viscosity => "Viscosity",
            Self::Fraction => "Fraction",
            Self::Ratio => "Ratio",
            Self::Count => "Count",
            Self::Length => "Length",
            Self::HeatTransferCoefficient => "HeatTransferCoefficient",
            Self::Volume => "Volume",
            Self::Time => "Time",
            Self::Velocity => "Velocity",
            Self::PressureGradient => "PressureGradient",
            Self::MomentumFlux => "MomentumFlux",
            Self::ThermalConductivity => "ThermalConductivity",
            Self::KinematicViscosity => "KinematicViscosity",
            Self::SurfaceTension => "SurfaceTension",
        }
    }

    /// Inverse of [`Quantity::name`].
    pub fn from_name(name: &str) -> Option<Self> {
        Self::ALL.iter().copied().find(|q| q.name() == name)
    }
}

/// One display unit.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct UnitDef {
    /// Stable id: what is stored and sent on the wire.
    pub id: &'static str,
    /// What a user sees.
    pub symbol: &'static str,
    pub quantity: Quantity,
    pub factor: f64,
    pub offset: f64,
    /// Gauge pressure: the atmospheric pressure is added to the offset.
    pub gauge: bool,
}

/// Why a conversion was refused.
#[derive(Debug, Clone, PartialEq)]
pub enum UnitError {
    /// No unit with this id.
    UnknownUnit { unit: String },
    /// The unit exists but measures another quantity.
    WrongQuantity {
        unit: String,
        expected: Quantity,
        found: Quantity,
    },
    /// The value is NaN or infinite.
    NonFinite { unit: String },
    /// Gauge pressure with an atmospheric pressure that is not a positive finite number.
    InvalidAtmosphericPressure { p_atm: f64 },
}

impl fmt::Display for UnitError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownUnit { unit } => write!(f, "unknown unit '{unit}'"),
            Self::WrongQuantity { unit, expected, found } => {
                write!(f, "unit '{unit}' measures {}, not {}", found.name(), expected.name())
            }
            Self::NonFinite { unit } => write!(f, "value in '{unit}' is not a finite number"),
            Self::InvalidAtmosphericPressure { p_atm } => {
                write!(f, "atmospheric pressure must be positive, was {p_atm} Pa")
            }
        }
    }
}

impl std::error::Error for UnitError {}

/// Default atmospheric pressure for gauge units, Pa (the Flowstead flowsheet default).
pub const DEFAULT_P_ATM: f64 = standard::DEFAULT_P_ATM;

/// The unit with this id.
pub fn unit(id: &str) -> Option<&'static UnitDef> {
    table::UNITS.iter().find(|u| u.id == id)
}

/// Every unit of a quantity, in the app's order (the SI unit is among them).
pub fn units_of(quantity: Quantity) -> &'static [UnitDef] {
    let all = &table::UNITS[..];
    let start = all.iter().position(|u| u.quantity == quantity).unwrap_or(all.len());
    let len = all[start..].iter().take_while(|u| u.quantity == quantity).count();
    &all[start..start + len]
}

/// Every unit.
pub fn all_units() -> &'static [UnitDef] {
    &table::UNITS
}

fn lookup(quantity: Quantity, id: &str) -> Result<&'static UnitDef, UnitError> {
    let u = unit(id).ok_or_else(|| UnitError::UnknownUnit { unit: id.to_owned() })?;
    if u.quantity != quantity {
        return Err(UnitError::WrongQuantity {
            unit: id.to_owned(),
            expected: quantity,
            found: u.quantity,
        });
    }
    Ok(u)
}

fn offset(u: &UnitDef, p_atm: f64) -> Result<f64, UnitError> {
    if u.gauge {
        if !(p_atm.is_finite() && p_atm > 0.0) {
            return Err(UnitError::InvalidAtmosphericPressure { p_atm });
        }
        Ok(u.offset + p_atm)
    } else {
        Ok(u.offset)
    }
}

/// `value` in `unit` -> SI. `p_atm` (Pa) is used only by gauge pressure units.
pub fn to_si(quantity: Quantity, unit: &str, value: f64, p_atm: f64) -> Result<f64, UnitError> {
    let u = lookup(quantity, unit)?;
    if !value.is_finite() {
        return Err(UnitError::NonFinite { unit: unit.to_owned() });
    }
    Ok(value * u.factor + offset(u, p_atm)?)
}

/// SI -> value in `unit`. `p_atm` (Pa) is used only by gauge pressure units.
pub fn from_si(quantity: Quantity, unit: &str, si: f64, p_atm: f64) -> Result<f64, UnitError> {
    let u = lookup(quantity, unit)?;
    if !si.is_finite() {
        return Err(UnitError::NonFinite { unit: unit.to_owned() });
    }
    Ok((si - offset(u, p_atm)?) / u.factor)
}

#[cfg(test)]
#[allow(clippy::float_cmp, reason = "tests compare exact values on purpose")]
mod tests {
    use super::*;

    #[test]
    fn every_quantity_has_its_si_unit() {
        for q in Quantity::ALL {
            let u = unit(q.si_unit()).unwrap_or_else(|| panic!("{} has no unit {}", q.name(), q.si_unit()));
            assert_eq!(u.quantity, q, "{}", q.name());
            assert_eq!((u.factor, u.offset, u.gauge), (1.0, 0.0, false), "{}", u.id);
            assert_eq!(Quantity::from_name(q.name()), Some(q));
        }
    }

    #[test]
    fn ids_unique_and_quantities_contiguous() {
        let all = all_units();
        for (i, a) in all.iter().enumerate() {
            assert!(all[i + 1..].iter().all(|b| b.id != a.id), "duplicate id {}", a.id);
            assert!(
                a.factor.is_finite() && a.factor > 0.0 && a.offset.is_finite(),
                "{}",
                a.id
            );
        }
        let total: usize = Quantity::ALL.iter().map(|q| units_of(*q).len()).sum();
        assert_eq!(
            total,
            all.len(),
            "units of one quantity must be contiguous in the table"
        );
    }

    #[test]
    fn round_trip_every_unit() {
        for u in all_units() {
            for v in [-40.0, 0.0, 1.0, 123.456, 1e6] {
                let si = to_si(u.quantity, u.id, v, 95_000.0).unwrap();
                let back = from_si(u.quantity, u.id, si, 95_000.0).unwrap();
                assert!(
                    (back - v).abs() <= 1e-12 * v.abs().max(1.0),
                    "{}: {v} -> {si} -> {back}",
                    u.id
                );
            }
        }
    }

    #[test]
    fn errors() {
        assert!(matches!(
            to_si(Quantity::Pressure, "furlong", 1.0, DEFAULT_P_ATM),
            Err(UnitError::UnknownUnit { .. })
        ));
        assert!(matches!(
            to_si(Quantity::Pressure, "C", 1.0, DEFAULT_P_ATM),
            Err(UnitError::WrongQuantity {
                found: Quantity::Temperature,
                ..
            })
        ));
        assert!(matches!(
            to_si(Quantity::Pressure, "bara", f64::NAN, DEFAULT_P_ATM),
            Err(UnitError::NonFinite { .. })
        ));
        assert!(matches!(
            to_si(Quantity::Pressure, "barg", 1.0, 0.0),
            Err(UnitError::InvalidAtmosphericPressure { .. })
        ));
        // An absolute unit ignores the atmospheric pressure, even an invalid one.
        assert_eq!(to_si(Quantity::Pressure, "bara", 1.0, f64::NAN).unwrap(), 1e5);
    }

    #[test]
    fn exact_definitions() {
        // Definitions that are exact by international agreement.
        assert_eq!(to_si(Quantity::Temperature, "F", 32.0, DEFAULT_P_ATM).unwrap(), 273.15);
        assert_eq!(to_si(Quantity::Length, "ft", 1.0, DEFAULT_P_ATM).unwrap(), 0.3048);
        assert_eq!(
            to_si(Quantity::Volume, "bbl", 1.0, DEFAULT_P_ATM).unwrap(),
            0.158_987_294_928
        );
        assert_eq!(
            to_si(Quantity::MassEntropy, "Btu/lb.F", 1.0, DEFAULT_P_ATM).unwrap(),
            4186.8
        );
    }

    #[test]
    fn standard_volumes() {
        // 1 kgmol/h of ideal gas at 15 C, 101.325 kPa is R * 288.15 / 101325 * 1000 m3/h = 23.6449... Sm3/h.
        let si = to_si(Quantity::MolarFlow, "kgmol/h", 1.0, DEFAULT_P_ATM).unwrap();
        let sm3h = from_si(Quantity::MolarFlow, "Sm3/h", si, DEFAULT_P_ATM).unwrap();
        assert!((sm3h - 8.314_462_618 * 288.15 / 101_325.0 * 1000.0).abs() < 1e-12);
    }

    #[derive(serde::Deserialize)]
    struct Vectors {
        #[serde(rename = "relativeTolerance")]
        relative_tolerance: f64,
        vectors: Vec<Vector>,
    }

    #[derive(serde::Deserialize)]
    struct Vector {
        quantity: String,
        unit: String,
        value: f64,
        si: f64,
        #[serde(rename = "patmPa")]
        patm_pa: Option<f64>,
    }

    /// VALIDATION V001: every vector of Flowstead's shared file, both directions, at the file's own tolerance.
    #[test]
    fn v001_flowstead_vectors() {
        let text = include_str!("../../../reference/flowstead/shared/units/test-vectors.json");
        let file: Vectors = serde_json::from_str(text).unwrap();
        let tol = file.relative_tolerance;
        assert_eq!(tol, 1e-9);
        assert_eq!(file.vectors.len(), 85);
        let close =
            |a: f64, b: f64| (a - b).abs() <= tol * b.abs().max(f64::MIN_POSITIVE) || (b == 0.0 && a.abs() < 1e-12);
        for v in &file.vectors {
            let q = Quantity::from_name(&v.quantity).unwrap_or_else(|| panic!("unknown quantity {}", v.quantity));
            let p_atm = v.patm_pa.unwrap_or(DEFAULT_P_ATM);
            let si = to_si(q, &v.unit, v.value, p_atm).unwrap_or_else(|e| panic!("{} {}: {e}", v.quantity, v.unit));
            assert!(
                close(si, v.si),
                "{} {} {}: to_si {si} vs {}",
                v.quantity,
                v.unit,
                v.value,
                v.si
            );
            let back = from_si(q, &v.unit, v.si, p_atm).unwrap();
            assert!(
                close(back, v.value),
                "{} {} {}: from_si {back} vs {}",
                v.quantity,
                v.unit,
                v.si,
                v.value
            );
        }
    }
}
