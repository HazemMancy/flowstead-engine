//! The unit table, in the order of the Flowstead app's `Units.kt` (the owner's code; DECISIONS D15), with the SI
//! units "J/kg.K" and "cp:J/kg.K" added (the app names them as SI units but does not define them).

use crate::{Quantity as Q, UnitDef};

/// Exact conversion constants (international definitions).
pub mod conv {
    /// International avoirdupois pound, kg (exact).
    pub const LB_KG: f64 = 0.45359237;
    /// International foot, m (exact).
    pub const FT_M: f64 = 0.3048;
    /// Inch, m (exact).
    pub const IN_M: f64 = 0.0254;
    /// Cubic foot, m3.
    pub const FT3_M3: f64 = FT_M * FT_M * FT_M;
    /// Pound-force per square inch, Pa (lbf from the standard gravity 9.80665 m/s2).
    pub const PSI_PA: f64 = 6_894.757_293_168_361;
    /// Bar, Pa (exact).
    pub const BAR_PA: f64 = 100_000.0;
    /// International Table British thermal unit, J (exact).
    pub const BTU_IT_J: f64 = 1_055.055_852_62;
    /// Hour, s.
    pub const HOUR_S: f64 = 3_600.0;
    /// Day, s.
    pub const DAY_S: f64 = 86_400.0;
    /// US liquid gallon, m3 (exact).
    pub const US_GAL_M3: f64 = 3.785_411_784e-3;
    /// Oil barrel (42 US gallons), m3 (exact).
    pub const BBL_M3: f64 = 42.0 * US_GAL_M3;
    /// Mechanical horsepower (550 ft lbf/s), W.
    pub const HP_W: f64 = 745.699_871_582_270_2;
    /// International Table calorie, J (exact).
    pub const CAL_IT_J: f64 = 4.1868;
}

/// Standard reference conditions.
pub mod standard {
    use super::conv;

    /// Default atmospheric pressure for gauge units, Pa.
    pub const DEFAULT_P_ATM: f64 = 101_325.0;
    /// Metric standard conditions, 15 C and 101.325 kPa (ISO 13443).
    pub const METRIC_T: f64 = 288.15;
    pub const METRIC_P: f64 = 101_325.0;
    /// US field standard conditions, 60 F and 14.696 psia.
    pub const FIELD_T: f64 = (60.0 + 459.67) * 5.0 / 9.0;
    pub const FIELD_P: f64 = 14.696 * conv::PSI_PA;
    /// Ideal-gas molar volumes at those conditions, m3/mol (gas constant CODATA 2018).
    pub const METRIC_MOLAR_VOLUME: f64 = fs_numerics::consts::R * METRIC_T / METRIC_P;
    pub const FIELD_MOLAR_VOLUME: f64 = fs_numerics::consts::R * FIELD_T / FIELD_P;
}

const fn u(quantity: Q, id: &'static str, symbol: &'static str, factor: f64, offset: f64, gauge: bool) -> UnitDef {
    UnitDef {
        id,
        symbol,
        quantity,
        factor,
        offset,
        gauge,
    }
}

pub(crate) static UNITS: [UnitDef; 91] = [
    u(Q::Temperature, "K", "K", 1.0, 0.0, false),
    u(Q::Temperature, "C", "°C", 1.0, 273.15, false),
    u(Q::Temperature, "F", "°F", 5.0 / 9.0, 459.67 * 5.0 / 9.0, false),
    u(Q::Temperature, "R", "°R", 5.0 / 9.0, 0.0, false),
    u(Q::TemperatureDifference, "dK", "K", 1.0, 0.0, false),
    u(Q::TemperatureDifference, "dC", "°C", 1.0, 0.0, false),
    u(Q::TemperatureDifference, "dF", "°F", 5.0 / 9.0, 0.0, false),
    u(Q::Pressure, "Pa", "Pa", 1.0, 0.0, false),
    u(Q::Pressure, "kPa", "kPa", 1e3, 0.0, false),
    u(Q::Pressure, "kPag", "kPag", 1e3, 0.0, true),
    u(Q::Pressure, "MPa", "MPa", 1e6, 0.0, false),
    u(Q::Pressure, "bara", "bara", conv::BAR_PA, 0.0, false),
    u(Q::Pressure, "barg", "barg", conv::BAR_PA, 0.0, true),
    u(Q::Pressure, "psia", "psia", conv::PSI_PA, 0.0, false),
    u(Q::Pressure, "psig", "psig", conv::PSI_PA, 0.0, true),
    u(Q::PressureDifference, "dPa", "Pa", 1.0, 0.0, false),
    u(Q::PressureDifference, "dkPa", "kPa", 1e3, 0.0, false),
    u(Q::PressureDifference, "dbar", "bar", conv::BAR_PA, 0.0, false),
    u(Q::PressureDifference, "dpsi", "psi", conv::PSI_PA, 0.0, false),
    u(Q::MolarFlow, "mol/s", "mol/s", 1.0, 0.0, false),
    u(Q::MolarFlow, "kgmol/h", "kgmol/h", 1e3 / conv::HOUR_S, 0.0, false),
    u(
        Q::MolarFlow,
        "lbmol/h",
        "lbmol/h",
        conv::LB_KG * 1e3 / conv::HOUR_S,
        0.0,
        false,
    ),
    u(
        Q::MolarFlow,
        "Sm3/h",
        "Sm³/h",
        1.0 / (standard::METRIC_MOLAR_VOLUME * conv::HOUR_S),
        0.0,
        false,
    ),
    u(
        Q::MolarFlow,
        "Sm3/d",
        "Sm³/d",
        1.0 / (standard::METRIC_MOLAR_VOLUME * conv::DAY_S),
        0.0,
        false,
    ),
    u(
        Q::MolarFlow,
        "MMSCFD",
        "MMSCFD",
        1e6 * conv::FT3_M3 / (standard::FIELD_MOLAR_VOLUME * conv::DAY_S),
        0.0,
        false,
    ),
    u(Q::MassFlow, "kg/s", "kg/s", 1.0, 0.0, false),
    u(Q::MassFlow, "kg/h", "kg/h", 1.0 / conv::HOUR_S, 0.0, false),
    u(Q::MassFlow, "t/d", "t/d", 1e3 / conv::DAY_S, 0.0, false),
    u(Q::MassFlow, "lb/h", "lb/h", conv::LB_KG / conv::HOUR_S, 0.0, false),
    u(Q::VolumeFlow, "m3/s", "m³/s", 1.0, 0.0, false),
    u(Q::VolumeFlow, "m3/h", "m³/h", 1.0 / conv::HOUR_S, 0.0, false),
    u(Q::VolumeFlow, "bbl/d", "bbl/d", conv::BBL_M3 / conv::DAY_S, 0.0, false),
    u(Q::VolumeFlow, "USGPM", "USGPM", conv::US_GAL_M3 / 60.0, 0.0, false),
    u(Q::Power, "W", "W", 1.0, 0.0, false),
    u(Q::Power, "kW", "kW", 1e3, 0.0, false),
    u(Q::Power, "MW", "MW", 1e6, 0.0, false),
    u(Q::Power, "Btu/h", "Btu/h", conv::BTU_IT_J / conv::HOUR_S, 0.0, false),
    u(
        Q::Power,
        "MMBtu/h",
        "MMBtu/h",
        1e6 * conv::BTU_IT_J / conv::HOUR_S,
        0.0,
        false,
    ),
    u(Q::Power, "hp", "hp", conv::HP_W, 0.0, false),
    u(Q::MassEnthalpy, "J/kg", "J/kg", 1.0, 0.0, false),
    u(Q::MassEnthalpy, "kJ/kg", "kJ/kg", 1e3, 0.0, false),
    u(
        Q::MassEnthalpy,
        "Btu/lb",
        "Btu/lb",
        conv::BTU_IT_J / conv::LB_KG,
        0.0,
        false,
    ),
    u(Q::MolarEnthalpy, "J/mol", "J/mol", 1.0, 0.0, false),
    u(Q::MolarEnthalpy, "kJ/kgmol", "kJ/kgmol", 1.0, 0.0, false),
    u(
        Q::MolarEnthalpy,
        "Btu/lbmol",
        "Btu/lbmol",
        conv::BTU_IT_J / (conv::LB_KG * 1e3),
        0.0,
        false,
    ),
    u(Q::MassEntropy, "J/kg.K", "J/kg·K", 1.0, 0.0, false),
    u(Q::MassEntropy, "kJ/kg.K", "kJ/kg·K", 1e3, 0.0, false),
    u(
        Q::MassEntropy,
        "Btu/lb.F",
        "Btu/lb·°F",
        conv::CAL_IT_J * 1e3,
        0.0,
        false,
    ),
    u(Q::MassHeatCapacity, "cp:J/kg.K", "J/kg·K", 1.0, 0.0, false),
    u(Q::MassHeatCapacity, "cp:kJ/kg.K", "kJ/kg·K", 1e3, 0.0, false),
    u(
        Q::MassHeatCapacity,
        "cp:Btu/lb.F",
        "Btu/lb·°F",
        conv::CAL_IT_J * 1e3,
        0.0,
        false,
    ),
    u(Q::Density, "kg/m3", "kg/m³", 1.0, 0.0, false),
    u(Q::Density, "lb/ft3", "lb/ft³", conv::LB_KG / conv::FT3_M3, 0.0, false),
    u(Q::MolecularWeight, "kg/kmol", "kg/kmol", 1.0, 0.0, false),
    u(Q::Viscosity, "Pa.s", "Pa·s", 1.0, 0.0, false),
    u(Q::Viscosity, "cP", "cP", 1e-3, 0.0, false),
    u(Q::ThermalConductivity, "W/m.K", "W/m·K", 1.0, 0.0, false),
    u(
        Q::ThermalConductivity,
        "Btu/h.ft.F",
        "Btu/h·ft·°F",
        conv::BTU_IT_J / (conv::HOUR_S * conv::FT_M * 5.0 / 9.0),
        0.0,
        false,
    ),
    u(Q::KinematicViscosity, "m2/s", "m²/s", 1.0, 0.0, false),
    u(Q::KinematicViscosity, "cSt", "cSt", 1e-6, 0.0, false),
    u(Q::SurfaceTension, "N/m", "N/m", 1.0, 0.0, false),
    u(Q::SurfaceTension, "mN/m", "mN/m", 1e-3, 0.0, false),
    u(Q::SurfaceTension, "dyne/cm", "dyne/cm", 1e-3, 0.0, false),
    u(Q::Fraction, "frac", "", 1.0, 0.0, false),
    u(Q::Fraction, "%", "%", 0.01, 0.0, false),
    u(Q::Ratio, "ratio", "", 1.0, 0.0, false),
    u(Q::Count, "count", "", 1.0, 0.0, false),
    u(Q::Length, "m", "m", 1.0, 0.0, false),
    u(Q::Length, "mm", "mm", 1e-3, 0.0, false),
    u(Q::Length, "ft", "ft", conv::FT_M, 0.0, false),
    u(Q::Length, "in", "in", conv::IN_M, 0.0, false),
    u(Q::Length, "km", "km", 1000.0, 0.0, false),
    u(Q::Length, "mi", "mile", 1609.344, 0.0, false),
    u(Q::Volume, "m3", "m³", 1.0, 0.0, false),
    u(Q::Volume, "ft3", "ft³", conv::FT3_M3, 0.0, false),
    u(Q::Volume, "bbl", "bbl", conv::BBL_M3, 0.0, false),
    u(Q::Volume, "USgal", "US gal", conv::US_GAL_M3, 0.0, false),
    u(Q::Time, "s", "s", 1.0, 0.0, false),
    u(Q::Time, "min", "min", 60.0, 0.0, false),
    u(Q::Time, "h", "h", conv::HOUR_S, 0.0, false),
    u(Q::HeatTransferCoefficient, "W/m2.K", "W/m²·K", 1.0, 0.0, false),
    u(
        Q::HeatTransferCoefficient,
        "Btu/h.ft2.F",
        "Btu/h·ft²·°F",
        conv::BTU_IT_J / (conv::HOUR_S * conv::FT_M * conv::FT_M * 5.0 / 9.0),
        0.0,
        false,
    ),
    u(Q::Velocity, "m/s", "m/s", 1.0, 0.0, false),
    u(Q::Velocity, "ft/s", "ft/s", conv::FT_M, 0.0, false),
    u(Q::PressureGradient, "Pa/m", "Pa/m", 1.0, 0.0, false),
    u(Q::PressureGradient, "kPa/100m", "kPa/100 m", 10.0, 0.0, false),
    u(Q::PressureGradient, "kPa/km", "kPa/km", 1.0, 0.0, false),
    u(
        Q::PressureGradient,
        "bar/km",
        "bar/km",
        conv::BAR_PA / 1000.0,
        0.0,
        false,
    ),
    u(
        Q::PressureGradient,
        "psi/100ft",
        "psi/100 ft",
        conv::PSI_PA / (100.0 * conv::FT_M),
        0.0,
        false,
    ),
    u(Q::MomentumFlux, "kg/m.s2", "kg/m·s²", 1.0, 0.0, false),
    u(
        Q::MomentumFlux,
        "lb/ft.s2",
        "lb/ft·s²",
        conv::LB_KG / conv::FT_M,
        0.0,
        false,
    ),
];
