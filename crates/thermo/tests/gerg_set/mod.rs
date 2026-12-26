//! Shared by the GERG-2008 tests (D184).
#![allow(
    dead_code,
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    reason = "test file, used in parts"
)]

use fs_components::{ComponentSet, Database};
use fs_thermo::gerg::GergEos;
use fs_thermo::{CubicEos, EosFamily, HydrocarbonKij, database_kij};

/// The compounds in the order of Table A5.
pub const NAMES: [&str; 21] = [
    "Methane",
    "Nitrogen",
    "Carbon dioxide",
    "Ethane",
    "Propane",
    "N-butane",
    "Isobutane",
    "N-pentane",
    "Isopentane",
    "N-hexane",
    "N-heptane",
    "N-octane",
    "N-nonane",
    "N-decane",
    "Hydrogen",
    "Oxygen",
    "Carbon monoxide",
    "Water",
    "Hydrogen sulfide",
    "Helium",
    "Argon",
];

pub fn set(names: &[&str]) -> ComponentSet {
    ComponentSet::from_names(Database::builtin(), names).unwrap()
}

pub fn gerg(names: &[&str]) -> GergEos {
    GergEos::from_set(&set(names)).unwrap()
}

/// The engine's Peng-Robinson with its shipped k_ij.
pub fn peng_robinson(names: &[&str]) -> CubicEos {
    let s = set(names);
    let plain = CubicEos::from_set(&s, EosFamily::PengRobinson).unwrap();
    let mut config = plain.config().clone();
    config.kij = database_kij(&s, HydrocarbonKij::default()).unwrap().matrix;
    CubicEos::new((0..plain.len()).map(|i| plain.constants(i)).collect(), config).unwrap()
}

/// A repeatable random sequence in [0, 1) (SplitMix64).
pub struct Random(pub u64);

impl Random {
    pub fn next(&mut self) -> f64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        ((z ^ (z >> 31)) >> 11) as f64 / 9_007_199_254_740_992.0
    }

    pub fn within(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.next()
    }
}
