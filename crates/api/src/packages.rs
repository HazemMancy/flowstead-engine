//! The property packages by the names a request may give them (ARCHITECTURE 6). A new package is one entry here and its builder.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use fs_thermo::EosFamily;

/// What a package is built from.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Package {
    Cubic(EosFamily),
    /// IAPWS-IF97, pure water (D125).
    SteamTables,
}

struct Entry {
    package: Package,
    /// As the refusal lists it.
    label: &'static str,
    /// Lower case; compared without regard to case. The first is the app's.
    names: &'static [&'static str],
}

const PACKAGES: &[Entry] = &[
    Entry {
        package: Package::Cubic(EosFamily::PengRobinson),
        label: "Peng-Robinson",
        names: &["peng-robinson (pr)", "peng-robinson", "pr"],
    },
    Entry {
        package: Package::Cubic(EosFamily::PengRobinson78),
        label: "PR78",
        names: &["peng-robinson 1978 (pr78)", "pr78"],
    },
    Entry {
        package: Package::Cubic(EosFamily::Srk),
        label: "SRK",
        names: &["soave-redlich-kwong (srk)", "soave-redlich-kwong", "srk"],
    },
    Entry {
        package: Package::SteamTables,
        label: "Steam Tables (IAPWS-IF97)",
        names: &["steam tables (iapws-if97)", "iapws-if97", "if97"],
    },
];

/// The package of a name, or why there is none.
pub(crate) fn find(name: Option<&str>) -> Result<Package, String> {
    let given = name.unwrap_or("").trim();
    if given.is_empty() {
        return Err("no property package given".into());
    }
    let key = given.to_ascii_lowercase();
    PACKAGES
        .iter()
        .find(|e| e.names.contains(&key.as_str()))
        .map(|e| e.package)
        .ok_or_else(|| {
            let labels: Vec<&str> = PACKAGES.iter().map(|e| e.label).collect();
            let (last, first) = labels.split_last().unwrap_or((&"", &[]));
            format!(
                "property package '{}' is not available in this engine ({} and {last} are)",
                name.unwrap_or(""),
                first.join(", ")
            )
        })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_are_unique_and_found() {
        let all: Vec<&str> = PACKAGES.iter().flat_map(|e| e.names.iter().copied()).collect();
        for (i, n) in all.iter().enumerate() {
            assert!(!all[..i].contains(n), "{n}");
            assert_eq!(*n, n.to_ascii_lowercase());
            assert!(find(Some(&n.to_ascii_uppercase())).is_ok());
        }
        assert_eq!(
            find(Some("NRTL")).unwrap_err(),
            "property package 'NRTL' is not available in this engine (Peng-Robinson, PR78, SRK and Steam Tables \
             (IAPWS-IF97) are)"
        );
        assert_eq!(find(None).unwrap_err(), "no property package given");
    }
}
