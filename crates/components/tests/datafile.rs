//! The data rules of crates/components/build/datafile.rs, on fixtures (STATUS M1-4: "build fails on a value
//! without a source"). Each bad fixture must be refused with a message naming the problem.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    reason = "test file: fixture helpers fail the test loudly, and values are compared exactly"
)]

#[path = "../build/datafile.rs"]
#[allow(dead_code)]
mod datafile;

use std::path::PathBuf;

const SOURCES: &str = r#"
[sources.paper-a]
citation = "A. Author, J. Example 1 (2000) 1-2"
kind = "journal"
licence_class = "A"
licence = "cite"
obtained = "the paper"
accessed = "2026-11-13"

[sources.owner-hysys-v15-batch1]
citation = "HYSYS V15 readout, batch 1"
kind = "owner-readout"
licence_class = "owner-exception"
licence = "D26, D27, D31"
obtained = "batch1-filled.csv"
accessed = "2026-11-13"
"#;

const METHANE: &str = r#"
name = "Methane"
cas = "74-82-8"
formula = "CH4"
aliases = ["C1"]
family = "paraffin"
molar_mass = { value = 16.0428, unit = "kg/kmol", source = "paper-a", grade = "single source" }
tc = { value = 190.564, unit = "K", source = "paper-a", grade = "single source" }
pc = { value = 4599.2, unit = "kPa", source = "paper-a", grade = "single source" }
omega = { value = 0.01142, unit = "-", source = "paper-a", grade = "single source" }
std_liquid_density = { value = 299.39401, unit = "kg/m3", source = "owner-hysys-v15-batch1", grade = "single source" }
"#;

/// A fresh fixture directory with SOURCES.toml and the given compound files.
fn fixture(name: &str, sources: &str, compounds: &[(&str, &str)]) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fs-components-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(dir.join("compounds")).unwrap();
    std::fs::write(dir.join("SOURCES.toml"), sources).unwrap();
    for (file, text) in compounds {
        std::fs::write(dir.join("compounds").join(file), text).unwrap();
    }
    dir
}

/// Load a fixture that must be refused; return all messages joined.
fn refused(name: &str, sources: &str, compounds: &[(&str, &str)]) -> String {
    match datafile::load(&fixture(name, sources, compounds)) {
        Ok(_) => panic!("fixture '{name}' was accepted but must be refused"),
        Err(p) => p.0.join("\n"),
    }
}

#[test]
fn good_fixture_loads_in_si() {
    let l = datafile::load(&fixture("good", SOURCES, &[("methane.toml", METHANE)])).unwrap();
    assert_eq!(l.compounds.len(), 1);
    assert_eq!(l.compounds[0].si["pc"], 4_599_200.0);
    assert!((l.compounds[0].si["molar_mass"] - 0.016_042_8).abs() < 1e-18);
    let code = datafile::render(&l);
    assert!(code.contains("pub(crate) static COMPOUNDS: [Compound; 1]"));
}

#[test]
fn value_without_a_source_is_refused() {
    let text = METHANE.replace(
        r#"tc = { value = 190.564, unit = "K", source = "paper-a", grade = "single source" }"#,
        r#"tc = { value = 190.564, unit = "K" }"#,
    );
    let m = refused("no-source", SOURCES, &[("methane.toml", &text)]);
    assert!(m.contains("missing field `source`"), "{m}");
}

#[test]
fn unregistered_source_is_refused() {
    let text = METHANE.replace(
        r#"tc = { value = 190.564, unit = "K", source = "paper-a", grade = "single source" }"#,
        r#"tc = { value = 190.564, unit = "K", source = "my-memory", grade = "single source" }"#,
    );
    let m = refused("unregistered", SOURCES, &[("methane.toml", &text)]);
    assert!(m.contains("tc: source 'my-memory' is not in SOURCES.toml"), "{m}");
}

#[test]
fn paid_or_copyleft_source_is_refused() {
    for class in ["C", "D"] {
        let s = SOURCES.replacen(r#"licence_class = "A""#, &format!(r#"licence_class = "{class}""#), 1);
        let m = refused(&format!("class-{class}"), &s, &[("methane.toml", METHANE)]);
        assert!(m.contains(&format!("licence class {class} is not allowed")), "{m}");
    }
    let s = SOURCES.replacen(r#"kind = "journal""#, r#"kind = "standard""#, 1);
    let m = refused("standard", &s, &[("methane.toml", METHANE)]);
    assert!(m.contains("unknown kind 'standard'"), "{m}");
    let s = SOURCES.replacen(r#"licence_class = "A""#, r#"licence_class = "B""#, 1);
    let m = refused("class-b", &s, &[("methane.toml", METHANE)]);
    assert!(m.contains("licence class B needs owner_approved"), "{m}");
}

#[test]
fn owner_readout_only_where_approved() {
    // A critical temperature from the HYSYS readout: not on the D25 list.
    let text = METHANE.replace(
        r#"tc = { value = 190.564, unit = "K", source = "paper-a", grade = "single source" }"#,
        r#"tc = { value = 190.699, unit = "K", source = "owner-hysys-v15-batch1", grade = "single source" }"#,
    );
    let m = refused("owner-tc", SOURCES, &[("methane.toml", &text)]);
    assert!(
        m.contains("tc: the owner-readout source 'owner-hysys-v15-batch1' is not approved for Methane"),
        "{m}"
    );
    // Water's standard density must be computed (D26), not read from HYSYS.
    let water = METHANE
        .replace("Methane", "Water")
        .replace("74-82-8", "7732-18-5")
        .replace(r#"aliases = ["C1"]"#, "aliases = []")
        .replace("paraffin", "water");
    let m = refused("owner-water-density", SOURCES, &[("water.toml", &water)]);
    assert!(m.contains("std_liquid_density: the owner-readout source"), "{m}");
}

#[test]
fn wrong_unit_and_unphysical_values_are_refused() {
    let text = METHANE.replace(r#"unit = "kPa""#, r#"unit = "psi""#);
    let m = refused("unit", SOURCES, &[("methane.toml", &text)]);
    assert!(m.contains("pc: unit 'psi' is not accepted"), "{m}");
    let text =
        format!("{METHANE}tb = {{ value = 200.0, unit = \"K\", source = \"paper-a\", grade = \"single source\" }}\n");
    let m = refused("tb-above-tc", SOURCES, &[("methane.toml", &text)]);
    assert!(m.contains("tb = 200 K must be below tc"), "{m}");
    let text = METHANE.replace(
        r#"value = 16.0428, unit = "kg/kmol""#,
        r#"value = 16.0428, unit = "kg/mol""#,
    );
    let m = refused("molar-mass", SOURCES, &[("methane.toml", &text)]);
    assert!(m.contains("molar mass 16.0428 kg/mol is outside"), "{m}");
}

#[test]
fn typos_and_duplicates_are_refused() {
    let text = METHANE.replace("omega =", "omgea =");
    let m = refused("typo", SOURCES, &[("methane.toml", &text)]);
    assert!(m.contains("unknown field `omgea`"), "{m}");
    let other = METHANE
        .replace(r#"name = "Methane""#, r#"name = "Other""#)
        .replace("74-82-8", "1-1-1");
    let m = refused("duplicate-alias", SOURCES, &[("a.toml", METHANE), ("b.toml", &other)]);
    assert!(m.contains("'C1' is also used by compounds/a.toml"), "{m}");
}

#[test]
fn vapour_pressure_form_and_source_are_checked() {
    let iapws = format!(
        "{SOURCES}\n[sources.iapws-if97]\ncitation = \"IAPWS R7-97(2012)\"\nkind = \"release\"\nlicence_class = \"A\"\n\
         licence = \"cite\"\nobtained = \"the release\"\naccessed = \"2026-11-13\"\n"
    );
    let good = format!(
        "{METHANE}\n[vapour_pressure]\nform = \"iapws-if97-region4\"\nsource = \"iapws-if97\"\ngrade = \"single source\"\n"
    );
    datafile::load(&fixture("vp-good", &iapws, &[("methane.toml", &good)])).unwrap();
    let m = refused(
        "vp-form",
        &iapws,
        &[("methane.toml", &good.replace("region4", "region9"))],
    );
    assert!(m.contains("vapour_pressure: unknown form 'iapws-if97-region9'"), "{m}");
    let wrong = good.replace(r#"source = "iapws-if97""#, r#"source = "paper-a""#);
    let m = refused("vp-source", &iapws, &[("methane.toml", &wrong)]);
    assert!(m.contains("must cite source 'iapws-if97'"), "{m}");
    let m = refused("vp-missing", SOURCES, &[("methane.toml", &good)]);
    assert!(
        m.contains("vapour_pressure: source 'iapws-if97' is not in SOURCES.toml"),
        "{m}"
    );
}

#[test]
fn every_value_needs_a_grade_of_the_three() {
    // No grade at all.
    let text = METHANE.replace(
        r#"tc = { value = 190.564, unit = "K", source = "paper-a", grade = "single source" }"#,
        r#"tc = { value = 190.564, unit = "K", source = "paper-a" }"#,
    );
    let m = refused("no-grade", SOURCES, &[("methane.toml", &text)]);
    assert!(m.contains("missing field `grade`"), "{m}");
    // A grade that is not one of D37's.
    let text = METHANE.replacen(r#"grade = "single source""#, r#"grade = "checked""#, 1);
    let m = refused("bad-grade", SOURCES, &[("methane.toml", &text)]);
    assert!(
        m.contains("molar_mass: grade 'checked' is not one of verified, single source, estimated"),
        "{m}"
    );
    // "estimated" must name its method.
    let text = METHANE.replacen(r#"grade = "single source""#, r#"grade = "estimated""#, 1);
    let m = refused("estimated-no-method", SOURCES, &[("methane.toml", &text)]);
    assert!(
        m.contains("molar_mass: grade 'estimated' needs a note that names the method"),
        "{m}"
    );
    let text = METHANE.replacen(
        r#"grade = "single source" }"#,
        r#"grade = "estimated", note = "Joback and Reid (1987)" }"#,
        1,
    );
    let l = datafile::load(&fixture("estimated", SOURCES, &[("methane.toml", &text)])).unwrap();
    let code = datafile::render(&l);
    assert!(code.contains("grade: Grade::Estimated"), "{code}");
    assert!(code.contains("grade: Grade::SingleSource"), "{code}");
    // The owner's readout is one readout: never "verified".
    let text = METHANE.replace(
        r#"source = "owner-hysys-v15-batch1", grade = "single source" }"#,
        r#"source = "owner-hysys-v15-batch1", grade = "verified" }"#,
    );
    let m = refused("owner-verified", SOURCES, &[("methane.toml", &text)]);
    assert!(
        m.contains("std_liquid_density: an owner-readout value cannot be graded 'verified'"),
        "{m}"
    );
    let text = METHANE.replacen(r#"grade = "single source""#, r#"grade = "verified""#, 1);
    let l = datafile::load(&fixture("verified", SOURCES, &[("methane.toml", &text)])).unwrap();
    assert!(datafile::render(&l).contains("grade: Grade::Verified"));
}

#[test]
fn every_problem_is_reported_at_once() {
    let text = METHANE.replace(
        r#"source = "paper-a", grade = "single source" }"#,
        r#"source = "nowhere", grade = "single source" }"#,
    );
    let m = refused("many", SOURCES, &[("methane.toml", &text)]);
    assert_eq!(
        m.lines()
            .filter(|l| l.contains("'nowhere' is not in SOURCES.toml"))
            .count(),
        4,
        "{m}"
    );
}

#[test]
fn the_repository_data_passes() {
    let data = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../data");
    if let Err(p) = datafile::load(&data) {
        panic!("data/ is refused:\n{}", p.0.join("\n"));
    }
}

const CPA: &str = r#"
[cpa]
scheme = "2B"
b = 0.030978
a0 = 4.0531
c1 = 0.43102
tc = 512.64
energy = 245.91
beta = 0.0161
source = "paper-a"
grade = "single source"
"#;

/// D185: a missing or unknown field, a wrong scheme or a constant where none belongs is an error, never a default.
#[test]
fn cpa_constants_have_no_default() {
    let file = |cpa: &str| format!("{METHANE}{cpa}");
    let dir = fixture("cpa-good", SOURCES, &[("methane.toml", &file(CPA))]);
    assert!(datafile::load(&dir).is_ok());
    let _ = std::fs::remove_dir_all(&dir);
    for (name, from, to, says) in [
        ("cpa-missing", "beta = 0.0161\n", "", "needs beta"),
        ("cpa-unknown", "beta = 0.0161", "betta = 0.0161", "betta"),
        ("cpa-scheme", "\"2B\"", "\"3B\"", "unknown scheme '3B'"),
        ("cpa-inert", "\"2B\"", "\"inert\"", "takes no b"),
        ("cpa-sign", "c1 = 0.43102", "c1 = -0.43102", "must be positive"),
        (
            "cpa-source",
            "source = \"paper-a\"",
            "source = \"nowhere\"",
            "not in SOURCES.toml",
        ),
    ] {
        let text = refused(name, SOURCES, &[("methane.toml", &file(&CPA.replace(from, to)))]);
        assert!(text.contains(says), "{name}: {text}");
    }
}
