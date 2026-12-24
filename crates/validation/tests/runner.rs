//! The runner on fixtures (task M1-8: "CI fails on a blocking failure"): bad case files are refused, a wrong
//! blocking value is counted as a blocking failure, non-blocking and awaiting checks are not.
#![allow(clippy::unwrap_used, clippy::panic, reason = "test file")]

use fs_validation::{Outcome, blocking_failures, case, report, run};
use std::path::PathBuf;

/// A fresh fixture directory holding the given case files.
fn fixture(name: &str, files: &[(&str, &str)]) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("fs-validation-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    for (f, text) in files {
        std::fs::write(dir.join(f), text).unwrap();
    }
    dir
}

fn vp_case(expected: &str, blocking: bool, extra: &str) -> String {
    format!(
        r#"{{ "id": "V007", "title": "t", "milestone": 1, "target": "components.vapour_pressure",
  "input": {{ "component": "Water", "t": [300.0] }},
  "checks": [ {{ "path": "psat(300 K)", "expected": {expected}, "tol": {{ "rel": 1e-8 }}, "tier": "exact",
    "blocking": {blocking}, "source": "IAPWS R7-97(2012), Table 35", "tolReason": "9 digits"{extra} }} ] }}"#
    )
}

fn refused(name: &str, text: &str) -> String {
    let dir = fixture(name, &[("V007-x.json", text)]);
    match case::load(&dir, &dir) {
        Ok(_) => panic!("fixture '{name}' was accepted"),
        Err(e) => e.0.join("\n"),
    }
}

#[test]
fn a_correct_value_passes() {
    let dir = fixture("good", &[("V007-x.json", &vp_case("3536.58941", true, ""))]);
    let cases = case::load(&dir, &dir).unwrap();
    let r = run(&cases);
    assert_eq!(r[0].outcome, Outcome::Pass);
    assert_eq!(blocking_failures(&r), 0);
}

#[test]
fn a_wrong_blocking_value_is_a_blocking_failure() {
    let dir = fixture("wrong", &[("V007-x.json", &vp_case("3537.0", true, ""))]);
    let cases = case::load(&dir, &dir).unwrap();
    let r = run(&cases);
    assert_eq!(r[0].outcome, Outcome::Fail);
    assert_eq!(blocking_failures(&r), 1);
    let text = report(&cases, &r);
    assert!(text.contains("Blocking failures: **1**"), "{text}");
}

#[test]
fn non_blocking_and_awaiting_checks_do_not_fail_the_run() {
    let dir = fixture(
        "soft",
        &[
            ("V007-a.json", &vp_case("3537.0", false, "")),
            (
                "V008-b.json",
                &vp_case("null", true, r#", "status": "awaiting""#).replace("V007", "V008"),
            ),
        ],
    );
    let cases = case::load(&dir, &dir).unwrap();
    let r = run(&cases);
    assert_eq!(r[0].outcome, Outcome::Fail);
    assert_eq!(r[1].outcome, Outcome::Awaiting);
    assert_eq!(blocking_failures(&r), 0);
}

#[test]
fn known_failures_and_no_point_checks_are_expected_outcomes() {
    // D136: a failing "known-failure" is not a blocking failure; a passing one is an error to review. A "no-points"
    // check with no value is expected; with a value it is an error.
    let known_fail = vp_case("3537.0", true, r#", "status": "known-failure""#);
    let known_pass = vp_case("3536.58941", true, r#", "status": "known-failure""#).replace("V007", "V008");
    let no_points = vp_case("null", true, r#", "status": "no-points""#)
        .replace("psat(300 K)", "psat(301 K)")
        .replace("V007", "V009");
    let has_points = vp_case("null", true, r#", "status": "no-points""#).replace("V007", "V010");
    let dir = fixture(
        "known",
        &[
            ("V007-a.json", &known_fail),
            ("V008-b.json", &known_pass),
            ("V009-c.json", &no_points),
            ("V010-d.json", &has_points),
        ],
    );
    let cases = case::load(&dir, &dir).unwrap();
    let r = run(&cases);
    assert_eq!(r[0].outcome, Outcome::KnownFailure);
    assert!(matches!(r[1].outcome, Outcome::Error(_)));
    assert_eq!(r[2].outcome, Outcome::NoPoints);
    assert!(matches!(r[3].outcome, Outcome::Error(_)));
    assert_eq!(blocking_failures(&r), 2);
    let text = report(&cases, &r);
    assert!(
        text.contains("## Known failures and checks with no judged points"),
        "{text}"
    );
    let m = refused("known-null", &vp_case("null", true, r#", "status": "known-failure""#));
    assert!(m.contains("is allowed only as"), "{m}");
}

#[test]
fn a_planned_target_is_not_run_and_a_missing_path_is_an_error() {
    let planned = vp_case("1.0", true, "").replace("components.vapour_pressure", "solver.recycle");
    let missing = vp_case("1.0", true, "")
        .replace("psat(300 K)", "psat(301 K)")
        .replace("V007", "V009");
    let dir = fixture("planned", &[("V007-a.json", &planned), ("V009-b.json", &missing)]);
    let r = run(&case::load(&dir, &dir).unwrap());
    assert_eq!(r[0].outcome, Outcome::NotRun { task: "M6-7" });
    assert!(matches!(r[1].outcome, Outcome::Error(_)));
    assert_eq!(blocking_failures(&r), 1);
}

#[test]
fn bad_case_files_are_refused() {
    let m = refused(
        "no-reason",
        &vp_case("1.0", true, "").replace(r#", "tolReason": "9 digits""#, ""),
    );
    assert!(m.contains("missing field `tolReason`"), "{m}");
    let m = refused(
        "target",
        &vp_case("1.0", true, "").replace("components.vapour_pressure", "flash.magic"),
    );
    assert!(m.contains("unknown target 'flash.magic'"), "{m}");
    let m = refused(
        "tier",
        &vp_case("1.0", true, "").replace(r#""exact""#, r#""close-enough""#),
    );
    assert!(m.contains("unknown variant `close-enough`"), "{m}");
    let m = refused("tol", &vp_case("1.0", true, "").replace(r#"{ "rel": 1e-8 }"#, "{}"));
    assert!(m.contains("tol needs rel and/or abs"), "{m}");
    let m = refused("null", &vp_case("null", true, ""));
    assert!(m.contains("expected must be a finite number"), "{m}");
    let m = refused("name", &vp_case("1.0", true, "").replace("V007", "V010"));
    assert!(m.contains("must start with the case id V010"), "{m}");
}

/// The committed case files load and every blocking check passes (the same run CI makes).
#[test]
fn the_repository_cases_pass() {
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("..").join("..");
    let cases = case::load(&root, &root.join("validation").join("cases")).unwrap_or_else(|e| panic!("{:?}", e.0));
    let r = run(&cases);
    assert_eq!(blocking_failures(&r), 0);
}

/// V039 (R11, D65 as ruled): the residual of the default COSTALD pressure correction against HYSYS, reported (the
/// owner's ruling: report, do not tune); the case files assert each point to 0.05 kg/m3.
#[test]
fn v039_residual_report() {
    for f in [
        "V039-case-a-n-heptane.json",
        "V039-case-b-n-butane-n-heptane-n-decane.json",
    ] {
        let path = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR"))
            .join("../../validation/cases/m3")
            .join(f);
        let case: serde_json::Value = serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
        let fs_validation::targets::Run::Ran(out) =
            fs_validation::targets::run("thermo.compressed_liquid", &case["input"])
        else {
            panic!("{f}: did not run");
        };
        let p = case["input"]["pressures"].as_array().unwrap();
        let (mut worst, mut at, mut sum) = (0.0_f64, 0.0, 0.0);
        let mut n = 0;
        for c in case["checks"].as_array().unwrap() {
            let path = c["path"].as_str().unwrap();
            let Some(k) = path.strip_prefix("density[").and_then(|s| s.strip_suffix(']')) else {
                continue;
            };
            let k: usize = k.parse().unwrap();
            let d = out[path] - c["expected"].as_f64().unwrap();
            if [10e6, 50e6].contains(&p[k].as_f64().unwrap()) {
                println!(
                    "{f} {:.0} kPa: engine - HYSYS {d:+.4} kg/m3",
                    p[k].as_f64().unwrap() / 1e3
                );
            }
            if d.abs() > worst.abs() {
                (worst, at) = (d, p[k].as_f64().unwrap());
            }
            sum += d;
            n += 1;
        }
        println!(
            "{f}: bubble pressure {:.3} kPa; {n} points, mean {:+.4}, largest {worst:+.4} kg/m3 at {:.0} kPa; ratio {:.6}",
            out["p_bubble"] / 1e3,
            sum / n as f64,
            at / 1e3,
            out["density_ratio"]
        );
        assert!(worst.abs() < 0.05);
    }
}
