//! The validation runner (task M1-8): loads `validation/cases/**/*.json`, runs each case's target, compares every
//! check and writes `validation/REPORT.md`.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Design: docs/ARCHITECTURE.md section 4.10; case and report formats: docs/VALIDATION.md sections 3 and 4.
//! The report contains no time stamp and no platform-dependent text, so it is identical on every machine and CI
//! can compare it with the committed file.

pub mod api_solve;
pub mod assay;
pub mod assay_cut;
pub mod assay_stream;
pub mod case;
pub mod characterisation;
pub mod conductivity;
pub mod dense_fluid;
pub mod determinism;
pub mod fluids_in_use;
pub mod gas_viscosity;
pub mod glycols;
pub mod heavy_oil;
pub mod hydrate;
pub mod identities;
pub mod m6;
pub mod measured_viscosity;
pub mod mixture_density;
pub mod parallel;
pub mod pna86;
pub mod pseudo_density;
pub mod solution_viscosity;
pub mod targets;
pub mod transport;
pub mod transport_liquid;
pub mod water_content;
pub mod water_dew;
pub mod water_pairs;

use case::{Case, Check, Tier};
use std::fmt::Write as _;
use targets::Run;

/// Outcome of one check.
#[derive(Debug, Clone, PartialEq)]
pub enum Outcome {
    Pass,
    Fail,
    /// No reference value yet (`status = "awaiting"`); never counted as a pass.
    Awaiting,
    /// An owner-ruled failure that failed, as expected (`status = "known-failure"`); not a blocking failure.
    KnownFailure,
    /// No points to judge and no value, as expected (`status = "no-points"`); never counted as a pass.
    NoPoints,
    /// The target arrives with a later task.
    NotRun {
        task: &'static str,
    },
    /// The target refused the input or did not produce the path.
    Error(String),
}

#[derive(Debug, Clone)]
pub struct CheckResult {
    pub case: String,
    pub milestone: u32,
    pub check: Check,
    pub ours: Option<f64>,
    pub outcome: Outcome,
}

impl CheckResult {
    pub fn failed(&self) -> bool {
        matches!(self.outcome, Outcome::Fail | Outcome::Error(_))
    }

    pub fn blocking_failure(&self) -> bool {
        self.failed() && self.check.blocking
    }
}

fn judge(check: &Check, ours: Option<f64>) -> Outcome {
    match (check.expected, ours) {
        (_, None) => Outcome::Error(format!("the target produced no value for '{}'", check.label())),
        (None, Some(_)) => Outcome::Awaiting,
        (Some(e), Some(o)) => {
            // NaN fails: the comparison is false.
            if (o - e).abs() <= check.tol.band(e) {
                Outcome::Pass
            } else {
                Outcome::Fail
            }
        }
    }
}

/// Run every case (on several threads, [`parallel::run_all`]) and judge its checks, in the given order.
pub fn run(cases: &[Case]) -> Vec<CheckResult> {
    let mut out = Vec::new();
    for (c, run) in cases.iter().zip(parallel::run_all(cases)) {
        for ch in &c.checks {
            let (ours, outcome) = match &run {
                Run::NotYet { task } => (None, Outcome::NotRun { task }),
                Run::Failed(msg) => (None, Outcome::Error(msg.clone())),
                Run::Ran(o) | Run::Answered(m6::Answer { outputs: o, .. }) => {
                    let ours = ch.value(o);
                    let outcome = if ch.awaiting() && ours.is_some() {
                        Outcome::Awaiting
                    } else if ch.no_points() {
                        match ours {
                            None => Outcome::NoPoints,
                            Some(_) => Outcome::Error(format!(
                                "'{}' is marked no-points but has a value: review the ruling",
                                ch.label()
                            )),
                        }
                    } else if ch.known_failure() {
                        match judge(ch, ours) {
                            Outcome::Fail => Outcome::KnownFailure,
                            Outcome::Pass => Outcome::Error(format!(
                                "'{}' is a known failure but passes: review the ruling",
                                ch.label()
                            )),
                            other => other,
                        }
                    } else {
                        judge(ch, ours)
                    };
                    (ours, outcome)
                }
            };
            out.push(CheckResult {
                case: c.label(),
                milestone: c.milestone,
                check: ch.clone(),
                ours,
                outcome,
            });
        }
    }
    out
}

/// Number of blocking failures: CI fails when this is not zero.
pub fn blocking_failures(results: &[CheckResult]) -> usize {
    results.iter().filter(|r| r.blocking_failure()).count()
}

fn num(x: f64) -> String {
    // Shortest round-trip form: the same bits give the same text on every platform. Exponent form for very
    // small or large magnitudes, so a 1e-13 deviation is readable.
    let a = x.abs();
    if a != 0.0 && !(1e-4..1e15).contains(&a) {
        format!("{x:e}")
    } else {
        format!("{x}")
    }
}

fn tol_text(c: &Check) -> String {
    match (c.tol.rel, c.tol.abs) {
        (Some(r), Some(a)) => format!("{r:e} rel, {a:e} abs"),
        (Some(r), None) => format!("{r:e} rel"),
        (None, Some(a)) => format!("{a:e} abs"),
        (None, None) => String::new(),
    }
}

fn diff_text(r: &CheckResult) -> String {
    match (r.ours, r.check.expected) {
        (Some(o), Some(e)) => {
            let d = o - e;
            if e == 0.0 {
                format!("{d:.1e}")
            } else {
                format!("{d:.1e} ({:.1e} rel)", d / e)
            }
        }
        _ => String::new(),
    }
}

fn result_text(r: &CheckResult) -> String {
    let nb = if r.check.blocking { "" } else { " (non-blocking)" };
    match &r.outcome {
        Outcome::Pass => "pass".into(),
        Outcome::Fail => format!("**fail**{nb}"),
        Outcome::Error(_) => format!("**error**{nb}"),
        Outcome::Awaiting => "no reference yet".into(),
        Outcome::KnownFailure => "known failure".into(),
        Outcome::NoPoints => "no judged points".into(),
        Outcome::NotRun { task } => format!("not run (target arrives with {task})"),
    }
}

fn row(r: &CheckResult) -> String {
    format!(
        "| {} | {} | {} | {} | {} | {} | {} | {} | {} |",
        r.case,
        r.check.label(),
        r.check.tier.name(),
        r.ours.map(num).unwrap_or_default(),
        r.check.expected.map(num).unwrap_or_default(),
        diff_text(r),
        tol_text(&r.check),
        result_text(r),
        r.check.source
    )
}

#[derive(Default, Clone, Copy)]
struct Counts {
    pass: usize,
    fail: usize,
    awaiting: usize,
    known: usize,
    not_run: usize,
}

impl Counts {
    fn add(&mut self, r: &CheckResult) {
        match r.outcome {
            Outcome::Pass => self.pass += 1,
            Outcome::Fail | Outcome::Error(_) => self.fail += 1,
            Outcome::Awaiting => self.awaiting += 1,
            Outcome::KnownFailure | Outcome::NoPoints => self.known += 1,
            Outcome::NotRun { .. } => self.not_run += 1,
        }
    }

    fn line(&self, label: &str) -> String {
        format!(
            "| {label} | {} | {} | {} | {} | {} |",
            self.pass, self.fail, self.awaiting, self.known, self.not_run
        )
    }
}

/// The report text (docs/VALIDATION.md section 4).
pub fn report(cases: &[Case], results: &[CheckResult]) -> String {
    let mut s = String::new();
    let _ = writeln!(s, "# Validation report\n");
    let _ = writeln!(
        s,
        "Generated by `cargo run -p fs-validation` from `validation/cases/`; do not edit. Format: \
         docs/VALIDATION.md section 4.\nCI regenerates it and fails if it differs from this file or if a blocking \
         check fails.\n"
    );
    let blocking = blocking_failures(results);
    let _ = writeln!(
        s,
        "{} cases, {} checks. Blocking failures: **{blocking}**.\n",
        cases.len(),
        results.len()
    );
    let _ = writeln!(s, "## Summary\n");
    let _ = writeln!(
        s,
        "| | pass | fail | no reference yet | not run |\n|---|---|---|---|---|"
    );
    for t in Tier::ALL {
        let mut c = Counts::default();
        results.iter().filter(|r| r.check.tier == t).for_each(|r| c.add(r));
        let _ = writeln!(s, "{}", c.line(t.name()));
    }
    let mut ms: Vec<u32> = results.iter().map(|r| r.milestone).collect();
    ms.sort_unstable();
    ms.dedup();
    for m in ms {
        let mut c = Counts::default();
        results.iter().filter(|r| r.milestone == m).for_each(|r| c.add(r));
        let _ = writeln!(s, "{}", c.line(&format!("milestone {m}")));
    }
    let mut all = Counts::default();
    results.iter().for_each(|r| all.add(r));
    let _ = writeln!(s, "{}", all.line("**all**"));

    let header = "| Case | Check | Tier | Ours | Reference | Difference | Tolerance | Result | Source |\n\
                  |---|---|---|---|---|---|---|---|---|";
    let _ = writeln!(s, "\n## Failures\n");
    let failed: Vec<&CheckResult> = results.iter().filter(|r| r.failed()).collect();
    if failed.is_empty() {
        let _ = writeln!(s, "None.");
    } else {
        let _ = writeln!(s, "{header}");
        for r in &failed {
            let _ = writeln!(s, "{}", row(r));
        }
        for r in &failed {
            if let Outcome::Error(m) = &r.outcome {
                let _ = writeln!(s, "\n- {} `{}`: {m}", r.case, r.check.label());
            }
        }
    }
    let _ = writeln!(s, "\n## Known failures and checks with no judged points\n");
    let known: Vec<&CheckResult> = results
        .iter()
        .filter(|r| matches!(r.outcome, Outcome::KnownFailure | Outcome::NoPoints))
        .collect();
    if known.is_empty() {
        let _ = writeln!(s, "None.");
    } else {
        let _ = writeln!(s, "{header}");
        for r in &known {
            let _ = writeln!(s, "{}", row(r));
        }
    }
    let _ = writeln!(s, "\n## Cases\n\n| Case | Title | Target | File |\n|---|---|---|---|");
    for c in cases {
        let _ = writeln!(s, "| {} | {} | `{}` | `{}` |", c.label(), c.title, c.target, c.file);
    }
    let _ = writeln!(s, "\n## All checks\n\n{header}");
    for r in results {
        let _ = writeln!(s, "{}", row(r));
    }
    s
}
