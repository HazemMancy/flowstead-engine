//! Case files (docs/VALIDATION.md section 3): types and the loader. A case that lacks a mandatory field, names an
//! unknown target or tier, or gives a tolerance it cannot apply is refused, so the report never hides a bad file.

use serde::Deserialize;
use std::path::{Path, PathBuf};

/// One case file.
#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Case {
    pub id: String,
    /// Part of a case split over several files, e.g. "b, methane" for V006 (b).
    #[serde(default)]
    pub part: Option<String>,
    pub title: String,
    pub milestone: u32,
    pub target: String,
    pub input: serde_json::Value,
    pub checks: Vec<Check>,
    /// The case is about a density method that fails (D173); without this such a failure fails the case.
    #[serde(default, rename = "expectsDensityFallback")]
    pub expects_density_fallback: bool,
    /// Repository-relative path of the file, filled by the loader.
    #[serde(skip)]
    pub file: String,
}

impl Case {
    /// "V006 (b, methane)" or "V007".
    pub fn label(&self) -> String {
        match &self.part {
            Some(p) => format!("{} ({p})", self.id),
            None => self.id.clone(),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Deserialize)]
#[serde(rename_all = "kebab-case")]
pub enum Tier {
    Exact,
    Accuracy,
    Identity,
    BlackBox,
}

impl Tier {
    pub const ALL: [Tier; 4] = [Tier::Exact, Tier::Accuracy, Tier::Identity, Tier::BlackBox];

    pub fn name(self) -> &'static str {
        match self {
            Self::Exact => "exact",
            Self::Accuracy => "accuracy",
            Self::Identity => "identity",
            Self::BlackBox => "black-box",
        }
    }
}

#[derive(Debug, Clone, Copy, Default, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct Tol {
    pub rel: Option<f64>,
    pub abs: Option<f64>,
}

impl Tol {
    /// The band: `|ours - expected| <= max(abs, rel * |expected|)`.
    pub fn band(&self, expected: f64) -> f64 {
        let r = self.rel.map_or(0.0, |r| r * expected.abs());
        r.max(self.abs.unwrap_or(0.0))
    }
}

#[derive(Debug, Clone, Deserialize)]
#[serde(deny_unknown_fields, rename_all = "camelCase")]
pub struct Check {
    pub path: String,
    /// A balance: these outputs are added to, and taken from, the one at `path` (D191).
    #[serde(default)]
    pub plus: Vec<String>,
    #[serde(default)]
    pub minus: Vec<String>,
    /// `None` only with `status = "awaiting"` or `"no-points"`.
    pub expected: Option<f64>,
    pub tol: Tol,
    pub tier: Tier,
    pub blocking: bool,
    pub source: String,
    pub tol_reason: String,
    /// `"awaiting"` (no reference yet, expected null); `"known-failure"` (an owner-ruled failure, expected a number:
    /// a failure is the expected outcome, not a blocking one, and a pass is an error to review); `"no-points"` (the
    /// check has no points to judge, expected null: no value is the expected outcome, and a value is an error to
    /// review). D136.
    #[serde(default)]
    pub status: Option<String>,
}

impl Check {
    /// The value this check judges: the output at `path`, plus and minus the others. `None` if one of them is missing.
    pub fn value(&self, outputs: &std::collections::BTreeMap<String, f64>) -> Option<f64> {
        let mut v = *outputs.get(&self.path)?;
        for p in &self.plus {
            v += outputs.get(p)?;
        }
        for p in &self.minus {
            v -= outputs.get(p)?;
        }
        Some(v)
    }

    /// The path as the report shows it: `a + b - c`.
    pub fn label(&self) -> String {
        let more = |sign: &str, l: &[String]| l.iter().map(|p| format!(" {sign} {p}")).collect::<String>();
        format!("{}{}{}", self.path, more("+", &self.plus), more("-", &self.minus))
    }

    pub fn awaiting(&self) -> bool {
        self.status.as_deref() == Some("awaiting")
    }

    pub fn known_failure(&self) -> bool {
        self.status.as_deref() == Some("known-failure")
    }

    pub fn no_points(&self) -> bool {
        self.status.as_deref() == Some("no-points")
    }
}

/// Why the case files could not be loaded; every problem is listed.
#[derive(Debug, Clone, Default)]
pub struct LoadErrors(pub Vec<String>);

/// All `*.json` files under `dir`, recursively, in sorted order (the report does not depend on the file system).
fn json_files(dir: &Path, out: &mut Vec<PathBuf>) -> std::io::Result<()> {
    let mut entries: Vec<PathBuf> = std::fs::read_dir(dir)?.flatten().map(|e| e.path()).collect();
    entries.sort();
    for p in entries {
        if p.is_dir() {
            json_files(&p, out)?;
        } else if p.extension().is_some_and(|e| e == "json") {
            out.push(p);
        }
    }
    Ok(())
}

fn check_case(c: &Case, errors: &mut Vec<String>) {
    let at = &c.file;
    let well_formed_id = c.id.len() == 4 && c.id.starts_with('V') && c.id[1..].bytes().all(|b| b.is_ascii_digit());
    if !well_formed_id {
        errors.push(format!("{at}: id '{}' is not of the form V###", c.id));
    }
    let stem = Path::new(at).file_name().and_then(|s| s.to_str()).unwrap_or("");
    if !stem.starts_with(&c.id) {
        errors.push(format!("{at}: the file name must start with the case id {}", c.id));
    }
    if !crate::targets::is_known(&c.target) {
        errors.push(format!("{at}: unknown target '{}'", c.target));
    }
    if c.checks.is_empty() {
        errors.push(format!("{at}: no checks"));
    }
    for (k, ch) in c.checks.iter().enumerate() {
        let w = format!("{at}: check {k} ('{}')", ch.path);
        if ch.source.trim().is_empty() || ch.tol_reason.trim().is_empty() {
            errors.push(format!("{w}: source and tolReason must not be empty"));
        }
        if ch.source.contains('|') || ch.label().contains('|') {
            errors.push(format!("{w}: '|' is not allowed (it breaks the report table)"));
        }
        let ok = |v: Option<f64>| v.is_none_or(|x| x.is_finite() && x >= 0.0);
        if (ch.tol.rel.is_none() && ch.tol.abs.is_none()) || !ok(ch.tol.rel) || !ok(ch.tol.abs) {
            errors.push(format!("{w}: tol needs rel and/or abs, finite and not negative"));
        }
        match (&ch.status, ch.expected) {
            (None, Some(e)) if e.is_finite() => {}
            (None, _) => errors.push(format!("{w}: expected must be a finite number")),
            (Some(s), None) if s == "awaiting" || s == "no-points" => {}
            (Some(s), Some(e)) if s == "known-failure" && e.is_finite() => {}
            (Some(s), _) => errors.push(format!(
                "{w}: status '{s}' is allowed only as \"awaiting\" or \"no-points\" with expected null, or                  \"known-failure\" with a finite expected"
            )),
        }
    }
}

/// Load every case under `cases_dir`. `root` is the repository root (file names in the report are relative to it).
pub fn load(root: &Path, cases_dir: &Path) -> Result<Vec<Case>, LoadErrors> {
    let mut errors = Vec::new();
    let mut files = Vec::new();
    if let Err(e) = json_files(cases_dir, &mut files) {
        return Err(LoadErrors(vec![format!("{}: {e}", cases_dir.display())]));
    }
    let mut cases: Vec<Case> = Vec::new();
    for f in files {
        let rel = f.strip_prefix(root).unwrap_or(&f).to_string_lossy().replace('\\', "/");
        let text = match std::fs::read_to_string(&f) {
            Ok(t) => t,
            Err(e) => {
                errors.push(format!("{rel}: {e}"));
                continue;
            }
        };
        match serde_json::from_str::<Case>(&text) {
            Ok(mut c) => {
                c.file = rel;
                check_case(&c, &mut errors);
                if cases.iter().any(|o| o.id == c.id && o.part == c.part) {
                    errors.push(format!("{}: case {} appears twice", c.file, c.label()));
                }
                cases.push(c);
            }
            Err(e) => errors.push(format!("{rel}: {e}")),
        }
    }
    if cases.is_empty() && errors.is_empty() {
        errors.push(format!("{}: no case files", cases_dir.display()));
    }
    if errors.is_empty() {
        Ok(cases)
    } else {
        Err(LoadErrors(errors))
    }
}
