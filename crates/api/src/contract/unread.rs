//! What a solve did not use of its request, as messages (docs/M6-DESIGN.md 4.1; D191): nothing is ignored without a word.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Three kinds: the app's own fields, one info message for the whole request; a field this build does not use yet, an info
//! message; a field nobody knows, a warning. A field given as null counts as absent.

use super::keys::{self, Used};
use super::{Flowsheet, MessageLevel, Other, SimObject, SolverMessage};
use fs_unitops::registry;
use fs_unitops::unit::ObjectKind;
use std::collections::BTreeSet;

/// Collects the messages of one request.
#[derive(Default)]
struct Report {
    app: Vec<String>,
    messages: Vec<SolverMessage>,
}

impl Report {
    fn push(&mut self, level: MessageLevel, text: String, object: Option<&str>) {
        self.messages.push(SolverMessage {
            level,
            text,
            object_id: object.map(str::to_string),
        });
    }

    fn app(&mut self, field: &str) {
        if !self.app.iter().any(|f| f == field) {
            self.app.push(field.to_string());
        }
    }

    /// The fields of `other`, those of `app_only` apart. `place`: what holds them, "" for the flowsheet or object itself.
    fn other(&mut self, other: &Other, app_only: &[&str], place: &str, object: Option<&str>) {
        for (k, v) in other {
            if v.is_null() {
                continue;
            }
            if app_only.contains(&k.as_str()) {
                self.app(k);
                continue;
            }
            let at = if place.is_empty() {
                String::new()
            } else {
                format!(" of {place}")
            };
            self.push(
                MessageLevel::Warning,
                format!("field '{k}'{at} is not known to this engine and was not used"),
                object,
            );
        }
    }

    fn keys<'a>(
        &mut self,
        o: &SimObject,
        what: &str,
        list: &[(&'static str, Used)],
        given: impl Iterator<Item = &'a String>,
    ) {
        let mut later: Vec<(&str, u8)> = Vec::new();
        for k in given {
            match keys::used(list, k) {
                // The unit's own module says what it uses.
                Some(Used::Later(_)) if registry::takes(ObjectKind::of(&o.kind), k) => {}
                Some(Used::Now) => {}
                Some(Used::Later(m)) => later.push((k, m)),
                Some(Used::AppOnly) => self.app(k),
                None => self.push(
                    MessageLevel::Warning,
                    format!("{what} '{k}' is not one a {} takes; it was not used", o.kind),
                    Some(&o.id),
                ),
            }
        }
        if let Some(m) = later.iter().map(|l| l.1).max() {
            let names: Vec<&str> = later.iter().map(|l| l.0).collect();
            self.push(
                MessageLevel::Info,
                format!("not used by this build yet (milestone {m}): {}", names.join(", ")),
                Some(&o.id),
            );
        }
    }

    fn object(&mut self, o: &SimObject, fed: bool) {
        let id = Some(o.id.as_str());
        self.other(&o.other, keys::OBJECT_APP_ONLY, "", id);
        for (k, s) in &o.specs {
            self.other(&s.other, &[], &format!("the specification {k}"), id);
        }
        if let Some(t) = keys::of_type(&o.kind) {
            self.keys(o, "specification", t.specs, o.specs.keys());
            self.keys(o, "reference", t.refs, o.refs.keys());
        }
        if o.kind == "material_stream" && fed {
            let mut given: Vec<&str> = o.specs.keys().map(String::as_str).collect();
            if !o.composition.is_empty() {
                given.push("composition");
            }
            if !given.is_empty() {
                self.push(
                    MessageLevel::Warning,
                    format!(
                        "given on a stream that a unit calculates, and not used by this build yet (milestone 6): {}",
                        given.join(", ")
                    ),
                    id,
                );
            }
        }
        if let Some(c) = &o.curve {
            self.other(&c.other, &[], "the curve", id);
            for l in &c.speed_lines {
                self.other(&l.other, &[], "a speed line", id);
            }
            for p in c.points.iter().chain(c.speed_lines.iter().flat_map(|l| &l.points)) {
                self.other(&p.other, &[], "a curve point", id);
            }
            self.extra(o, "curve", &["pump", "compressor"]);
        }
        if let Some(s) = &o.pipe_sections {
            for p in s {
                self.other(&p.other, &[], "a pipe section", id);
            }
            self.extra(o, "pipeSections", &["pipe_segment"]);
        }
        if o.kind != "material_stream" && !o.composition.is_empty() {
            self.extra(o, "composition", &["material_stream"]);
        }
    }

    /// A field only some types have.
    fn extra(&mut self, o: &SimObject, field: &str, types: &[&str]) {
        if registry::takes(ObjectKind::of(&o.kind), field) {
            return;
        }
        if types.contains(&o.kind.as_str()) {
            self.push(
                MessageLevel::Info,
                format!("not used by this build yet (milestone 6): {field}"),
                Some(&o.id),
            );
        } else {
            self.push(
                MessageLevel::Warning,
                format!("field '{field}' is not one a {} takes; it was not used", o.kind),
                Some(&o.id),
            );
        }
    }
}

/// The activity-model parameters given beside a k_ij, which a cubic package does not use. Provisional: the approved design has such a
/// request invalid, and the owner decides the final form (D191).
pub(crate) fn activity_parameters(fs: &Flowsheet) -> Vec<SolverMessage> {
    fs.interaction_parameters
        .iter()
        .filter_map(|b| {
            let given: Vec<&str> = [("a12", b.a12), ("a21", b.a21), ("alpha12", b.alpha12)]
                .into_iter()
                .filter_map(|(k, v)| v.is_some().then_some(k))
                .collect();
            (!given.is_empty()).then(|| SolverMessage {
                level: MessageLevel::Warning,
                text: format!(
                    "interaction parameter {} / {}: {} not used with this package, which has no activity model; its k_ij is {}, as \
                     the request gives it",
                    b.a,
                    b.b,
                    given.join(", "),
                    b.kij
                ),
                object_id: None,
            })
        })
        .collect()
}

/// The messages for everything of `fs` this build did not use, in the order of the request. What a package refuses or ignores by itself
/// (the options that do not apply to the steam tables) is said by that package.
pub(crate) fn messages(fs: &Flowsheet) -> Vec<SolverMessage> {
    let mut r = Report::default();
    r.other(&fs.other, keys::FLOWSHEET_APP_ONLY, "", None);
    if fs.atmospheric_pressure_pa.to_bits() != 101_325.0_f64.to_bits() {
        r.push(
            MessageLevel::Info,
            "atmosphericPressurePa is not used in a solve: every pressure of the request is absolute".into(),
            None,
        );
    }
    if fs.water_content_basis.is_some() && fs.water_dew != Some(true) {
        r.push(
            MessageLevel::Info,
            "waterContentBasis has no effect without waterDew".into(),
            None,
        );
    }
    if !fs.reactions.is_empty() {
        r.push(
            MessageLevel::Warning,
            "reactions are not used by this build yet (milestone 8)".into(),
            None,
        );
    }
    if let Some(t) = &fs.transport {
        r.other(&t.other, &[], "transport", None);
    }
    for h in &fs.hypotheticals {
        r.other(&h.other, &[], &format!("hypothetical '{}'", h.name), None);
    }
    for b in &fs.black_oils {
        r.other(&b.other, &[], &format!("black oil '{}'", b.name), None);
    }
    for b in &fs.interaction_parameters {
        r.other(
            &b.other,
            &[],
            &format!("the interaction parameter {} / {}", b.a, b.b),
            None,
        );
    }
    for c in &fs.connections {
        r.other(
            &c.other,
            &[],
            &format!("the connection {} to {}", c.from_object, c.to_object),
            None,
        );
    }
    let fed: BTreeSet<&str> = fs.connections.iter().map(|c| c.to_object.as_str()).collect();
    for o in &fs.objects {
        r.object(o, fed.contains(o.id.as_str()));
    }
    if !r.app.is_empty() {
        let text = format!("kept by the app and not used in a solve: {}", r.app.join(", "));
        r.messages.insert(
            0,
            SolverMessage {
                level: MessageLevel::Info,
                text,
                object_id: None,
            },
        );
    }
    r.messages
}
