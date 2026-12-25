//! What a calculation says beside its numbers: messages, and the reason why a number is absent (docs/M6-DESIGN.md 3.4, 12.2).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use crate::stream::PhaseKey;
use std::collections::BTreeMap;
use std::fmt;

/// Why a value is absent. The contract's codes, one for one.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ReasonCode {
    ZVapourOnly,
    SinglePhaseProperty,
    NotFinite,
    NotImplemented,
    MissingData,
    FreeWater,
    NoWater,
    WaterDewFailed,
    NotApplicable,
    OutOfRange,
    NoFlow,
    NotSpecified,
    NotRequested,
    NotConverged,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Reason {
    pub code: ReasonCode,
    pub text: String,
}

impl Reason {
    pub fn new(code: ReasonCode, text: impl Into<String>) -> Self {
        Self {
            code,
            text: text.into(),
        }
    }
}

impl fmt::Display for Reason {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.text)
    }
}

/// In the order in which an object's messages are to be read.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Severity {
    Error,
    Warning,
    Info,
}

/// What a message is about. A code that two units need belongs here; one unit's own code is [`NoticeCode::Unit`].
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NoticeCode {
    /// A note of a flash or of a phase's properties.
    Flash,
    /// Another state meets the same specification (D11, D71).
    OtherState,
    /// The temperature lies past the zero of the alpha function (D160).
    AlphaLimit,
    /// A value is not calculated because a compound lacks data (D81).
    MissingData,
    /// A warning of the liquid density (D164, D167, D173).
    Density,
    /// A warning about glycols (D180).
    Glycol,
    /// A pair of compounds without tested interaction data.
    PairData,
    /// A state outside the property package's range.
    PackageRange,
    /// The package has no chemical reaction where one takes place (an amine with an acid gas).
    NoReaction,
    /// A transport property: viscosity, conductivity, surface tension.
    Transport,
    /// A separate liquid that is mainly heavy pseudo-components (D165).
    HeavyLiquid,
    /// Bubble, dew and water dew points of a stream.
    Saturation,
    /// An input the unit assumed (docs/M6-DESIGN.md 5.2, S4).
    AssumedInput,
    /// Redundant specifications that agree (S3).
    SpecsAgree,
    /// Zero flow (5.5).
    NoFlow,
    /// Something flows to an outlet that has no stream, or an outlet is empty (5.1, 7.8).
    Outlet,
    /// Inlets at different pressures (7.3).
    InletPressures,
    /// The duty has the sign of the opposite unit (7.7).
    DutySign,
    /// Choked flow.
    Choked,
    /// What a loop, an Adjust or a controller did.
    Solver,
    /// A code of one unit's own, defined in its module.
    Unit(&'static str),
}

/// Where inside a unit.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Place {
    Increment,
    Zone,
    Section,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct At {
    pub place: Place,
    pub from: u32,
    pub to: u32,
}

#[derive(Debug, Clone, PartialEq)]
pub struct Notice {
    pub severity: Severity,
    pub code: NoticeCode,
    pub phase: Option<PhaseKey>,
    pub property: Option<&'static str>,
    pub text: String,
    pub at: Option<At>,
}

impl Notice {
    pub fn new(severity: Severity, code: NoticeCode, text: impl Into<String>) -> Self {
        Self {
            severity,
            code,
            phase: None,
            property: None,
            text: text.into(),
            at: None,
        }
    }

    pub fn info(code: NoticeCode, text: impl Into<String>) -> Self {
        Self::new(Severity::Info, code, text)
    }

    pub fn warning(code: NoticeCode, text: impl Into<String>) -> Self {
        Self::new(Severity::Warning, code, text)
    }

    #[must_use]
    pub fn of(mut self, phase: PhaseKey, property: Option<&'static str>) -> Self {
        self.phase = Some(phase);
        self.property = property;
        self
    }

    /// As the user reads it: `<phase> <property>: <text>`, without what is absent.
    pub fn line(&self) -> String {
        match (self.phase, self.property) {
            (Some(k), Some(p)) => format!("{k} {p}: {}", self.text),
            (Some(k), None) => format!("{k} {}", self.text),
            (None, Some(p)) => format!("{p}: {}", self.text),
            (None, None) => self.text.clone(),
        }
    }
}

/// A text without its numbers, by which repeated messages are recognised.
fn skeleton(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    let mut in_number = false;
    for c in text.chars() {
        if c.is_ascii_digit() || (in_number && matches!(c, '.' | 'e' | 'E')) {
            if !in_number {
                out.push('#');
            }
            in_number = true;
        } else {
            in_number = false;
            out.push(c);
        }
    }
    out
}

/// One message and how often it was raised.
#[derive(Debug, Clone, PartialEq)]
pub struct Counted {
    pub notice: Notice,
    pub count: u32,
    /// The places it was raised at, neighbours joined.
    pub places: Vec<At>,
}

/// The messages of one object, equal ones merged: the same severity, code, phase and property, and the same text once its numbers are
/// taken out. The first text is kept (docs/M6-DESIGN.md 12.2, item 3).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct NoticeSet {
    items: Vec<Counted>,
    index: BTreeMap<String, Vec<usize>>,
}

impl NoticeSet {
    pub fn add(&mut self, n: Notice) {
        let slot = self.index.entry(skeleton(&n.text)).or_default();
        let same = slot.iter().copied().find(|&i| {
            let q = &self.items[i].notice;
            (q.severity, q.code, q.phase, q.property) == (n.severity, n.code, n.phase, n.property)
        });
        let Some(i) = same else {
            slot.push(self.items.len());
            let places = n.at.into_iter().collect();
            self.items.push(Counted {
                notice: n,
                count: 1,
                places,
            });
            return;
        };
        let c = &mut self.items[i];
        c.count += 1;
        if let Some(at) = n.at {
            match c.places.last_mut() {
                Some(l) if l.place == at.place && at.from >= l.from && at.from <= l.to.saturating_add(1) => {
                    l.to = l.to.max(at.to);
                }
                _ => c.places.push(at),
            }
        }
    }

    pub fn extend(&mut self, all: impl IntoIterator<Item = Notice>) {
        all.into_iter().for_each(|n| self.add(n));
    }

    /// Errors, warnings, infos, each in the order raised.
    pub fn into_sorted(self) -> Vec<Counted> {
        let mut v = self.items;
        v.sort_by_key(|c| c.notice.severity);
        v
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn at(i: u32) -> Option<At> {
        Some(At {
            place: Place::Increment,
            from: i,
            to: i,
        })
    }

    #[test]
    fn equal_notices_merge_and_different_texts_stay_apart() {
        let mut s = NoticeSet::default();
        for i in 3..=17 {
            let mut n = Notice::warning(NoticeCode::Transport, format!("extrapolated at {}.5e2 K", 200 + i));
            n.at = at(i);
            s.add(n);
        }
        s.add(Notice::warning(NoticeCode::Transport, "refused at 200 K"));
        let mut late = Notice::warning(NoticeCode::Transport, "extrapolated at 1 K");
        late.at = at(30);
        s.add(late);
        s.add(Notice::new(Severity::Error, NoticeCode::Solver, "failed"));
        let v = s.into_sorted();
        assert_eq!(v.len(), 3);
        assert_eq!(v[0].notice.severity, Severity::Error);
        assert_eq!(v[1].notice.text, "extrapolated at 203.5e2 K");
        assert_eq!(v[1].count, 16);
        let spans: Vec<_> = v[1].places.iter().map(|a| (a.from, a.to)).collect();
        assert_eq!(spans, [(3, 17), (30, 30)]);
    }

    #[test]
    fn line_names_phase_and_property() {
        let n = Notice::info(NoticeCode::Transport, "x");
        assert_eq!(n.line(), "x");
        assert_eq!(n.clone().of(PhaseKey::Liquid2, None).line(), "liquid2 x");
        assert_eq!(n.of(PhaseKey::Vapour, Some("viscosity")).line(), "vapour viscosity: x");
    }
}
