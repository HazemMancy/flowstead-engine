//! The flowsheet solver: units in their order, each once (docs/M6-DESIGN.md 11).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Built: a flowsheet without loops. A loop, and whatever it feeds, is not calculated and is never reported as solved; recycles, Set,
//! Adjust, controllers and backward specifications come with task M6-7.

pub mod backward;
pub mod graph;
pub mod logic;
pub mod recycle;
pub mod tear;

pub use graph::{Connection, Graph, GraphError, Relief};

use fs_unitops::balance;
use fs_unitops::fluid::{Fluid, FluidError};
use fs_unitops::notice::Notice;
use fs_unitops::registry;
use fs_unitops::stream::{Feed, StreamState};
use fs_unitops::unit::{
    Connected, ObjectKind, Pass, PortKind, Report, Side, UnitDef, UnitError, UnitHint, UnitInput, UnitOp,
};
use std::collections::BTreeMap;
use std::fmt;

/// One object of the request, in its order.
#[derive(Debug)]
pub struct Object {
    pub id: String,
    pub kind: ObjectKind,
    /// Of a unit; `None` for a stream.
    pub unit: Option<UnitDef>,
    /// Of a material stream that nothing feeds and whose specifications could be read.
    pub feed: Option<Feed>,
}

#[derive(Debug)]
pub struct Flowsheet<'a> {
    pub fluid: &'a dyn Fluid,
    pub objects: Vec<Object>,
    pub graph: Graph,
    /// Pa.
    pub p_atm: f64,
}

#[derive(Default)]
pub struct SolveOptions<'a> {
    /// Asked between units; `true` ends the solve. It never changes a number of what was calculated (docs/M6-DESIGN.md 12.3).
    pub deadline: Option<&'a dyn Fn() -> bool>,
}

impl fmt::Debug for SolveOptions<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("SolveOptions")
            .field("deadline", &self.deadline.is_some())
            .finish()
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum UnitOutcome {
    Solved { report: Report, notices: Vec<Notice> },
    Failed(UnitError),
}

/// What was calculated. An object of the request that is in none of the lists was not reached.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Solution {
    pub streams: BTreeMap<String, StreamState>,
    pub failed_feeds: BTreeMap<String, FluidError>,
    pub units: BTreeMap<String, UnitOutcome>,
    /// The outlets of the units in the order they were calculated.
    pub outlets: Vec<String>,
    pub timed_out: bool,
}

/// Solves what can be solved: the feeds, then the units in the order of the graph. A failure stays with its object and with what
/// depends on it.
pub fn solve(fs: &Flowsheet, o: &SolveOptions) -> Solution {
    let mut s = Solution::default();
    let objects: BTreeMap<&str, &Object> = fs.objects.iter().map(|o| (o.id.as_str(), o)).collect();
    let late = || o.deadline.is_some_and(|d| d());
    for id in &fs.graph.feeds {
        let Some(feed) = objects.get(id.as_str()).and_then(|o| o.feed.as_ref()) else {
            continue;
        };
        if late() {
            s.timed_out = true;
            return s;
        }
        match feed.solve(fs.fluid) {
            Ok(st) => {
                s.streams.insert(id.clone(), st);
            }
            Err(e) => {
                s.failed_feeds.insert(id.clone(), e);
            }
        }
    }
    for id in &fs.graph.order {
        let Some(def) = objects.get(id.as_str()).and_then(|o| o.unit.as_ref()) else {
            continue;
        };
        let at = &fs.graph.units[id];
        // The graph's order supposes that every unit succeeds; behind one that did not, there is no inlet.
        let inlets: Vec<Option<StreamState>> = at
            .inlets
            .iter()
            .map(|i| i.as_ref().and_then(|i| s.streams.get(i).cloned()))
            .collect();
        if inlets
            .iter()
            .zip(&at.inlets)
            .any(|(got, wanted)| got.is_none() && wanted.is_some())
        {
            continue;
        }
        if late() {
            s.timed_out = true;
            return s;
        }
        let outcome = match run(fs, def, at, &inlets) {
            Ok((outlets, outcome)) => {
                for (stream, name) in outlets.into_iter().zip(&at.outlets) {
                    if let (Some(stream), Some(name)) = (stream, name) {
                        s.outlets.push(name.clone());
                        s.streams.insert(name.clone(), stream);
                    }
                }
                outcome
            }
            Err(e) => UnitOutcome::Failed(e),
        };
        s.units.insert(id.clone(), outcome);
    }
    s
}

type Outlets = Vec<Option<StreamState>>;

fn run(
    fs: &Flowsheet,
    def: &UnitDef,
    at: &graph::UnitStreams,
    inlets: &[Option<StreamState>],
) -> Result<(Outlets, UnitOutcome), UnitError> {
    let unit: Box<dyn UnitOp> = registry::build(def)?;
    let connected = Connected {
        inlets: at.inlets.iter().map(Option::is_some).collect(),
        outlets: at.outlets.iter().map(Option::is_some).collect(),
    };
    let mut notices = unit.check(&connected, fs.fluid)?;
    // Energy streams come with task M6-2.
    let energy_ports = registry::module(def.kind).map_or(0, |m| {
        let energy_in = |p: &&fs_unitops::unit::Port| p.kind == PortKind::Energy && p.side == Side::Inlet;
        m.ports.iter().filter(energy_in).count()
    });
    let energy_in = vec![None; energy_ports];
    let mut hint = UnitHint::default();
    let mut input = UnitInput {
        fluid: fs.fluid,
        inlets,
        energy_in: &energy_in,
        hint: &mut hint,
        p_atm: fs.p_atm,
        pass: Pass::Final,
    };
    let mut out = unit.solve(&mut input)?;
    balance::material(&input, &out)?;
    let report = unit.report(&input, &out);
    notices.append(&mut out.notices);
    Ok((out.outlets, UnitOutcome::Solved { report, notices }))
}

#[cfg(test)]
mod tests;
