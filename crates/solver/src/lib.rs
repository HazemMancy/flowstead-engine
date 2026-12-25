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
use fs_unitops::unit::{Connected, ObjectKind, Pass, PortKind, Report, Side, UnitError, UnitHint, UnitInput, UnitOp};
use std::fmt;

/// What the solver calculates for one object of the request.
#[derive(Debug)]
pub enum Object {
    /// A material stream that nothing feeds and whose specifications could be read.
    Feed(Feed),
    /// A unit, or why it cannot be one.
    Unit(ObjectKind, Result<Box<dyn UnitOp>, UnitError>),
    /// Nothing by itself: a unit's outlet, an energy stream, a relief valve.
    Other,
}

#[derive(Debug)]
pub struct Flowsheet<'a> {
    pub fluid: &'a dyn Fluid,
    /// In the order of the request; every index below is a place in this list.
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

/// What was calculated, by object. What has nothing was not reached.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Solution {
    pub streams: Vec<Option<StreamState>>,
    pub failed_feeds: Vec<(usize, FluidError)>,
    pub units: Vec<Option<UnitOutcome>>,
    /// The outlets of the units in the order they were calculated.
    pub outlets: Vec<usize>,
    pub timed_out: bool,
}

/// Solves what can be solved: the feeds, then the units in the order of the graph. A failure stays with its object and with what
/// depends on it.
pub fn solve(fs: &Flowsheet, o: &SolveOptions) -> Solution {
    let n = fs.objects.len();
    let mut s = Solution {
        streams: vec![None; n],
        units: vec![None; n],
        ..Solution::default()
    };
    let late = || o.deadline.is_some_and(|d| d());
    for &i in &fs.graph.feeds {
        let Object::Feed(feed) = &fs.objects[i] else {
            continue;
        };
        if late() {
            s.timed_out = true;
            return s;
        }
        match feed.solve(fs.fluid) {
            Ok(st) => s.streams[i] = Some(st),
            Err(e) => s.failed_feeds.push((i, e)),
        }
    }
    for &i in &fs.graph.order {
        let (Object::Unit(kind, unit), Some(at)) = (&fs.objects[i], &fs.graph.units[i]) else {
            continue;
        };
        // The graph's order supposes that every unit succeeds; behind one that did not, there is no inlet.
        if at.inlets.iter().flatten().any(|&k| s.streams[k].is_none()) {
            continue;
        }
        if late() {
            s.timed_out = true;
            return s;
        }
        let inlets: Vec<Option<&StreamState>> = at
            .inlets
            .iter()
            .map(|k| k.and_then(|k| s.streams[k].as_ref()))
            .collect();
        let result = match unit {
            Ok(u) => run(fs, *kind, u.as_ref(), at, &inlets),
            Err(e) => Err(e.clone()),
        };
        s.units[i] = Some(match result {
            Ok((outlets, outcome)) => {
                for (stream, k) in outlets.into_iter().zip(&at.outlets) {
                    if let (Some(stream), Some(k)) = (stream, *k) {
                        s.outlets.push(k);
                        s.streams[k] = Some(stream);
                    }
                }
                outcome
            }
            Err(e) => UnitOutcome::Failed(e),
        });
    }
    s
}

/// Whether a unit whose energy balance does not close is an error. `false` until the energy flash finds the state across every jump of
/// h(T) (D192; task M6-1D): this one line turns the check on.
const ASSERT_ENERGY: bool = false;

type Outlets = Vec<Option<StreamState>>;

fn run(
    fs: &Flowsheet,
    kind: ObjectKind,
    unit: &dyn UnitOp,
    at: &graph::UnitStreams,
    inlets: &[Option<&StreamState>],
) -> Result<(Outlets, UnitOutcome), UnitError> {
    let connected = Connected {
        inlets: at.inlets.iter().map(Option::is_some).collect(),
        outlets: at.outlets.iter().map(Option::is_some).collect(),
    };
    let mut notices = unit.check(&connected, fs.fluid)?;
    // Energy streams come with task M6-2.
    let energy_ports = registry::module(kind).map_or(0, |m| {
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
    if ASSERT_ENERGY {
        balance::energy(&input, &out)?;
    }
    let report = unit.report(&input, &out);
    notices.append(&mut out.notices);
    Ok((out.outlets, UnitOutcome::Solved { report, notices }))
}

#[cfg(test)]
mod tests;
