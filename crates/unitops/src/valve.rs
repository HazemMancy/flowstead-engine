//! Valve (docs/M6-DESIGN.md 7.6; D71): isenthalpic, the outlet by one PH flash at the outlet pressure.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Built: the outlet. The valve coefficient and the rule for two pressures that disagree (S3) come with task M6-2; until then
//! `outletPressure` goes before `pressureDrop`.

use crate::fluid::{FluidError, StateSpec};
use crate::registry::Module;
use crate::spec::{SpecError, SpecSet};
use crate::stream::StreamState;
use crate::unit::{Port, Report, UnitDef, UnitError, UnitInput, UnitOp, UnitOutput};

pub const MODULE: Module = Module {
    task: "M6-1B",
    built: true,
    ports: &[Port::inlet(0, "inlet"), Port::outlet(0, "outlet")],
    takes: &["outletPressure", "pressureDrop"],
    build,
};

#[derive(Debug, Clone)]
struct Valve {
    specs: SpecSet,
}

fn build(def: &UnitDef) -> Result<Box<dyn UnitOp>, UnitError> {
    Ok(Box::new(Valve {
        specs: def.specs.clone(),
    }))
}

impl Valve {
    fn outlet_pressure(&self, p_in: f64) -> Result<f64, SpecError> {
        let p = match (self.specs.get("outletPressure"), self.specs.get("pressureDrop")) {
            (Some(p), _) => p,
            (None, Some(dp)) => p_in - dp,
            (None, None) => {
                return Err(SpecError::TooFew(
                    "the valve needs outletPressure or pressureDrop".into(),
                ));
            }
        };
        if p.is_finite() && p > 0.0 && p <= p_in {
            Ok(p)
        } else {
            Err(SpecError::Value(format!(
                "outlet pressure {p} Pa is not between 0 and the inlet's {p_in} Pa"
            )))
        }
    }
}

fn inlet<'a>(i: &'a UnitInput) -> Result<&'a StreamState, UnitError> {
    i.inlets
        .first()
        .and_then(Option::as_ref)
        .ok_or_else(|| UnitError::Infeasible("no stream on port 0 (inlet)".into()))
}

impl UnitOp for Valve {
    fn keys(&self) -> &'static [&'static str] {
        &["outletPressure", "pressureDrop"]
    }

    fn solve(&self, i: &mut UnitInput) -> Result<UnitOutput, UnitError> {
        let feed = inlet(i)?;
        let p = self.outlet_pressure(feed.p())?;
        let out = match feed {
            StreamState::Empty { t, .. } => StreamState::Empty { t: *t, p },
            StreamState::Flowing { flow, state } => {
                let h = state.h.clone().map_err(FluidError::NoEnergy)?;
                StreamState::new(*flow, i.fluid.flash(StateSpec::Ph { p, h }, &state.z, None)?)
            }
        };
        Ok(UnitOutput {
            outlets: vec![Some(out)],
            ..UnitOutput::default()
        })
    }

    fn report(&self, i: &UnitInput, _: &UnitOutput) -> Report {
        let mut r = Report::default();
        if let Ok(p_in) = inlet(i).map(StreamState::p)
            && let Ok(p) = self.outlet_pressure(p_in)
        {
            r.values.insert("outletPressure", p);
            r.values.insert("pressureDrop", p_in - p);
        }
        r
    }

    fn specs_mut(&mut self) -> &mut SpecSet {
        &mut self.specs
    }
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;
    use crate::example;
    use crate::fluid::Fluid;
    use crate::fluid::steam::SteamFluid;
    use crate::unit::{ObjectKind, Pass, UnitHint};

    fn valve(specs: &[(&str, f64)]) -> Box<dyn UnitOp> {
        let def = UnitDef {
            id: "v".into(),
            kind: ObjectKind::Valve,
            specs: SpecSet::new(specs.iter().map(|(k, v)| ((*k).to_string(), *v)).collect()),
            refs: Default::default(),
            curve: None,
            pipe_sections: Vec::new(),
        };
        crate::registry::build(&def).unwrap()
    }

    fn run(f: &dyn Fluid, v: &dyn UnitOp, feed: StreamState) -> Result<(StreamState, Report), UnitError> {
        let inlets = [Some(feed)];
        let mut i = UnitInput {
            fluid: f,
            inlets: &inlets,
            energy_in: &[],
            hint: &mut UnitHint::default(),
            p_atm: 101_325.0,
            pass: Pass::Final,
        };
        let o = v.solve(&mut i)?;
        crate::balance::material(&i, &o)?;
        crate::balance::energy(&i, &o)?;
        let r = v.report(&i, &o);
        for k in v.keys() {
            assert!(r.values.contains_key(k) ^ r.reasons.contains_key(k), "{k}");
        }
        Ok((o.outlets[0].clone().unwrap(), r))
    }

    const GAS_G: [f64; 4] = [0.90, 0.07, 0.03, 0.0];

    /// docs/M6-DESIGN.md 14.3 (`units1.py`).
    #[test]
    fn example_14_3() {
        let f = example::fluid();
        let feed = example::stream(&f, 100.0, &GAS_G, 313.15, 7e6);
        assert!((feed.state().unwrap().h.clone().unwrap() / -864.856_575 - 1.0).abs() < 1e-8);
        let (out, r) = run(&f, &*valve(&[("outletPressure", 3e6)]), feed.clone()).unwrap();
        assert!((out.t() / 293.641_157 - 1.0).abs() < 1e-8, "{}", out.t());
        assert_eq!(out.flow(), feed.flow());
        assert_eq!(r.values["pressureDrop"], 4e6);
        let (same, _) = run(&f, &*valve(&[("pressureDrop", 4e6)]), feed).unwrap();
        assert_eq!(same, out);
    }

    #[test]
    fn limiting_cases() {
        let eos = example::fluid();
        let steam = SteamFluid::new("Water".into());
        for (f, z, t, p) in [
            (&eos as &dyn Fluid, &GAS_G[..], 313.15, 7e6),
            (&eos, &[0.2, 0.2, 0.3, 0.3][..], 300.0, 3e6),
            (&steam, &[1.0][..], 560.0, 5e6),
            (&steam, &[1.0][..], 430.0, 5e6),
        ] {
            let feed = example::stream(f, 2.0, z, t, p);
            // No drop: the inlet.
            let (o, _) = run(f, &*valve(&[("pressureDrop", 0.0)]), feed.clone()).unwrap();
            assert!((o.t() - t).abs() < 1e-6, "{} {t}", o.t());
            // Two in series equal one.
            let (a, _) = run(f, &*valve(&[("outletPressure", 0.5 * p)]), feed.clone()).unwrap();
            let (b, _) = run(f, &*valve(&[("outletPressure", 0.1 * p)]), a).unwrap();
            let (one, _) = run(f, &*valve(&[("outletPressure", 0.1 * p)]), feed.clone()).unwrap();
            let vf = |s: &StreamState| s.state().unwrap().vapour_fraction;
            assert!((one.t() - b.t()).abs() < 1e-6 && (vf(&one) - vf(&b)).abs() < 1e-8);
            // Zero flow keeps its state; nothing is divided by it.
            let still = example::stream(f, 0.0, z, t, p);
            let (o, _) = run(f, &*valve(&[("outletPressure", 0.1 * p)]), still).unwrap();
            assert_eq!(o.t().to_bits(), one.t().to_bits());
            assert_eq!(o.flow().unwrap().molar, 0.0);
            // No state.
            let (o, _) = run(f, &*valve(&[("pressureDrop", 1e5)]), StreamState::Empty { t, p }).unwrap();
            assert_eq!(o, StreamState::Empty { t, p: p - 1e5 });
        }
        // An ideal gas does not change its temperature: the change falls with the pressure, 1 Pa of drop for 1 Pa of pressure.
        let dt = |p: f64| {
            let feed = example::stream(&eos, 1.0, &GAS_G, 300.0, p);
            let (o, _) = run(&eos, &*valve(&[("outletPressure", 0.5 * p)]), feed).unwrap();
            300.0 - o.t()
        };
        let (high, low) = (dt(1e5), dt(1e3));
        assert!((high / low / 100.0 - 1.0).abs() < 0.01, "{high} {low}");
        assert!(low > 0.0 && low < 5e-3);
    }

    #[test]
    fn refusals() {
        let f = example::fluid();
        let feed = example::stream(&f, 1.0, &GAS_G, 313.15, 7e6);
        let e = |specs: &[(&str, f64)]| run(&f, &*valve(specs), feed.clone()).unwrap_err().to_string();
        assert_eq!(e(&[]), "the valve needs outletPressure or pressureDrop");
        for p in [8e6, 0.0, -1.0, f64::NAN] {
            assert!(e(&[("outletPressure", p)]).contains("is not between 0 and the inlet's 7000000 Pa"));
        }
        assert!(e(&[("pressureDrop", -1.0)]).contains("outlet pressure 7000001 Pa"));
    }
}
