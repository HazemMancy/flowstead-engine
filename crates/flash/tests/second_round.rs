//! D234 (c): flashes that ended without an answer after 50 iterations of Newton, or by an overflow in the
//! extrapolation, have one now; a flash that cannot end is still an error.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
#![allow(clippy::unwrap_used, reason = "test file")]

use fs_components::{ComponentSet, Database};
use fs_flash::{FlashOptions, flash_pt};
use fs_numerics::math;
use fs_thermo::{
    Critical, CubicEos, EosConfig, EosFamily, Helmholtz, HydrocarbonKij, PhaseDerivs, PhaseEval, PhaseLabel,
    PressureEval, Residual, RootChoice, ThermoError, ThermoModel, database_kij,
};

const PR: EosFamily = EosFamily::PengRobinson;
const SRK: EosFamily = EosFamily::Srk;

type State = (EosFamily, &'static [(&'static str, f64)], f64, f64);

/// Not converged after 50 iterations before; from the random states of D234, at K and Pa.
#[rustfmt::skip]
const SLOW: [State; 3] = [
    (PR, &[("Hydrogen sulfide", 0.7164), ("Triethylene glycol", 0.0928), ("N-hexadecane", 0.0028), ("N-butane", 0.1880)], 202.89, 2.7665e5),
    (SRK, &[("Triethylene glycol", 0.7529), ("N-hexadecane", 0.0562), ("N-hexane", 0.0448), ("Methane", 0.0102), ("N-decane", 0.1133), ("Ethane", 0.0226)], 386.74, 4.2735e6),
    (SRK, &[("Diethylene glycol", 0.0362), ("Benzene", 0.0357), ("N-hexane", 0.1539), ("Triethylene glycol", 0.0858), ("Hydrogen sulfide", 0.6884)], 236.75, 4.5984e5),
];

/// "invalid K-value: inf" before: the extrapolation of the substitution overflowed.
#[rustfmt::skip]
const OVERFLOW: State = (SRK, &[("Water", 0.66472), ("Toluene", 0.00093), ("N-eicosane", 0.00039), ("Triethylene glycol", 0.01171), ("N-nonane", 0.03500), ("N-hexadecane", 0.00401), ("N-octane", 0.00780), ("Benzene", 0.07352), ("N-decane", 0.01965), ("Methanol", 0.02873), ("Isopentane", 0.12236), ("N-heptane", 0.01287), ("Nitrogen", 0.01832)], 201.467, 3.2092e6);

fn model((family, feed, ..): State) -> (CubicEos, Vec<f64>) {
    let names: Vec<&str> = feed.iter().map(|f| f.0).collect();
    let sum: f64 = feed.iter().map(|f| f.1).sum();
    let set = ComponentSet::from_names(Database::builtin(), &names).unwrap();
    let base = CubicEos::from_set(&set, family).unwrap();
    let mut config = EosConfig::of(&set, family);
    config.kij = database_kij(&set, HydrocarbonKij::default()).unwrap().matrix;
    let eos = CubicEos::new((0..names.len()).map(|i| base.constants(i)).collect(), config).unwrap();
    (eos, feed.iter().map(|f| f.1 / sum).collect())
}

/// The phases have equal fugacities, sum to the feed and lie below the feed in Gibbs energy.
fn check(eos: &CubicEos, z: &[f64], t: f64, p: f64, phases: &[(f64, Vec<f64>)]) {
    let ln_f = |x: &[f64]| -> Vec<f64> {
        let e = eos.eval(t, p, x, RootChoice::MinGibbs).unwrap();
        x.iter().zip(e.ln_phi).map(|(x, l)| math::ln(*x) + l).collect()
    };
    let gibbs = |x: &[f64]| x.iter().zip(ln_f(x)).map(|(x, f)| x * f).sum::<f64>();
    let first = ln_f(&phases[0].1);
    for (_, x) in phases {
        for (a, b) in ln_f(x).iter().zip(&first) {
            assert!((a - b).abs() < 1e-8);
        }
    }
    for (i, zi) in z.iter().enumerate() {
        assert!((phases.iter().map(|(b, x)| b * x[i]).sum::<f64>() - zi).abs() < 1e-12);
    }
    let split: f64 = phases.iter().map(|(b, x)| b * gibbs(x)).sum();
    assert!(split < gibbs(z) - 1e-6);
}

#[test]
fn a_slow_flash_gets_a_second_round() {
    for s in SLOW {
        let (eos, z) = model(s);
        let f = flash_pt(&eos, s.2, s.3, &z, &FlashOptions::default()).unwrap();
        assert!(f.diagnostics.newton_iterations > 50, "{:?}", f.diagnostics);
        let phases: Vec<_> = f.phases.iter().map(|q| (q.fraction, q.x.clone())).collect();
        assert!(phases.len() > 1);
        check(&eos, &z, s.2, s.3, &phases);
    }
}

#[test]
fn an_overflow_in_the_extrapolation_does_not_end_the_flash() {
    let (eos, z) = model(OVERFLOW);
    let f = flash_pt(&eos, OVERFLOW.2, OVERFLOW.3, &z, &FlashOptions::default()).unwrap();
    let phases: Vec<_> = f.phases.iter().map(|q| (q.fraction, q.x.clone())).collect();
    check(&eos, &z, OVERFLOW.2, OVERFLOW.3, &phases);
}

/// The cubic with derivatives of ln phi far too large, so that every Newton step is far too short. Its answers are
/// right; only the way there is endless. No real mixture is known that needs more than 100 iterations.
struct Stiff(CubicEos);

impl ThermoModel for Stiff {
    fn n_components(&self) -> usize {
        self.0.n_components()
    }
    fn critical(&self, i: usize) -> Critical {
        ThermoModel::critical(&self.0, i)
    }
    fn eval(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseEval, ThermoError> {
        self.0.eval(t, p, x, root)
    }
    fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        let (e, mut d) = self.0.eval_with_derivs(t, p, x, root)?;
        for i in 0..x.len() {
            d.dlnphi_dn[(i, i)] += 1e5;
        }
        Ok((e, d))
    }
    fn residual(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        self.0.residual(t, p, x, root)
    }
    fn pressure(&self, t: f64, v: f64, x: &[f64]) -> Result<PressureEval, ThermoError> {
        self.0.pressure(t, v, x)
    }
    fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        self.0.helmholtz(t, v, n)
    }
    fn covolume(&self, x: &[f64]) -> f64 {
        self.0.covolume(x)
    }
    fn label(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<PhaseLabel, ThermoError> {
        ThermoModel::label(&self.0, t, p, x, root)
    }
}

#[test]
fn a_flash_without_an_answer_after_the_second_round_is_an_error() {
    let state: State = (PR, &[("Methane", 0.5), ("N-decane", 0.5)], 300.0, 2e6);
    let (eos, z) = model(state);
    assert_eq!(
        flash_pt(&eos, state.2, state.3, &z, &FlashOptions::default())
            .unwrap()
            .phases
            .len(),
        2
    );
    let e = flash_pt(&Stiff(eos), state.2, state.3, &z, &FlashOptions::default()).unwrap_err();
    assert_eq!(e.to_string(), "PT flash (Newton) did not converge in 100 iterations");
}
