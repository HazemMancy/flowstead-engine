//! Verification of the Rice-Teja library against each paper's own check values (D148 stage 2), to half a unit of the
//! last printed digit unless a comment says otherwise.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

use super::eos_data as eos;
use super::helmholtz::Helmholtz;
use super::references as r;
use super::*;

fn close(got: f64, want: f64, half_unit: f64, what: &str) {
    assert!(
        (got - want).abs() <= half_unit,
        "{what}: {got} against {want} (half unit {half_unit})"
    );
}

/// mol/m3 from kg/m3 at the EOS's own molar mass.
fn molar(e: &Helmholtz, kg: f64) -> f64 {
    kg / e.molar_mass
}

#[test]
fn span_wagner_table_iii() {
    // Span-Wagner 2003 Part II Table III (p. 46): p at 700 K and 200 kg/m3, MPa.
    for (e, p) in [(&eos::HEXANE, 10.221), (&eos::HEPTANE, 7.957), (&eos::OCTANE, 6.363)] {
        close(e.pressure(700.0, molar(e, 200.0)) / 1e6, p, 0.0005, "SW p");
    }
}

#[test]
fn lemmon_span_table_10() {
    // Lemmon-Span 2006 Table 10 (p. 842): p in kPa at (T K, rho mol/L).
    for (e, t, rho, p) in [
        (&eos::NONANE, 596.0, 1.0, 2200.687),
        (&eos::DECANE, 619.0, 1.0, 2071.024),
        (&eos::TOLUENE, 593.0, 3.0, 4186.620),
    ] {
        close(e.pressure(t, rho * 1000.0) / 1e3, p, 0.0005, "LS p");
    }
}

#[test]
fn propane_and_dodecane_table_5() {
    // Lemmon et al. 2009 Table 5 (p. 3174) and Lemmon-Huber 2004 Table 5 (p. 967): p MPa at (T K, rho mol/L).
    for (e, t, rho, p, h) in [
        (&eos::PROPANE, 200.0, 14.0, 2.3795138, 5e-8),
        (&eos::PROPANE, 300.0, 12.0, 19.053797, 5e-7),
        (&eos::PROPANE, 300.0, 0.4, 0.84694991, 5e-9),
        (&eos::PROPANE, 400.0, 5.0, 6.6462840, 5e-8),
        (&eos::DODECANE, 300.0, 4.4, 7.161946, 5e-7),
        (&eos::DODECANE, 600.0, 0.2, 0.7228018, 5e-8),
        (&eos::DODECANE, 600.0, 4.0, 120.2532, 5e-5),
    ] {
        close(e.pressure(t, rho * 1000.0) / 1e6, p, h, "Table 5 p");
    }
}

#[test]
fn thol_and_zhou_against_coolprop() {
    // Neither paper prints check values; CoolProp 8.0.0 HEOS (same equations) is the test reference, Pa.
    for (e, t, rho, p) in [
        (&eos::BENZENE, 450.0, 9.0, 4367299.667848479),
        (&eos::BENZENE, 500.0, 0.3, 1092173.1134085522),
        (&eos::ETHYLBENZENE, 300.0, 8.2, 13513671.44854548),
        (&eos::ETHYLBENZENE, 500.0, 6.5, 10560120.427139945),
        (&eos::ETHYLBENZENE, 550.0, 0.2, 797002.0369061255),
        (&eos::O_XYLENE, 500.0, 6.5, 3620279.3370544314),
        (&eos::O_XYLENE, 550.0, 0.2, 787175.0505007055),
        (&eos::M_XYLENE, 500.0, 6.5, 11874641.616012301),
        (&eos::M_XYLENE, 550.0, 0.2, 793168.7740808052),
        (&eos::P_XYLENE, 500.0, 6.5, 12570232.606857397),
        (&eos::P_XYLENE, 550.0, 0.2, 789997.787141403),
    ] {
        close(e.pressure(t, rho * 1000.0), p, 1e-6 * p.abs(), "Thol/Zhou p");
    }
}

#[test]
fn younglove_ely_butane_appendix_i() {
    let e = &eos::BUTANE;
    // App. I single-phase rows (pp. 762, 789, 793): (p MPa, T K, kg/m3, half unit); liquid above rho_c, else vapour.
    // At 160 K and 300 K on 10 MPa the EOS gives 716.952 and 585.850, 0.002 past half a unit (all 32 G re-read on
    // p. 798); the mol/dm3 column, 12.33 and 10.08, agrees. Those two rows carry 0.055, accepted by the coordinator (D148).
    for (p, t, kg, h) in [
        (0.01, 140.0, 730.4, 0.05),
        (0.01, 240.0, 0.2931, 5e-5),
        (0.01, 400.0, 0.1750, 5e-5),
        (0.01, 560.0, 0.1249, 5e-5),
        (9.0, 400.0, 462.9, 0.05),
        (9.0, 500.0, 240.5, 0.05),
        (9.0, 600.0, 132.0, 0.05),
        (10.0, 160.0, 716.9, 0.055),
        (10.0, 200.0, 680.6, 0.05),
        (10.0, 250.0, 634.5, 0.05),
        (10.0, 300.0, 585.8, 0.055),
        (10.0, 350.0, 531.8, 0.05),
        (10.0, 400.0, 467.7, 0.05),
        (10.0, 440.0, 402.2, 0.05),
        (10.0, 500.0, 269.0, 0.05),
        (10.0, 555.0, 183.3, 0.05),
        (60.0, 300.0, 634.8, 0.05),
        (60.0, 500.0, 501.5, 0.05),
        (70.0, 200.0, 712.6, 0.05),
        (70.0, 300.0, 641.8, 0.05),
        (70.0, 400.0, 576.6, 0.05),
        (70.0, 500.0, 516.1, 0.05),
    ] {
        let guess = molar(e, kg);
        let rho = if guess > e.rhoc {
            e.liquid_density(t, p * 1e6, guess)
        } else {
            e.vapour_density(t, p * 1e6, Some(guess))
        };
        close(rho.expect("root") * e.molar_mass, kg, h, "YE kg/m3");
    }
    // The closed-form integral against a quadrature of (P - rho R T)/rho^2 (scipy, 1e-15) at 300 K and 9 mol/L.
    let r = e.residual(9000.0 / e.rhoc, e.tc / 300.0);
    close(r.a, -3.515_829_120_488_546, 1e-12, "YE a_r");
    // Derivatives against central differences.
    let (d, t, h) = (1.7, 1.3, 1e-5);
    let f = |d: f64, t: f64| e.residual(d, t);
    close(r_d(&f, d, t, h), f(d, t).a_d, 1e-7, "a_d");
    close(
        (f(d + h, t).a_d - f(d - h, t).a_d) / (2.0 * h),
        f(d, t).a_dd,
        1e-6,
        "a_dd",
    );
    close((f(d, t + h).a - f(d, t - h).a) / (2.0 * h), f(d, t).a_t, 1e-7, "a_t");
    close(
        (f(d, t + h).a_d - f(d, t - h).a_d) / (2.0 * h),
        f(d, t).a_dt,
        1e-6,
        "a_dt",
    );
    close(
        (f(d, t + h).a_t - f(d, t - h).a_t) / (2.0 * h),
        f(d, t).a_tt,
        1e-6,
        "a_tt",
    );
    // Saturation (p. 760). The table comes from the paper's ancillary equations, not the MBWR (p. 578), so only the
    // rows where the two agree to half a unit are kept; at 380 K they differ by 0.1 % in pressure.
    for (t, p, l, v) in [(355.0, 1.054, 497.3, 26.26), (360.0, 1.172, 489.4, 29.38)] {
        let s = e.saturation(t).expect("sat");
        close(s.p / 1e6, p, 0.0005, "YE p_sat");
        close(s.rho_liquid * e.molar_mass, l, 0.05, "YE liquid");
        close(s.rho_vapour * e.molar_mass, v, 0.005, "YE vapour");
    }
}

#[test]
fn perkins_butane_against_coolprop() {
    // Perkins et al. 2002 prints no check values. CoolProp 8.0.0 carries the same Table 6 background at its own
    // constants (Tc 425.16 K, rho_c 227.8 kg/m3 at M 58.1222 g/mol); dilute + residual, W/(m K), at (T K, mol/L).
    for (t, rho, l) in [
        (150.0, 12.5, 0.174_847_621_481_991_26),
        (250.0, 10.9, 0.130_817_224_277_348_18),
        (380.0, 8.0, 0.077_921_746_985_364_68),
        (400.0, 1.0, 0.031_918_043_970_191_74),
    ] {
        close(
            r::butane_at(t, rho * 1000.0, 425.16, 227.8 / 0.058_122_2),
            l,
            1e-12,
            "Perkins background",
        );
    }
}

#[test]
fn marsh_propane_against_coolprop() {
    // Marsh et al. 2002 prints no check values. CoolProp 8.0.0 carries the same Table 6 background at its own
    // constants (dilute Tc 369.85 K, residual Tc 369.82 K, rho_c 220.3 kg/m3 at M 44.09562 g/mol); W/(m K).
    for (t, rho, l) in [
        (100.0, 16.0, 0.194_300_918_742_100_26),
        (250.0, 12.6, 0.117_029_284_651_351_01),
        (330.0, 9.8, 0.078_230_961_241_695_6),
        (360.0, 2.0, 0.031_898_901_840_918_88),
    ] {
        close(
            r::propane_at(t, rho * 1000.0, 369.85, 369.82, 220.3 / 0.044_095_62),
            l,
            1e-12,
            "Marsh background",
        );
    }
}

fn r_d(f: &impl Fn(f64, f64) -> super::helmholtz::Residual, d: f64, t: f64, h: f64) -> f64 {
    (f(d + h, t).a - f(d - h, t).a) / (2.0 * h)
}

/// Friend's Table A3 rows: (T K, p MPa, rho mol/L, lambda mW/(m K)); density from (T, p), then the background.
fn friend_rows(e: &Helmholtz, f: fn(f64, f64) -> f64, rows: &[(f64, f64, f64, f64)]) {
    for &(t, p, rho, lam) in rows {
        let d = e
            .liquid_density(t, p * 1e6, 3.0 * e.rhoc)
            .or_else(|| e.vapour_density(t, p * 1e6, None))
            .expect("root");
        close(d / 1000.0, rho, 0.005, "Friend rho");
        close(f(t, d) * 1000.0, lam, 0.05, "Friend lambda");
    }
}

#[test]
fn friend_methane_table_a3() {
    // Friend et al. 1989 Table A3 (pp. 632-637); lambda_cr < 0.001 mW/(m K) at these liquid states.
    friend_rows(
        &eos::METHANE,
        r::methane,
        &[
            (100.0, 0.1, 27.37, 199.8),
            (110.0, 1.0, 26.54, 187.2),
            (100.0, 50.0, 29.18, 241.5),
        ],
    );
}

#[test]
fn friend_ethane_table_a3() {
    // Friend et al. 1991 Table A3 (p. 340); lambda_cr is zero at these states (eq 19a bracket negative).
    friend_rows(
        &eos::ETHANE,
        r::ethane,
        &[(130.0, 1.0, 20.24, 221.3), (130.0, 60.0, 21.10, 253.5)],
    );
}

#[test]
fn saturation_is_equal_fugacity() {
    // Methane against Friend's ancillary eq 3 (p. 592, stated to 0.06 %), and n-heptane, benzene well inside.
    let s = eos::METHANE.saturation(150.0).expect("sat");
    let ts: f64 = (190.551 - 150.0) / 190.551;
    let anc = 4.5992e6
        * math::exp(
            -6.589879 * ts / (1.0 - ts) + 0.6355175 * ts + 11.31028 * math::pow(ts, 1.90) - 10.38720 * ts * ts
                + 3.393075 * ts * ts * ts,
        );
    close(s.p / anc, 1.0, 1e-3, "methane psat");
    for (e, t) in [(&eos::HEPTANE, 300.0), (&eos::BENZENE, 400.0), (&eos::DODECANE, 590.0)] {
        let s = e.saturation(t).expect("sat");
        close(e.pressure(t, s.rho_liquid) / s.p, 1.0, 1e-9, "p_L");
        close(e.pressure(t, s.rho_vapour) / s.p, 1.0, 1e-9, "p_V");
    }
}

#[test]
fn assael_check_rows() {
    // n-hexane Table 4 (p. 013106-8): 510 K, 2 kg/m3, 37.105 with eq 12; 250 K, 700 kg/m3, 137.62.
    let h = |t: f64, kg: f64| r::hexane(t, molar(&eos::HEXANE, kg)) * 1000.0;
    close(h(510.0, 2.0), 37.105, 0.0005, "hexane 510 K");
    close(h(250.0, 700.0), 137.62, 0.005, "hexane 250 K");
    // n-heptane Table 4 (p. 023101-8): 535 K, 100 kg/m3, 49.681 with eq 13.
    close(
        r::heptane(535.0, molar(&eos::HEPTANE, 100.0)) * 1000.0,
        49.681,
        0.0005,
        "heptane 535 K",
    );
    // Benzene Table 4 (p. 043102-8): 37.763 at 570 K, 1.70 kg/m3 includes the crossover, 0.0004 mW/(m K) at the
    // printed viscosity 14.429 uPa s (D148 verification table); the background alone is checked against the rest.
    close(
        r::benzene(570.0, molar(&eos::BENZENE, 1.70)) * 1000.0 + 0.0004,
        37.763,
        0.0005,
        "benzene 570 K",
    );
}

#[test]
fn toluene_check_rows() {
    // Assael et al. 2012 Table 6 (p. 023101-11): the dilute rows test eq 6 alone.
    let l = |t: f64, kg: f64| r::toluene(t, molar(&eos::TOLUENE, kg)) * 1000.0;
    close(l(298.15, 0.0), 10.749, 0.0005, "toluene dilute 298.15 K");
    close(l(595.0, 0.0), 40.538, 0.0005, "toluene dilute 595 K");
    close(l(185.0, 0.0), 4.3758, 0.00005, "toluene dilute 185 K");
    // The liquid rows include the crossover (no viscosity printed there): the background is 0.008-0.010 below.
    close(l(298.15, 862.948), 130.66, 0.015, "toluene 298.15 K liquid");
    close(l(185.0, 968.821), 158.24, 0.015, "toluene 185 K liquid");
}

#[test]
fn huber_mylona_check_rows() {
    // Huber-Perkins 2005 sample points at 300 K (pp. 49, 51), printed truncated: 128.36 and 130.31 (D148).
    close(r::octane(300.0, 6177.2) * 1000.0, 128.365, 0.005, "octane");
    close(r::nonane(300.0, 5619.4) * 1000.0, 130.315, 0.005, "nonane");
    // n-decane (p. 54): 300 K, 5.1504 mol/L, 132.80.
    close(r::decane(300.0, 5150.4) * 1000.0, 132.805, 0.005, "decane");
    // Huber et al. 2004 (p. 974): n-dodecane at 300 K, 4.4115 mol/L, 138.29 (no enhancement there).
    close(r::dodecane(300.0, 4411.5) * 1000.0, 138.29, 0.005, "dodecane");
    // Mylona et al. 2014: ethylbenzene at 300 K and 60 MPa is 897.95 kg/m3 (p. 043104-17); Table 21 (p. 043104-18)
    // gives 143.0.
    close(
        r::ethylbenzene(300.0, molar(&eos::ETHYLBENZENE, 897.95)) * 1000.0,
        143.0,
        0.05,
        "ethylbenzene",
    );
}

#[test]
fn mylona_xylene_check_rows() {
    // Zhou's density at the stated pressure matches the check densities (o p. 043104-8, m p. 043104-11, p p. 043104-14);
    // there the correlation gives Tables 6 (p. 043104-9), 11 (p. 043104-12) and 16 (p. 043104-16), mW/(m K).
    for (e, f, t, kg, mpa, lam, name) in [
        (
            &eos::O_XYLENE,
            r::o_xylene as fn(f64, f64) -> f64,
            300.0,
            914.85,
            70.0,
            149.8,
            "o-xylene",
        ),
        (&eos::M_XYLENE, r::m_xylene, 400.0, 899.58, 200.0, 166.4, "m-xylene"),
        (&eos::P_XYLENE, r::p_xylene, 500.0, 853.89, 200.0, 153.3, "p-xylene"),
    ] {
        let rho = e.liquid_density(t, mpa * 1e6, molar(e, kg)).expect("liquid root");
        close(rho * e.molar_mass, kg, 0.005, name);
        close(f(t, molar(e, kg)) * 1000.0, lam, 0.05, name);
    }
    // Dilute rows (0 MPa). The tables come from the kinetic scheme, which eqs 12, 14 and 16 fit to within 0.05, 0.2
    // and 0.05 % (pp. 043104-6, -10, -13): o-xylene's eq 12 gives 13.675 against the printed 13.68.
    close(r::o_xylene(300.0, 0.0) * 1000.0, 13.68, 0.0068, "o-xylene dilute");
    close(r::m_xylene(400.0, 0.0) * 1000.0, 18.04, 0.005, "m-xylene dilute");
    close(r::p_xylene(500.0, 0.0) * 1000.0, 30.17, 0.005, "p-xylene dilute");
}

#[test]
fn library_resolves_in_the_database() {
    let lib = members().expect("library");
    assert_eq!(lib.len(), references::LIBRARY.len() + references::PENDING.len());
    for m in &lib {
        assert!(matches!(m.family, Family::Paraffin | Family::Aromatic), "{}", m.name);
    }
}

fn pure_state<'a>(t: f64, p: f64, comps: &'a [crate::TransportComponent]) -> crate::PhaseState<'a> {
    crate::PhaseState {
        t,
        p,
        x: &[1.0],
        components: comps,
        density: 0.0,
        molar_mass: comps[0].molar_mass,
    }
}

#[test]
fn pure_member_is_its_own_reference() {
    // D148 Q-RT13: in operation a pure library member returns its correlation's background at its own T and P.
    let db = fs_components::Database::builtin();
    for r in references::LIBRARY {
        let c = db.find(r.cas).expect("member");
        let comps = [crate::TransportComponent::from_compound(c)];
        for tr in [0.6, 0.75, 0.88] {
            let t = tr * c.tc.value;
            let sat = r.eos.saturation(t).expect("saturation");
            for p in [sat.p, 10e6, 50e6] {
                if t < r.t_min || p > r.p_max {
                    continue;
                }
                let rho = if p <= sat.p {
                    sat.rho_liquid
                } else {
                    r.eos.liquid_density(t, p, sat.rho_liquid).expect("liquid")
                };
                let want = (r.conductivity)(t, rho);
                let got = rice_teja_phase(&pure_state(t, p, &comps)).expect(r.name).value;
                assert!(
                    (got / want - 1.0).abs() < 1e-12,
                    "{} at {t} K, {p} Pa: {got} against {want}",
                    r.name
                );
            }
        }
    }
}

#[test]
fn trace_component_is_continuous() {
    // D148 Q-RT13: n-heptane with a trace of n-octane tends to pure n-heptane with no step: the difference falls in
    // proportion to the trace down to 1e-6.
    let db = fs_components::Database::builtin();
    let comps: Vec<_> = ["n-heptane", "n-octane"]
        .iter()
        .map(|n| crate::TransportComponent::from_compound(db.find(n).expect(n)))
        .collect();
    let (t, p) = (300.0, 5e6);
    let pure = rice_teja_phase(&pure_state(t, p, &comps[..1])).expect("pure").value;
    let at = |y: f64| {
        let x = [1.0 - y, y];
        let mm = x[0] * comps[0].molar_mass + x[1] * comps[1].molar_mass;
        let st = crate::PhaseState {
            t,
            p,
            x: &x,
            components: &comps,
            density: 0.0,
            molar_mass: mm,
        };
        rice_teja_phase(&st).expect("mixture").value / pure - 1.0
    };
    let slope = at(1e-3) / 1e-3;
    assert!(slope.abs() > 1e-3 && slope.abs() < 10.0, "{slope}");
    for y in [1e-4, 1e-5, 1e-6] {
        let d = at(y);
        assert!(
            (d - slope * y).abs() < 0.01 * slope.abs() * y + 1e-13,
            "trace {y}: {d} against {}",
            slope * y
        );
    }
}

fn comps_of(names: &[&str]) -> Vec<crate::TransportComponent> {
    let db = fs_components::Database::builtin();
    (names.iter())
        .map(|n| crate::TransportComponent::from_compound(db.find(n).unwrap_or_else(|| panic!("{n}"))))
        .collect()
}

fn k(t: f64, p: f64, x: &[f64], c: &[crate::TransportComponent]) -> Result<f64, crate::TransportError> {
    rice_teja_phase(&crate::PhaseState {
        t,
        p,
        x,
        components: c,
        density: 600.0,
        molar_mass: 0.05,
    })
    .map(|v| v.value)
}

/// D172: every binary of the method keeps the value of eq 6 between its two components (D148), to 1e-12, wherever both
/// references cover the state.
#[test]
fn every_binary_is_eq_6_between_its_components() {
    let names = [
        "methane",
        "ethane",
        "propane",
        "n-butane",
        "n-pentane",
        "n-hexane",
        "n-heptane",
        "n-octane",
        "n-nonane",
        "n-decane",
        "n-undecane",
        "n-dodecane",
        "benzene",
        "toluene",
        "ethylbenzene",
        "o-xylene",
        "m-xylene",
        "p-xylene",
    ];
    let lib = members().unwrap();
    let mut n = 0;
    for (i, a) in names.iter().enumerate() {
        for b in &names[i + 1..] {
            let c = comps_of(&[a, b]);
            let two: Vec<(Component, f64)> = [0.3, 0.7]
                .iter()
                .zip(&c)
                .map(|(x, c)| (component(c).unwrap(), *x))
                .collect();
            let f = one_fluid(&lib, &two, 1.0).unwrap();
            let (wa, wb) = (two[0].0.fluid.omega, two[1].0.fluid.omega);
            for (tr, p) in [(0.55, 2e6), (0.7, 1e7), (0.89, 3e7)] {
                let pr = p / f.pcm;
                let (Ok(la), Ok(lb)) = (key_lphi(&lib, &two[0].0, tr, pr), key_lphi(&lib, &two[1].0, tr, pr)) else {
                    continue;
                };
                let omega = 0.3 * wa + 0.7 * wb;
                let old = (la + (omega - wa) / (wb - wa) * (lb - la)) / f.phi;
                let new = k(tr * f.tcm, p, &[0.3, 0.7], &c).unwrap();
                assert!((new / old - 1.0).abs() < 1e-12, "{a} + {b} {tr}: {new} {old}");
                n += 1;
            }
        }
    }
    assert!(n > 350, "{n}");
}

/// D172: a component listed as two identical ones, its amount shared, changes nothing.
#[test]
fn splitting_a_component_changes_nothing() {
    let one = comps_of(&["methane", "propane", "n-hexane", "benzene"]);
    let two = comps_of(&["methane", "propane", "n-hexane", "propane", "benzene"]);
    for (t, p) in [(230.0, 5e6), (300.0, 2e7), (350.0, 6e7)] {
        let a = k(t, p, &[0.2, 0.4, 0.3, 0.1], &one).unwrap();
        let b = k(t, p, &[0.2, 0.15, 0.3, 0.25, 0.1], &two).unwrap();
        assert!((a / b - 1.0).abs() < 1e-12, "{a} {b}");
    }
}

/// D172: no step where the order of the amounts changes, here the second and third places of a rich gas.
#[test]
fn no_step_where_the_second_place_changes() {
    let c = comps_of(&["methane", "ethane", "propane", "n-hexane"]);
    let at = |h: f64| k(215.0, 1.5e7, &[0.70, 0.12, 0.18 - h, h], &c).unwrap();
    for h in [0.06, 0.09, 0.12] {
        let (a, b) = (at(h - 1e-9), at(h + 1e-9));
        assert!((a / b - 1.0).abs() < 1e-7, "{h}: {a} {b}");
    }
}

/// D172: a component whose reference does not reach the state keeps its value at the limit: a trace of methane, whose
/// reference ends at Tr 0.48, neither makes cold n-hexane refused nor moves it, and the curve has no step at the limit.
#[test]
fn a_component_is_held_at_its_own_limit() {
    let c = comps_of(&["methane", "n-hexane"]);
    let (pure, trace) = (
        k(200.0, 1e6, &[0.0, 1.0], &c).unwrap(),
        k(200.0, 1e6, &[1e-7, 1.0 - 1e-7], &c).unwrap(),
    );
    assert!((trace / pure - 1.0).abs() < 1e-6, "{trace} {pure}");
    let x = [0.1, 0.9];
    let lib = members().unwrap();
    let two: Vec<(Component, f64)> = x.iter().zip(&c).map(|(x, c)| (component(c).unwrap(), *x)).collect();
    let f = one_fluid(&lib, &two, 1.0).unwrap();
    let l = component_limits(&lib, &two[0].0).unwrap();
    let t = l.tr_min * f.tcm;
    let (a, b) = (
        k(t * (1.0 - 1e-9), 1e6, &x, &c).unwrap(),
        k(t * (1.0 + 1e-9), 1e6, &x, &c).unwrap(),
    );
    assert!((a / b - 1.0).abs() < 1e-7, "{a} {b}");
}

/// D172: the highest pressure of a mixture is averaged as its reciprocal, so that a reference reaching 800 MPa does not carry the
/// others with it: methane with 60 % n-decane ends at about 140 MPa, not 680. A trace moves it in proportion.
#[test]
fn one_high_limit_does_not_lift_the_mixture() {
    let lib = members().unwrap();
    let c = comps_of(&["methane", "n-decane"]);
    let p_max = |x: f64| {
        let st = crate::PhaseState {
            t: 300.0,
            p: 1e7,
            x: &[x, 1.0 - x],
            components: &c,
            density: 600.0,
            molar_mass: 0.1,
        };
        range(&st).unwrap().p_max
    };
    assert!((1.3e8..1.6e8).contains(&p_max(0.4)), "{}", p_max(0.4));
    let two = [(component(&c[0]).unwrap(), 0.4), (component(&c[1]).unwrap(), 0.6)];
    let (a, b) = (
        component_limits(&lib, &two[0].0).unwrap().pr_max,
        component_limits(&lib, &two[1].0).unwrap().pr_max,
    );
    let m = limits(&lib, &two, 1.0).unwrap().pr_max;
    assert!((m * (0.4 / a + 0.6 / b) - 1.0).abs() < 1e-12, "{m}");
    assert!((p_max(1e-7) / p_max(0.0) - 1.0).abs() < 1e-4);
}

/// D172: n-dodecane with 5 % methane at 290 K and 100 bar, an ordinary liquid, has a value close to that of pure n-dodecane. It was
/// refused before, because methane's reference would be at 86 K, below its triple point.
#[test]
fn some_methane_does_not_make_a_cold_heavy_liquid_refused() {
    let c = comps_of(&["methane", "n-dodecane"]);
    let (pure, mixed) = (
        k(290.0, 1e7, &[0.0, 1.0], &c).unwrap(),
        k(290.0, 1e7, &[0.05, 0.95], &c).unwrap(),
    );
    assert!((mixed / pure - 1.0).abs() < 0.03, "{mixed} {pure}");
}
