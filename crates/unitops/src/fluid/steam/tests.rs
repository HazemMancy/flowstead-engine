use super::*;

fn fluid() -> SteamFluid {
    SteamFluid::new("Water".into())
}

/// cp0 / R of the ideal gas in IAPWS-95 (IAPWS R6-95(2018), Eq. 5 and Table 1), an equation of its own beside IF97's.
fn iapws95_cp0(t: f64) -> f64 {
    const TERMS: [(f64, f64); 5] = [
        (0.012_436, 1.287_289_67),
        (0.973_15, 3.537_342_22),
        (1.279_50, 7.740_737_08),
        (0.969_56, 9.244_377_96),
        (0.248_73, 27.507_510_5),
    ];
    let tau = 647.096 / t;
    let einstein: f64 = TERMS
        .iter()
        .map(|&(n, g)| {
            let e = fs_numerics::math::exp(-g * tau);
            n * (g * tau) * (g * tau) * e / ((1.0 - e) * (1.0 - e))
        })
        .sum();
    4.006_32 + einstein
}

/// The limit, 0.05 % of cp0, was fixed before the first run.
#[test]
fn ideal_gas_gamma_is_that_of_iapws_95() {
    for t in [300.0, 500.0, 1000.0] {
        let cp = iapws95_cp0(t);
        let ours = ideal_cp_over_r(t);
        println!("{t} K: cp0/R {ours:.6}, IAPWS-95 {cp:.6}, {:+.2e}", ours / cp - 1.0);
        assert!((ours / cp - 1.0).abs() < 5e-4, "{t}: {ours} {cp}");
        let g = fluid().ideal_gas_gamma(t, &[1.0]).unwrap();
        assert!((g - ours / (ours - 1.0)).abs() < 1e-15);
        // Region 2 itself at a pressure where the residual part is gone.
        let p = if97::region2(t, 1e-3);
        assert!((p.cp / if97::R / ours - 1.0).abs() < 1e-7, "{t}");
    }
    assert!(fluid().ideal_gas_gamma(1100.0, &[1.0]).is_err());
}

#[test]
fn one_phase_of_a_wet_steam_keeps_its_bits() {
    let f = fluid();
    let s = f.flash(StateSpec::PVf { p: 1e6, vf: 0.3 }, &[1.0], None).unwrap();
    assert_eq!(s.phases.len(), 2);
    for k in 0..2 {
        let one = f.phase_as_state(&s, &[k]).unwrap();
        assert_eq!(one.phases[0].data, s.phases[k].data);
        assert_eq!(one.phases[0].key, s.phases[k].key);
        assert_eq!(one.h.clone().unwrap().to_bits(), s.phases[k].data.h().to_bits());
        assert_eq!((one.t.to_bits(), one.p.to_bits()), (s.t.to_bits(), s.p.to_bits()));
    }
    assert_eq!(f.phase_as_state(&s, &[0, 1]).unwrap(), s);
    assert!(f.phase_as_state(&s, &[2]).is_err() && f.phase_as_state(&s, &[]).is_err());
}

#[test]
fn bubble_pressure_critical_pressure_and_reference() {
    let f = fluid();
    let p = f.bubble_pressure(373.15, &[1.0]).unwrap();
    assert!((p - 101_418.0).abs() < 10.0, "{p}");
    assert!(f.bubble_pressure(700.0, &[1.0]).is_err());
    assert_eq!(f.critical_pressure(0), Some(22.064e6));
    assert_eq!(f.reference_enthalpy(&[1.0]), Ok(0.0));
}
