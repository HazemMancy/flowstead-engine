//! Task M2-2: closed-form ln phi and residual properties against the reference script (VALIDATION V008, V010 to
//! V017), the derived properties of V008, identities, the low-pressure limit, and V006 (b) against HYSYS.
#![allow(
    clippy::unwrap_used,
    clippy::panic,
    clippy::float_cmp,
    clippy::excessive_precision,
    reason = "test file; constants as the docs print them"
)]

use fs_components::{ComponentSet, Database};
use fs_numerics::consts::R;
use fs_thermo::ideal::Basis;
use fs_thermo::{CubicConstants, CubicEos, CubicPackage, EosConfig, EosFamily, RootChoice, derived};

fn k(name: &str) -> CubicConstants {
    let (tc, pc, omega) = match name {
        "methane" => (190.564, 4_599_200.0, 0.01142),
        "ethane" => (305.322, 4_872_200.0, 0.0995),
        "propane" => (369.89, 4_251_200.0, 0.1521),
        "n-butane" => (425.125, 3_796_000.0, 0.201),
        "carbon dioxide" => (304.1282, 7_377_300.0, 0.22394),
        "nitrogen" => (126.192, 3_395_800.0, 0.0372),
        _ => panic!("{name}"),
    };
    CubicConstants {
        tc,
        pc,
        omega,
        water: false,
    }
}

fn pure(family: EosFamily, name: &str) -> CubicEos {
    CubicEos::new(vec![k(name)], EosConfig::new(family, 1)).unwrap()
}

fn close(a: f64, b: f64, rel: f64) -> bool {
    (a - b).abs() <= rel * b.abs()
}

/// V008, V010 to V015: Z, ln phi, H^r, S^r, Cp^r, Cv^r (PR), 1e-8 relative.
#[test]
fn v008_v015_residual_properties() {
    let cases = [
        (
            "methane",
            300.0,
            5e6,
            [
                0.9018278227,
                -0.1038378299,
                -902.357957,
                -2.14450410,
                5.66931949,
                0.59911316,
            ],
        ),
        (
            "methane",
            200.0,
            5e6,
            [
                0.5234362129,
                -0.4037938020,
                -2526.344397,
                -9.27439351,
                75.19871352,
                1.75858913,
            ],
        ),
        (
            "methane",
            250.0,
            10e6,
            [
                0.6693885210,
                -0.3702189821,
                -2697.194890,
                -7.71060767,
                29.56015597,
                1.91512043,
            ],
        ),
        (
            "ethane",
            300.0,
            3e6,
            [
                0.7065514929,
                -0.2653309822,
                -2211.877688,
                -5.16684110,
                21.85644224,
                1.27874434,
            ],
        ),
        (
            "propane",
            350.0,
            1e6,
            [
                0.8883133697,
                -0.1080198446,
                -952.722890,
                -1.82393844,
                5.04778994,
                0.51745837,
            ],
        ),
        (
            "carbon dioxide",
            320.0,
            10e6,
            [
                0.3905871799,
                -0.5044664208,
                -6854.805249,
                -17.22689921,
                227.64985409,
                6.03565951,
            ],
        ),
        (
            "nitrogen",
            150.0,
            5e6,
            [
                0.6391034741,
                -0.3551261844,
                -1574.784039,
                -7.54587688,
                34.88079923,
                1.83576795,
            ],
        ),
    ];
    for (name, t, p, want) in cases {
        let eos = pure(EosFamily::PengRobinson, name);
        let e = eos.eval(t, p, &[1.0], RootChoice::MinGibbs).unwrap();
        let r = eos.residual(t, p, &[1.0], RootChoice::MinGibbs).unwrap();
        let got = [e.z, e.ln_phi[0], r.h, r.s, r.cp, r.cv];
        for (label, (g, w)) in ["Z", "ln phi", "H^r", "S^r", "Cp^r", "Cv^r"]
            .iter()
            .zip(got.iter().zip(want))
        {
            assert!(close(*g, w, 1e-8), "{name} {t} K {p} Pa {label}: {g} vs {w}");
        }
        // G^r = H^r - T S^r = R T ln phi for a pure fluid.
        assert!(
            (r.g - R * t * e.ln_phi[0]).abs() < 1e-9 * r.h.abs().max(1.0),
            "{name}: G^r {}",
            r.g
        );
    }
}

/// V008 derived values with cp0 = 35.77751628 J/(mol K) (VALIDATION prints 35.77752; the full value of the same
/// reference equation, CoolProp 8.0.0, D45), M = 16.0428 kg/kmol: 1e-7 relative.
#[test]
fn v008_derived_properties() {
    let eos = pure(EosFamily::PengRobinson, "methane");
    let (t, p) = (300.0, 5e6);
    let s = eos.solve(t, p, &[1.0], RootChoice::MinGibbs).unwrap();
    let r = eos.residual_of(t, p, &s);
    let d = derived(t, s.v, &r, 35.777_516_279_687_82, 0.0160428);
    for (label, g, w) in [
        ("Cp", d.cp, 41.446836),
        ("Cv", d.cv, 28.062167),
        ("speed of sound", d.speed_of_sound, 434.96817),
        ("Joule-Thomson", d.joule_thomson, 4.31824053e-6),
        ("density", d.density, 35.659160),
    ] {
        assert!(close(g, w, 1e-7), "{label}: {g} vs {w}");
    }
}

/// V016 (SRK, seven states): Z, ln phi, H^r.
#[test]
fn v016_srk() {
    let cases = [
        ("methane", 300.0, 5e6, 0.9239109106, -0.0799379328, -831.398528),
        ("methane", 200.0, 5e6, 0.5534696886, -0.3674246584, -2480.859478),
        ("methane", 250.0, 10e6, 0.7089217426, -0.3176224888, -2608.616315),
        ("ethane", 300.0, 3e6, 0.7282920404, -0.2422589589, -2158.268328),
        ("propane", 350.0, 1e6, 0.8975829763, -0.0985934442, -927.281041),
        ("carbon dioxide", 320.0, 10e6, 0.4168593252, -0.4622964934, -6834.986575),
        ("nitrogen", 150.0, 5e6, 0.6729442306, -0.3132027238, -1529.024063),
    ];
    for (name, t, p, z, lp, h) in cases {
        let eos = pure(EosFamily::Srk, name);
        let e = eos.eval(t, p, &[1.0], RootChoice::MinGibbs).unwrap();
        let r = eos.residual(t, p, &[1.0], RootChoice::MinGibbs).unwrap();
        assert!(
            close(e.z, z, 1e-8) && close(e.ln_phi[0], lp, 1e-8) && close(r.h, h, 1e-8),
            "SRK {name} {t} K"
        );
    }
}

/// V017: methane / n-butane, k_ij = 0.0133: ln phi of both, H^r, S^r; G^r = R T sum x ln phi.
#[test]
fn v017_mixture() {
    let mut cfg = EosConfig::new(EosFamily::PengRobinson, 2);
    cfg.kij.set(0, 1, 0.0133, 0.0, 0.0).unwrap();
    let eos = CubicEos::new(vec![k("methane"), k("n-butane")], cfg).unwrap();
    let (t, p, x) = (400.0, 6.895e6, [0.5, 0.5]);
    let e = eos.eval(t, p, &x, RootChoice::MinGibbs).unwrap();
    let r = eos.residual(t, p, &x, RootChoice::MinGibbs).unwrap();
    assert!(close(e.ln_phi[0], 0.1239847110, 1e-8), "{}", e.ln_phi[0]);
    assert!(close(e.ln_phi[1], -0.7733839483, 1e-8), "{}", e.ln_phi[1]);
    assert!(close(r.h, -4058.456758, 1e-8), "{}", r.h);
    assert!(close(r.s, -7.44643905, 1e-8), "{}", r.s);
    let g: f64 = x.iter().zip(&e.ln_phi).map(|(xi, l)| xi * l).sum::<f64>() * R * t;
    assert!((r.g - g).abs() < 1e-9 * r.h.abs(), "{} vs {g}", r.g);
}

/// Low pressure: ln phi and the residuals vanish like P; the small-B series joins the logarithm smoothly.
#[test]
fn ideal_gas_limit() {
    let eos = pure(EosFamily::PengRobinson, "methane");
    let at = |p: f64| eos.eval(300.0, p, &[1.0], RootChoice::Vapour).unwrap().ln_phi[0];
    // B at 300 K is about 0.004 * P / 5 MPa: 1e-10 near P = 1.2e-1 Pa. Both sides of the switch scale with P.
    let (a, b) = (at(0.1), at(0.2));
    assert!((b / a - 2.0).abs() < 1e-6, "{a} {b}");
    let r = eos.residual(300.0, 1e-3, &[1.0], RootChoice::Vapour).unwrap();
    assert!(r.h.abs() < 1e-6 && r.s.abs() < 1e-9 && r.cv.abs() < 1e-9, "{r:?}");
    // Cp^r -> 0 as P -> 0.
    assert!(r.cp.abs() < 1e-9, "{}", r.cp);
}

/// The ln phi derivative identity: sum x_i d ln phi_i = 0 at fixed T, P (Gibbs-Duhem) by central differences.
#[test]
fn gibbs_duhem() {
    let eos = CubicEos::new(
        vec![k("methane"), k("carbon dioxide"), k("propane")],
        EosConfig::new(EosFamily::PengRobinson, 3),
    )
    .unwrap();
    let x = [0.5, 0.3, 0.2];
    let h = 1e-6;
    let xp = [x[0] + h, x[1] - h, x[2]];
    let xm = [x[0] - h, x[1] + h, x[2]];
    let lp = eos.eval(320.0, 4e6, &xp, RootChoice::Vapour).unwrap().ln_phi;
    let lm = eos.eval(320.0, 4e6, &xm, RootChoice::Vapour).unwrap().ln_phi;
    let s: f64 = (0..3).map(|i| x[i] * (lp[i] - lm[i]) / (2.0 * h)).sum();
    assert!(s.abs() < 1e-8, "{s}");
}

/// V006 (b) run 1: HYSYS, Peng-Robinson, 25.00 C, 101.3 kPa, HYSYS-compatible basis (D27, D28, D31), with HYSYS's
/// critical constants and molar mass (batch 1): methane vapour and water liquid, molar and mass enthalpy and
/// entropy, one unit in HYSYS's last digit. Run 2 (database constants) is in the validation suite (D45).
#[test]
fn v006b_hysys_run1() {
    for (name, tc, pc, w, mw, want, tol) in [
        (
            "Methane",
            -82.450995 + 273.15,
            4_640_680.2,
            0.0114984,
            0.0160429,
            [-74_920.0, -4670e3, 183.5, 11.44e3],
            [10.0, 1e3, 0.1, 10.0],
        ),
        (
            "Water",
            374.14901 + 273.15,
            22.12e6,
            0.34400001,
            0.0180151,
            [-286_200.0, -15_890e3, 53.70, 2.981e3],
            [100.0, 10e3, 0.01, 1.0],
        ),
    ] {
        let set = ComponentSet::from_names(Database::builtin(), &[name]).unwrap();
        let water = name == "Water";
        let eos = CubicEos::new(
            vec![CubicConstants {
                tc,
                pc,
                omega: w,
                water,
            }],
            EosConfig::new(EosFamily::PengRobinson, 1),
        )
        .unwrap();
        let pkg = CubicPackage::new(set, eos, Basis::default());
        let p = pkg
            .phase_props(298.15, 101_300.0, &[1.0], RootChoice::MinGibbs)
            .unwrap();
        let got = [p.h, p.h / mw, p.s, p.s / mw];
        for i in 0..4 {
            assert!(
                (got[i] - want[i]).abs() <= tol[i],
                "{name} [{i}]: {} vs {}",
                got[i],
                want[i]
            );
        }
        // H-1 (VALIDATION 8.5 item 6) reproduced: methane H -74 918.3, S 183.478; water H -286 220.8, S 53.704.
        let (h1, s1) = if water {
            (-286_220.8, 53.704)
        } else {
            (-74_918.3, 183.478)
        };
        assert!(
            (p.h - h1).abs() < 2.0 && (p.s - s1).abs() < 0.005,
            "{name}: {} {}",
            p.h,
            p.s
        );
    }
}

/// D56: a hypothetical built from Tb and SG gets the Kesler-Lee ideal-gas Cp, so its ideal-gas properties can be
/// evaluated; outside 255 to 922 K the ideal-gas code notes the extrapolation.
#[test]
fn hypothetical_has_kesler_lee_cp_with_range_note() {
    use fs_components::{Characterisation, HypotheticalSpec, OmegaMethod, PseudoMethod, characterise};
    let spec = HypotheticalSpec {
        name: "C7*".into(),
        nbp: Some(371.6),
        sg: Some(0.6882),
        ..Default::default()
    };
    let how = Characterisation {
        critical: PseudoMethod::LeeKesler,
        omega: OmegaMethod::LeeKesler,
    };
    let c = characterise(&spec, how, 0).unwrap();
    assert!(c.estimated.iter().any(|e| e.property == "ideal-gas heat capacity"));
    let mut set = ComponentSet::from_names(Database::builtin(), &["Methane"]).unwrap();
    set.push_hypothetical(c.compound).unwrap();
    let x = [0.0, 1.0];
    let inside = fs_thermo::ideal::cp(&set, 400.0, &x).unwrap();
    assert!(inside.value > 100.0 && inside.notes.is_empty(), "{:?}", inside.notes);
    let outside = fs_thermo::ideal::cp(&set, 1000.0, &x).unwrap();
    assert!(
        outside.notes.iter().any(|n| n.contains("outside its fitted range")),
        "{:?}",
        outside.notes
    );
}
