//! The envelope tracer keeps each phase on its own root branch where a third cubic root appears (D156, M5A-4).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! The fluid: [PCS24] Table 5.4 gas condensate characterised for SRK and lumped into three C7+ groups (the engine's
//! `characterizeFluid` constants, 2026-12-10), with hydrocarbon-hydrocarbon k_ij zero ([PCS24] p. 138) and the
//! engine's k_ij of the pairs with N2 and CO2. Past the critical point both phases of its line are dense; at
//! 171.48 K, 1.2 MPa the incipient phase gains a third root and its vapour label jumped from Z 0.042 to Z 0.48: the
//! corrector failed and the line stopped there ("the step fell below 1e-10"). The fix takes, where a phase has three
//! roots, the root nearest its Z at the last converged point on the same side of the critical point.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic, clippy::float_cmp)]

use fs_flash::{EnvelopeOptions, phase_envelope};
use fs_thermo::{CubicConstants, CubicEos, EosConfig, EosFamily, RootChoice};

/// (Tc K, Pc Pa, omega, mole fraction), in the order of the k_ij indices below.
const FLUID: [(f64, f64, f64, f64); 13] = [
    (668.8556005061841, 1737983.3650686403, 0.7614546354699776, 0.01858), // C12-C18
    (817.2633768917125, 1351988.473191785, 1.108343594332473, 0.00973),   // C19-C80
    (567.9809604639815, 2683477.570406275, 0.5303907487929085, 0.03869),  // C7-C11
    (304.1282000029807, 7377298.373446752, 0.22394, 0.0249),              // carbon dioxide
    (305.3220000000155, 4872199.977781725, 0.099, 0.0746),                // ethane
    (407.8100000000046, 3629000.0166496336, 0.183531783208, 0.0059),      // isobutane
    (460.3497947114459, 3378217.2241799296, 0.2274, 0.005),               // isopentane
    (190.56400265128698, 4599200.474282439, 0.01142, 0.7643),             // methane
    (425.125000000008, 3796000.0174158094, 0.200810094644, 0.0121),       // n-butane
    (507.8199998837351, 3044115.3230223763, 0.3003189315498438, 0.0079),  // n-hexane
    (469.69999987111663, 3367518.9836068754, 0.251031912680427, 0.0059),  // n-pentane
    (126.19199999958556, 3395800.444647145, 0.0372, 0.0012),              // nitrogen
    (369.8900089509634, 4251165.328013042, 0.1521, 0.0312),               // propane
];

/// The engine's k_ij of the pairs with CO2 (3) and N2 (11); every other pair zero.
const KIJ: [(usize, usize, f64); 23] = [
    (0, 3, 0.09699271842600066),
    (0, 11, 0.23867114236461184),
    (1, 3, 0.08231113332356776),
    (1, 11, 0.4006022944951182),
    (2, 3, 0.1057175791491668),
    (2, 11, 0.14243992896202395),
    (3, 4, 0.11343609644243324),
    (3, 5, 0.11070133640224211),
    (3, 6, 0.10952907190701966),
    (3, 7, 0.11458980658095574),
    (3, 8, 0.1107704006960819),
    (3, 9, 0.1079684475399989),
    (3, 10, 0.10938712021935282),
    (3, 11, -0.016000000000000014),
    (3, 12, 0.11211254403933057),
    (4, 11, 0.057308222179848656),
    (5, 11, 0.08747137152775131),
    (6, 11, 0.10040091142338514),
    (7, 11, 0.04458332833138856),
    (8, 11, 0.08670962403287652),
    (9, 11, 0.11761388264082717),
    (10, 11, 0.1019665734530899),
    (11, 12, 0.07190639833345724),
];

fn fluid() -> (CubicEos, Vec<f64>) {
    let mut cfg = EosConfig::new(EosFamily::Srk, FLUID.len());
    for &(i, j, v) in &KIJ {
        cfg.kij.set(i, j, v, 0.0, 0.0).unwrap();
    }
    let consts = FLUID
        .iter()
        .map(|&(tc, pc, omega, _)| CubicConstants {
            tc,
            pc,
            omega,
            water: false,
        })
        .collect();
    let s: f64 = FLUID.iter().map(|c| c.3).sum();
    let z = FLUID.iter().map(|c| c.3 / s).collect();
    (CubicEos::new(consts, cfg).unwrap(), z)
}

#[test]
fn line_follows_the_dense_branch_through_the_third_root() {
    let (eos, z) = fluid();
    let env = phase_envelope(&eos, &z, 1.0, &EnvelopeOptions::default()).unwrap();
    // The line no longer stops at 171.48 K: it comes back to p_min.
    assert!(env.complete, "{:?}", env.notes);
    assert!(
        !env.notes.iter().any(|n| n.contains("step fell below")),
        "{:?}",
        env.notes
    );
    let last = env.points.last().unwrap();
    assert!(last.t < 171.0, "last point {} K", last.t);
    // Below the old stop both phases are dense, and each traced point is a solution on the smallest roots: the
    // tracer followed the branch root, not the vapour root that appears there.
    let below: Vec<_> = env
        .points
        .iter()
        .filter(|q| q.past_critical && q.t < 171.48 && q.p < 1.2e6)
        .collect();
    assert!(!below.is_empty(), "no point past the old stop");
    let mut n_three = 0;
    for q in below {
        let ex = eos.eval(q.t, q.p, &q.x, RootChoice::Liquid).unwrap();
        let ey = eos.eval(q.t, q.p, &q.y, RootChoice::Liquid).unwrap();
        let vx = eos.eval(q.t, q.p, &q.x, RootChoice::Vapour).unwrap();
        let vy = eos.eval(q.t, q.p, &q.y, RootChoice::Vapour).unwrap();
        if ex.n_roots == 3 || ey.n_roots == 3 {
            n_three += 1;
        }
        assert!(ex.z < 0.1 && ey.z < 0.1, "{} K {} Pa: Z {} {}", q.t, q.p, ex.z, ey.z);
        for i in 0..z.len() {
            let r = fs_numerics::math::ln(q.y[i] / q.x[i]) - (ex.ln_phi[i] - ey.ln_phi[i]);
            assert!(r.abs() < 1e-7, "{} K {} Pa, component {i}: residual {r}", q.t, q.p);
            // On the vapour root of a phase with three roots the same equations do not hold.
            if vx.n_roots == 3 && i == 7 {
                let rv = fs_numerics::math::ln(q.y[i] / q.x[i]) - (vx.ln_phi[i] - vy.ln_phi[i]);
                assert!(rv.abs() > 1e-3, "{} K: the vapour root also solves the line", q.t);
            }
        }
    }
    assert!(
        n_three > 0,
        "no point past the old stop has three roots: the case no longer tests the switch"
    );
}
