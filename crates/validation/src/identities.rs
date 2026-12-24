//! Property checks of the cubic's derivatives and limits (VALIDATION V019 and V020; THERMO-DESIGN section 12
//! items 1 to 8) on random states with a fixed seed. Each function returns the worst deviation per group, so the
//! report shows the numbers.
//!
//! Rules of the comparisons (VALIDATION V019 as amended 2026-11-14, DECISIONS D46): differences are relative to
//! the larger of the value and the largest element of its group; a reference that carries rounding noise (a
//! difference quotient of ln phi, a property that is a small difference of terms of size R or R T) counts only
//! above that noise, 16 ulp of the terms; the step in V is relative to the free volume V - B.
#![allow(
    clippy::needless_range_loop,
    reason = "index loops over several parallel vectors and matrices read like the formulas"
)]

use crate::targets::Outputs;
use fs_components::{ComponentSet, Database, Family};
use fs_numerics::consts::R;
use fs_thermo::{CubicEos, EosFamily, RootChoice};

/// SplitMix64: a fixed, portable sequence (no external crate; the report must be identical everywhere).
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    /// Uniform in [0, 1).
    fn uniform(&mut self) -> f64 {
        (self.next() >> 11) as f64 / 9_007_199_254_740_992.0
    }

    fn below(&mut self, n: usize) -> usize {
        ((self.uniform() * n as f64) as usize).min(n - 1)
    }
}

/// One random state: 2 to 12 database compounds, a composition, T in 100 to 800 K, P log-uniform in 1e3 to 1e8.
struct RandomState {
    eos: CubicEos,
    x: Vec<f64>,
    t: f64,
    p: f64,
    /// Critical temperature of water if it is in the set (its PR alpha switches at 0.85 Tc).
    water_tc: Option<f64>,
}

fn random_state(rng: &mut Rng, family: EosFamily) -> Result<RandomState, String> {
    let db = Database::builtin().compounds();
    let nc = 2 + rng.below(11);
    let mut picked: Vec<usize> = Vec::with_capacity(nc);
    while picked.len() < nc {
        let k = rng.below(db.len());
        if !picked.contains(&k) {
            picked.push(k);
        }
    }
    let names: Vec<&str> = picked.iter().map(|&k| &*db[k].name).collect();
    let set = ComponentSet::from_names(Database::builtin(), &names).map_err(|e| e.to_string())?;
    // The identities are those of the equation of state itself. The HYSYS-parity quantum-gas constants for H2 and
    // He (D75) are off here: their T-derivatives are taken at fixed Tc, Pc although Tc, Pc vary with T, so they
    // are not the derivatives of the model's own H(T) by construction.
    let eos = CubicEos::from_set_with(&set, family, false).map_err(|e| e.to_string())?;
    let mut x: Vec<f64> = (0..nc).map(|_| 0.02 + rng.uniform()).collect();
    let sum: f64 = x.iter().sum();
    for xi in &mut x {
        *xi /= sum;
    }
    let t = 100.0 + 700.0 * rng.uniform();
    let p = fs_numerics::math::pow(10.0, 3.0 + 5.0 * rng.uniform());
    let water_tc = set.iter().find(|c| c.family == Family::Water).map(|c| c.tc.value);
    Ok(RandomState { eos, x, t, p, water_tc })
}

fn step(x: f64) -> f64 {
    1e-5 * x.abs().max(1e-3)
}

/// |a - b| relative to max(|b|, scale).
fn dev(a: f64, b: f64, scale: f64) -> f64 {
    (a - b).abs() / b.abs().max(scale).max(f64::MIN_POSITIVE)
}

/// As [`dev`], counting only the part of the difference above `noise` (the rounding noise of the reference).
fn dev_above(a: f64, b: f64, scale: f64, noise: f64) -> f64 {
    ((a - b).abs() - noise).max(0.0) / b.abs().max(scale).max(f64::MIN_POSITIVE)
}

/// Rounding of Z: ln phi computed at T, P carries an absolute error of a few ulp of 1 through Z - 1 and
/// ln(Z - B), whatever its own size (it tends to zero with P). It is 16 ulp of the largest term (D46): of 1, or of ln phi where
/// that is larger, as in a cold liquid ([`lnphi_noise`], D180).
const LNPHI_NOISE: f64 = 16.0 * f64::EPSILON;

/// The rounding of the ln phi of one state: [`LNPHI_NOISE`] times the largest |ln phi|, at least 1 (D180).
fn lnphi_noise(ln_phi: &[f64]) -> f64 {
    LNPHI_NOISE * max_abs(ln_phi).max(1.0)
}

fn max_abs(v: &[f64]) -> f64 {
    v.iter().fold(0.0_f64, |m, x| m.max(x.abs()))
}

#[derive(Default)]
struct Worst {
    closed: f64,
    fd_first: f64,
    fd_second: f64,
    fd_lnphi: f64,
    gibbs_duhem: f64,
    symmetry: f64,
    sum_dp: f64,
    sum_dt: f64,
    cp_fd: f64,
    cv_fd: f64,
    gibbs: f64,
    states: f64,
    skipped_switch: f64,
    skipped_root: f64,
}

fn check_state(st: &RandomState, w: &mut Worst) -> Result<(), String> {
    let e = |r: fs_thermo::ThermoError| r.to_string();
    let (eos, x, t, p) = (&st.eos, &st.x, st.t, st.p);
    let nc = x.len();
    let s0 = eos.solve(t, p, x, RootChoice::MinGibbs).map_err(e)?;
    // Keep the same branch in every perturbed evaluation.
    let hi = eos.solve(t, p, x, RootChoice::Vapour).map_err(e)?.z;
    #[allow(clippy::float_cmp, reason = "the selected root is one of the two, bit for bit")]
    let root = if s0.z == hi {
        RootChoice::Vapour
    } else {
        RootChoice::Liquid
    };
    let v = s0.v;
    let ht = step(t);
    let near_switch = st.water_tc.is_some_and(|tc| (t - 0.85 * tc).abs() < 3.0 * ht);

    // Closed forms (M2-2) against the Helmholtz route.
    let (ev, de) = eos.eval_with_derivs(t, p, x, root).map_err(e)?;
    let closed = eos.eval(t, p, x, root).map_err(e)?;
    let rc = eos.residual(t, p, x, root).map_err(e)?;
    let rh = eos.residual_via_helmholtz(t, p, x, root).map_err(e)?;
    let lscale = max_abs(&closed.ln_phi);
    let noise = lnphi_noise(&closed.ln_phi);
    for i in 0..nc {
        w.closed = w
            .closed
            .max(dev_above(ev.ln_phi[i], closed.ln_phi[i], lscale, LNPHI_NOISE));
    }
    // Near the ideal-gas limit H^r, S^r and Cp^r are small differences of terms of size R T and R (R T (Z - 1),
    // R ln(Z - B), the -R of Cp^r): they are known to a few ulp of those terms, not of themselves.
    let ulps = 16.0 * f64::EPSILON;
    w.closed = w.closed.max(dev_above(rh.h, rc.h, 0.0, ulps * R * t));
    w.closed = w.closed.max(dev_above(rh.s, rc.s, 0.0, ulps * R));
    w.closed = w
        .closed
        .max(dev(rh.cv, rc.cv, 0.0))
        .max(dev_above(rh.cp, rc.cp, 0.0, ulps * R));
    w.closed = w
        .closed
        .max(dev(rh.dp_dt_v, rc.dp_dt_v, 0.0))
        .max(dev(rh.dp_dv_t, rc.dp_dv_t, 0.0));
    let pe = eos.pressure(t, v, x).map_err(e)?;
    // P(T, v) is the difference of the repulsive and attractive terms, far larger than P for a liquid at low
    // pressure: the root is known to its last bit, the pressure back from it only relative to those terms.
    w.closed = w.closed.max(dev(pe.p, p, R * t / (v - s0.mixture.b)));

    // Section 3 derivatives against central differences of F and of its first derivatives.
    let h0 = eos.helmholtz(t, v, x).map_err(e)?;
    // Step in V relative to the free volume V - B: for a compressed liquid 1e-5 V is not small against V - B and
    // the difference quotient, not the derivative, would be wrong.
    let hv = 1e-5 * (v - s0.mixture.b);
    let (fvp, fvm) = (
        eos.helmholtz(t, v + hv, x).map_err(e)?,
        eos.helmholtz(t, v - hv, x).map_err(e)?,
    );
    let fscale = h0.f.abs();
    w.fd_first = w.fd_first.max(dev((fvp.f - fvm.f) / (2.0 * hv), h0.f_v, fscale / v));
    w.fd_second = w
        .fd_second
        .max(dev((fvp.f_v - fvm.f_v) / (2.0 * hv), h0.f_vv, fscale / (v * v)));
    let nv_scale = max_abs(&h0.f_nv);
    for i in 0..nc {
        w.fd_second = w
            .fd_second
            .max(dev((fvp.f_n[i] - fvm.f_n[i]) / (2.0 * hv), h0.f_nv[i], nv_scale));
    }
    if near_switch {
        w.skipped_switch += 1.0;
    } else {
        let (ftp, ftm) = (
            eos.helmholtz(t + ht, v, x).map_err(e)?,
            eos.helmholtz(t - ht, v, x).map_err(e)?,
        );
        w.fd_first = w.fd_first.max(dev((ftp.f - ftm.f) / (2.0 * ht), h0.f_t, fscale / t));
        w.fd_second = w
            .fd_second
            .max(dev((ftp.f_t - ftm.f_t) / (2.0 * ht), h0.f_tt, fscale / (t * t)));
        w.fd_second = w
            .fd_second
            .max(dev((ftp.f_v - ftm.f_v) / (2.0 * ht), h0.f_tv, fscale / (t * v)));
        let nt_scale = max_abs(&h0.f_nt);
        for i in 0..nc {
            w.fd_second = w
                .fd_second
                .max(dev((ftp.f_n[i] - ftm.f_n[i]) / (2.0 * ht), h0.f_nt[i], nt_scale));
        }
        // Cv^r = d U^r / dT at constant V, U^r = -R T^2 dF/dT.
        let u = |h: &fs_thermo::Helmholtz, tt: f64| -R * tt * tt * h.f_t;
        w.cv_fd = w
            .cv_fd
            .max(dev((u(&ftp, t + ht) - u(&ftm, t - ht)) / (2.0 * ht), rh.cv, R * 1e-6));
    }
    let n_scale = max_abs(&h0.f_n);
    let mut nn_scale = 0.0_f64;
    for i in 0..nc {
        for j in 0..nc {
            nn_scale = nn_scale.max(h0.f_nn[(i, j)].abs());
        }
    }
    for j in 0..nc {
        let hn = step(x[j]).min(0.5 * x[j]);
        let (mut xp, mut xm) = (x.clone(), x.clone());
        xp[j] += hn;
        xm[j] -= hn;
        let (fp, fm) = (
            eos.helmholtz(t, v, &xp).map_err(e)?,
            eos.helmholtz(t, v, &xm).map_err(e)?,
        );
        w.fd_first = w.fd_first.max(dev((fp.f - fm.f) / (2.0 * hn), h0.f_n[j], n_scale));
        for i in 0..nc {
            w.fd_second = w
                .fd_second
                .max(dev((fp.f_n[i] - fm.f_n[i]) / (2.0 * hn), h0.f_nn[(i, j)], nn_scale));
        }
    }

    // Gibbs-Duhem, symmetry and the two sum rules (items 2 and 3).
    let m = &de.dlnphi_dn;
    let mut m_scale = 0.0_f64;
    for i in 0..nc {
        for j in 0..nc {
            m_scale = m_scale.max(m[(i, j)].abs());
        }
    }
    for j in 0..nc {
        let mut sum = 0.0;
        for i in 0..nc {
            sum += x[i] * m[(i, j)];
            w.symmetry = w.symmetry.max(dev_above(m[(i, j)], m[(j, i)], m_scale, noise));
        }
        w.gibbs_duhem = w.gibbs_duhem.max(sum.abs());
    }
    let (mut sp, mut stt, mut gsum) = (0.0, 0.0, 0.0);
    for i in 0..nc {
        sp += x[i] * de.dlnphi_dp[i];
        stt += x[i] * de.dlnphi_dt[i];
        gsum += x[i] * ev.ln_phi[i];
    }
    w.sum_dp = w.sum_dp.max(dev(sp, (ev.z - 1.0) / p, 0.0));
    w.sum_dt = w.sum_dt.max(dev(stt, -rh.h / (R * t * t), 0.0));
    w.gibbs = w.gibbs.max(dev(R * t * gsum, rh.g, 0.0));

    // ln phi derivatives at T, P against differences of the closed form on the same branch.
    let same = |a: &fs_thermo::PhaseEval, b: &fs_thermo::PhaseEval| a.n_roots == ev.n_roots && b.n_roots == ev.n_roots;
    let hp = step(p);
    let (pp, pm) = (
        eos.eval(t, p + hp, x, root).map_err(e)?,
        eos.eval(t, p - hp, x, root).map_err(e)?,
    );
    let mut root_ok = same(&pp, &pm);
    // T differences at ht and ht / 2, combined by Richardson extrapolation (D83): (4 D(h/2) - D(h)) / 3 cancels the
    // h^2 term of the central difference, which near a pseudo-critical state is above the 1e-6 limit.
    let tpm = if near_switch {
        None
    } else {
        let a = eos.eval(t + ht, p, x, root).map_err(e)?;
        let b = eos.eval(t - ht, p, x, root).map_err(e)?;
        let a2 = eos.eval(t + 0.5 * ht, p, x, root).map_err(e)?;
        let b2 = eos.eval(t - 0.5 * ht, p, x, root).map_err(e)?;
        root_ok &= same(&a, &b) && same(&a2, &b2);
        Some((a, b, a2, b2))
    };
    if !root_ok {
        w.skipped_root += 1.0;
        return Ok(());
    }
    let dp_scale = max_abs(&de.dlnphi_dp);
    for i in 0..nc {
        let fd = (pp.ln_phi[i] - pm.ln_phi[i]) / (2.0 * hp);
        w.fd_lnphi = w
            .fd_lnphi
            .max(dev_above(fd, de.dlnphi_dp[i], dp_scale, noise / (2.0 * hp)));
    }
    // dv/dP: a step that changes v by about 1e-5 relative (for a liquid 1e-5 P would change it by 1e-11 and the
    // quotient would be rounding noise), kept below P / 2.
    let hpv = (1e-5 * p.max((v / de.dv_dp).abs())).min(0.5 * p);
    let (vp, vm) = (
        eos.eval(t, p + hpv, x, root).map_err(e)?,
        eos.eval(t, p - hpv, x, root).map_err(e)?,
    );
    if same(&vp, &vm) {
        w.fd_lnphi = w.fd_lnphi.max(dev((vp.v - vm.v) / (2.0 * hpv), de.dv_dp, 0.0));
    }
    if let Some((a, b, a2, b2)) = tpm {
        let rich = |fp: f64, fm: f64, fp2: f64, fm2: f64| (4.0 * (fp2 - fm2) / ht - (fp - fm) / (2.0 * ht)) / 3.0;
        let dt_scale = max_abs(&de.dlnphi_dt);
        for i in 0..nc {
            let fd = rich(a.ln_phi[i], b.ln_phi[i], a2.ln_phi[i], b2.ln_phi[i]);
            // Rounding noise of the combination: (4 / (h / 2) + 1 / (2 h)) / 3 = 3 / (2 h) times that of one value.
            w.fd_lnphi = w
                .fd_lnphi
                .max(dev_above(fd, de.dlnphi_dt[i], dt_scale, 3.0 * noise / (2.0 * ht)));
        }
        w.fd_lnphi = w.fd_lnphi.max(dev(rich(a.v, b.v, a2.v, b2.v), de.dv_dt, v / t * 1e-6));
        // Cp^r = dH^r/dT at constant P.
        let (ra, rb, ra2, rb2) = (
            eos.residual(t + ht, p, x, root).map_err(e)?,
            eos.residual(t - ht, p, x, root).map_err(e)?,
            eos.residual(t + 0.5 * ht, p, x, root).map_err(e)?,
            eos.residual(t - 0.5 * ht, p, x, root).map_err(e)?,
        );
        // H^r is known to 16 ulp of R T (the rule of the closed-form check above), so its difference quotient
        // only above that noise, times the 3 / (2 h) of the combination (D83).
        w.cp_fd = w.cp_fd.max(dev_above(
            rich(ra.h, rb.h, ra2.h, rb2.h),
            rh.cp,
            R * 1e-6,
            3.0 * ulps * R * t / (2.0 * ht),
        ));
    }
    for j in 0..nc {
        let hn = step(x[j]).min(0.5 * x[j]);
        let (mut xp, mut xm) = (x.clone(), x.clone());
        xp[j] += hn;
        xm[j] -= hn;
        for xi in &mut xp {
            *xi /= 1.0 + hn;
        }
        for xi in &mut xm {
            *xi /= 1.0 - hn;
        }
        let (a, b) = (
            eos.eval(t, p, &xp, root).map_err(e)?,
            eos.eval(t, p, &xm, root).map_err(e)?,
        );
        if !same(&a, &b) {
            w.skipped_root += 1.0;
            return Ok(());
        }
        for i in 0..nc {
            let fd = (a.ln_phi[i] - b.ln_phi[i]) / (2.0 * hn);
            w.fd_lnphi = w.fd_lnphi.max(dev_above(fd, m[(i, j)], m_scale, noise / (2.0 * hn)));
        }
    }
    Ok(())
}

/// V019: `states` random states per family (PR, PR78, SRK), fixed seed.
pub fn derivatives(states: u32, seed: u64) -> Result<Outputs, String> {
    let mut w = Worst::default();
    let mut rng = Rng(seed);
    for family in [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk] {
        for _ in 0..states {
            let st = random_state(&mut rng, family)?;
            check_state(&st, &mut w)?;
            w.states += 1.0;
        }
    }
    Ok(Outputs::from(
        [
            ("closed forms worst rel", w.closed),
            ("F first derivatives worst rel", w.fd_first),
            ("F second derivatives worst rel", w.fd_second),
            ("ln phi and v derivatives worst rel", w.fd_lnphi),
            ("gibbs-duhem worst abs", w.gibbs_duhem),
            ("symmetry worst rel", w.symmetry),
            ("sum x dlnphi/dP worst rel", w.sum_dp),
            ("sum x dlnphi/dT worst rel", w.sum_dt),
            ("G^r from ln phi worst rel", w.gibbs),
            ("Cp^r against dH^r/dT worst rel", w.cp_fd),
            ("Cv^r against dU^r/dT worst rel", w.cv_fd),
            ("states", w.states),
            ("states skipped in T (water alpha switch)", w.skipped_switch),
            ("states skipped at T, P (root count changes)", w.skipped_root),
        ]
        .map(|(k, v)| (k.to_string(), v)),
    ))
}

/// V020: THERMO-DESIGN section 12 items 1, 6, 7 and 8 on `states` random states per family.
pub fn limits(states: u32, seed: u64) -> Result<Outputs, String> {
    let e = |r: fs_thermo::ThermoError| r.to_string();
    let ulps = 16.0 * f64::EPSILON;
    let (mut gibbs, mut z_lim, mut phi_lim, mut h_lim) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut z_raw, mut pure, mut perm, mut n) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0);
    let mut rng = Rng(seed);
    for family in [EosFamily::PengRobinson, EosFamily::PengRobinson78, EosFamily::Srk] {
        for _ in 0..states {
            let st = random_state(&mut rng, family)?;
            let (eos, x, t, p) = (&st.eos, &st.x, st.t, st.p);
            let nc = x.len();
            let (d1, d2) = eos.d();

            // Item 1: sum x ln phi (Helmholtz route) = Z - 1 - ln(Z - B) - (A/B) L.
            let s = eos.solve(t, p, x, RootChoice::MinGibbs).map_err(e)?;
            #[allow(clippy::float_cmp, reason = "the selected root is one of the two, bit for bit")]
            let root = if s.z == eos.solve(t, p, x, RootChoice::Vapour).map_err(e)?.z {
                RootChoice::Vapour
            } else {
                RootChoice::Liquid
            };
            let (ev, _) = eos.eval_with_derivs(t, p, x, root).map_err(e)?;
            let (a_, b_) = (s.a_dimless, s.b_dimless);
            let l = fs_numerics::math::ln_1p((d1 - d2) * b_ / (s.z + d2 * b_)) / (d1 - d2);
            let g_closed = s.z - 1.0 - fs_numerics::math::ln(s.z - b_) - a_ / b_ * l;
            let mut g_sum = 0.0;
            for i in 0..nc {
                g_sum += x[i] * ev.ln_phi[i];
            }
            gibbs = gibbs.max(dev_above(g_sum, g_closed, 0.0, ulps));

            // Item 6: P = 1 Pa, vapour root. Z - 1, ln phi_i and H^r tend to their second-virial values
            // (B - A), (b_i - (2 a_i - a) / (R T)) P / (R T), P (b - 2 a / (R T) + T a' / (R T)); the next term is of relative order A + B.
            let lo = eos.solve(t, 1.0, x, RootChoice::Vapour).map_err(e)?;
            let m = &lo.mixture;
            let rt = R * t;
            z_raw = z_raw.max((lo.z - 1.0).abs());
            z_lim = z_lim.max(dev(lo.z - 1.0, lo.b_dimless - lo.a_dimless, ulps / 1e-3));
            let lp = eos.ln_phi(&lo);
            let mut virial = vec![0.0; nc];
            for i in 0..nc {
                virial[i] = m.b_i[i] / rt - (2.0 * m.a_i[i] - m.a) / (rt * rt);
            }
            let vscale = max_abs(&virial);
            for i in 0..nc {
                phi_lim = phi_lim.max(dev_above(lp[i], virial[i], vscale, ulps));
            }
            let hr = eos.residual_of(t, 1.0, &lo).h;
            h_lim = h_lim.max(dev_above(hr, m.b - 2.0 * m.a / rt + t * m.da_dt / rt, 0.0, ulps * rt));

            // Item 7: x_1 = 1 - 1e-13 against the pure component (same branch), 1e-9.
            let k = rng.below(nc);
            let one = CubicEos::new(
                vec![eos.constants(k)],
                fs_thermo::EosConfig {
                    family,
                    water_alpha: eos.config().water_alpha,
                    kij: fs_thermo::KijMatrix::zero(1),
                    quantum: vec![eos.config().quantum[k]],
                    alpha_k1: vec![eos.config().alpha_k1[k]],
                    multiphase_trial: vec![eos.multiphase_trial(k)],
                },
            )
            .map_err(e)?;
            // The trace has a real first-order effect, 1e-13 times a composition derivative, which is not negligible
            // against 1e-9 when the pure value itself is near zero (helium's residual enthalpy beside heavy traces,
            // D77). So the mixture is evaluated at traces of 1e-13 and 2e-13 and extrapolated linearly to zero
            // (2 a - b) before the comparison: the limit, not the trace, is what must equal the pure component.
            let trace = |w: f64| {
                let mut x = vec![w / (nc as f64 - 1.0); nc];
                x[k] = 1.0 - w;
                x
            };
            let (xn, xn2) = (trace(1e-13), trace(2e-13));
            let ps = one.solve(t, p, &[1.0], RootChoice::MinGibbs).map_err(e)?;
            #[allow(clippy::float_cmp, reason = "as above")]
            let proot = if ps.z == one.solve(t, p, &[1.0], RootChoice::Vapour).map_err(e)?.z {
                RootChoice::Vapour
            } else {
                RootChoice::Liquid
            };
            let (ms, ms2) = (
                eos.solve(t, p, &xn, proot).map_err(e)?,
                eos.solve(t, p, &xn2, proot).map_err(e)?,
            );
            let pr = one.residual_of(t, p, &ps);
            let (mr, mr2) = (eos.residual_of(t, p, &ms), eos.residual_of(t, p, &ms2));
            let lim = |a: f64, b: f64| 2.0 * a - b;
            pure = pure.max(dev(lim(ms.z, ms2.z), ps.z, 0.0));
            let (l1, l2) = (eos.ln_phi(&ms)[k], eos.ln_phi(&ms2)[k]);
            pure = pure.max(dev_above(lim(l1, l2), one.ln_phi(&ps)[0], 0.0, 3.0 * ulps));
            pure = pure.max(dev_above(lim(mr.h, mr2.h), pr.h, 0.0, 3.0 * ulps * rt));
            pure = pure.max(dev_above(lim(mr.s, mr2.s), pr.s, 0.0, 3.0 * ulps * R));

            // Item 8: reversed component order gives the same results, permuted (1e-12).
            let order: Vec<usize> = (0..nc).rev().collect();
            let rev = eos.permuted(&order).map_err(e)?;
            let xr: Vec<f64> = order.iter().map(|&i| x[i]).collect();
            let sr = rev.solve(t, p, &xr, root).map_err(e)?;
            let s1 = eos.solve(t, p, x, root).map_err(e)?;
            let (r1, r2) = (eos.residual_of(t, p, &s1), rev.residual_of(t, p, &sr));
            perm = perm.max(dev(sr.z, s1.z, 0.0));
            perm = perm.max(dev_above(r2.h, r1.h, 0.0, ulps * rt));
            perm = perm.max(dev_above(r2.s, r1.s, 0.0, ulps * R));
            perm = perm.max(dev_above(r2.cp, r1.cp, 0.0, ulps * R));
            let (l1, l2) = (eos.ln_phi(&s1), rev.ln_phi(&sr));
            let lscale = max_abs(&l1);
            for (pos, &i) in order.iter().enumerate() {
                perm = perm.max(dev_above(l2[pos], l1[i], lscale, ulps));
            }
            n += 1.0;
        }
    }
    Ok(Outputs::from(
        [
            ("sum x ln phi against the closed form worst rel", gibbs),
            ("1 Pa: Z - 1 against the second virial term worst rel", z_lim),
            ("1 Pa: ln phi against the second virial term worst rel", phi_lim),
            ("1 Pa: H^r against the second virial term worst rel", h_lim),
            ("1 Pa: |Z - 1| worst", z_raw),
            ("pure-fluid limit worst rel", pure),
            ("component order worst rel", perm),
            ("states", n),
        ]
        .map(|(k, v)| (k.to_string(), v)),
    ))
}
