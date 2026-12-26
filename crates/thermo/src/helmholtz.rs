//! Derivatives of the cubic through the reduced residual Helmholtz function F(T, V, n) = A^r / (R T)
//! (task M2-3; THERMO-DESIGN 3.1 to 3.5, after Michelsen and Mollerup).
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! F = -n g - D f / T with g = ln(1 - B/V), f = ln((V + d1 B)/(V + d2 B)) / (R B (d1 - d2)), B = sum n_i b_i,
//! D = sum sum n_i n_j a_ij(T). Everything the Newton flash, the state-function flashes and the envelope need
//! comes from here; the closed forms of `phase` (task M2-2) are the independent check (agreement 1e-12).
//!
//! Numerical form (D46). With eps = B/V, f = phi(eps) / (R V), f_B = phi'(eps) / (R V^2) and
//! f_BB = phi''(eps) / (R V^3), where phi(eps) = ln((1 + d1 eps)/(1 + d2 eps)) / ((d1 - d2) eps). The Euler
//! relations of THERMO-DESIGN 3.2 for f_B and f_BB subtract nearly equal numbers when eps is small (a gas at low
//! pressure), losing eps^-1 and eps^-2 of the precision, so for eps < 0.02 phi and its derivatives come from the
//! power series phi = sum_k (-1)^k s_k eps^k / (k + 1), s_k = (d1^(k+1) - d2^(k+1)) / (d1 - d2). f_VV and f_BV
//! are written in their cancellation-free forms (p1 + p2) / (R p1^2 p2^2) and (u V + 2 w B) / (R p1^2 p2^2),
//! p_k = V + d_k B, which are algebraically the expressions of 3.2. g = ln_1p(-eps).

use crate::ThermoError;
use crate::cubic::{CubicEos, RootChoice};
use crate::phase::{PhaseEval, Residual};
use fs_numerics::{DenseMatrix, consts::R, math};

/// Below this B/V the series for phi is used.
const EPS_SERIES: f64 = 0.02;

/// phi(eps), phi'(eps), phi''(eps) of the module note.
fn phi(eps: f64, d1: f64, d2: f64) -> (f64, f64, f64) {
    let (u, w) = (d1 + d2, d1 * d2);
    if eps < EPS_SERIES {
        // s_0 = 1, s_1 = u, s_k = u s_(k-1) - w s_(k-2). |d1 eps| < 0.05: 24 terms reach 1e-31.
        let (mut s_prev, mut s) = (0.0, 1.0);
        let (mut p0, mut p1, mut p2) = (0.0, 0.0, 0.0);
        // pw = eps^k, pw1 = eps^(k-1), pw2 = eps^(k-2) (zero while the power would be negative).
        let (mut pw, mut pw1, mut pw2) = (1.0, 0.0, 0.0);
        let mut sign = 1.0;
        for k in 0..24u32 {
            let kf = f64::from(k);
            let c = sign * s / (kf + 1.0);
            p0 += c * pw;
            p1 += kf * c * pw1;
            p2 += kf * (kf - 1.0) * c * pw2;
            let s_next = u * s - w * s_prev;
            s_prev = s;
            s = s_next;
            sign = -sign;
            pw2 = pw1;
            pw1 = pw;
            pw *= eps;
        }
        (p0, p1, p2)
    } else {
        let q = (1.0 + d1 * eps) * (1.0 + d2 * eps);
        let p0 = math::ln((1.0 + d1 * eps) / (1.0 + d2 * eps)) / ((d1 - d2) * eps);
        let p1 = -(p0 - 1.0 / q) / eps;
        let p2 = -(2.0 * p1 + (u + 2.0 * w * eps) / (q * q)) / eps;
        (p0, p1, p2)
    }
}

/// F and its derivatives with respect to T, V and the mole numbers (THERMO-DESIGN 3.4). Extensive: for mole
/// numbers n (mol) and total volume V (m3).
#[derive(Debug, Clone, PartialEq)]
pub struct Helmholtz {
    /// F = A^r / (R T), mol.
    pub f: f64,
    pub f_t: f64,
    pub f_v: f64,
    pub f_n: Vec<f64>,
    pub f_tt: f64,
    pub f_tv: f64,
    pub f_vv: f64,
    pub f_nt: Vec<f64>,
    pub f_nv: Vec<f64>,
    /// d2F / dn_i dn_j, symmetric.
    pub f_nn: DenseMatrix,
}

/// Pressure and its derivatives at T, V, n (THERMO-DESIGN 3.5).
#[derive(Debug, Clone, PartialEq)]
pub struct PressureEval {
    /// Pa.
    pub p: f64,
    /// (dP/dV) at constant T, n; Pa/m3.
    pub dp_dv: f64,
    /// (dP/dT) at constant V, n; Pa/K.
    pub dp_dt: f64,
    /// (dP/dn_i) at constant T, V; Pa/mol.
    pub dp_dn: Vec<f64>,
}

/// Derivatives of ln phi and of the molar volume at T, P, x (THERMO-DESIGN 3.5), for one mole.
#[derive(Debug, Clone, PartialEq)]
pub struct PhaseDerivs {
    /// At constant P, n; 1/K.
    pub dlnphi_dt: Vec<f64>,
    /// At constant T, n; 1/Pa.
    pub dlnphi_dp: Vec<f64>,
    /// n_total d ln phi_i / d n_j at constant T, P; symmetric.
    pub dlnphi_dn: DenseMatrix,
    /// Molar volume: (dv/dT) at constant P, m3/(mol K), and (dv/dP) at constant T, m3/(mol Pa).
    pub dv_dt: f64,
    pub dv_dp: f64,
}

impl CubicEos {
    /// F and derivatives; `nt` is the n of F = -n g - D f / T (the total moles, passed so that a composition
    /// summing to 1 within rounding is treated as exactly one mole).
    fn helmholtz_n(&self, t: f64, v: f64, n: &[f64], nt: f64) -> Result<Helmholtz, ThermoError> {
        self.helmholtz_with(t, v, n, nt, true)
    }

    /// [`CubicEos::helmholtz_n`]; without `second` its f_tt is NaN, and nothing else differs in a bit.
    fn helmholtz_with(&self, t: f64, v: f64, n: &[f64], nt: f64, second: bool) -> Result<Helmholtz, ThermoError> {
        let nc = self.len();
        if n.len() != nc {
            return Err(ThermoError::InvalidInput {
                what: "composition length",
                value: n.len() as f64,
            });
        }
        for (what, x) in [("temperature, K", t), ("volume, m3", v)] {
            if !(x.is_finite() && x > 0.0) {
                return Err(ThermoError::InvalidInput { what, value: x });
            }
        }
        for &ni in n {
            if !(ni.is_finite() && ni >= 0.0) {
                return Err(ThermoError::InvalidInput {
                    what: "mole number",
                    value: ni,
                });
            }
        }
        let mut a_ij = DenseMatrix::zeros(nc);
        let m = if second {
            self.mixture_with(t, n, Some(&mut a_ij))
        } else {
            self.mixture_lean(t, n, true, Some(&mut a_ij))
        };
        // Extensive B and D, D_T, D_TT; D_i = 2 a_i, D_iT = 2 da_i_dt, D_ij = 2 a_ij.
        let (b, d, d_t, d_tt) = (m.b, m.a, m.da_dt, m.d2a_dt2);
        if !(b > 0.0 && v > b) {
            return Err(ThermoError::InvalidInput {
                what: "volume (not above the co-volume), m3",
                value: v,
            });
        }
        let (d1, d2) = self.d();
        let (u, w) = (d1 + d2, d1 * d2);
        let eps = b / v;
        let vb = v - b;
        let g = math::ln_1p(-eps);
        let g_v = b / (v * vb);
        let g_b = -1.0 / vb;
        let g_vv = -1.0 / (vb * vb) + 1.0 / (v * v);
        let g_bv = 1.0 / (vb * vb);
        let g_bb = -g_bv;
        let (p1, p2) = (v + d1 * b, v + d2 * b);
        let pp = p1 * p2;
        let (ph, ph1, ph2) = phi(eps, d1, d2);
        let f = ph / (R * v);
        let f_v = -1.0 / (R * pp);
        let f_b = ph1 / (R * v * v);
        let f_vv = (p1 + p2) / (R * pp * pp);
        let f_bv = (u * v + 2.0 * w * b) / (R * pp * pp);
        let f_bb = ph2 / (R * v * v * v);

        let cap_f = -nt * g - d * f / t;
        let big_f_t = d * f / (t * t);
        let big_f_v = -nt * g_v - d * f_v / t;
        let big_f_b = -nt * g_b - d * f_b / t;
        let big_f_d = -f / t;
        let f_nv_p = -g_v;
        let f_nb = -g_b;
        let big_f_tt = -2.0 * big_f_t / t;
        let f_bt = d * f_b / (t * t);
        let f_dt = f / (t * t);
        let big_f_tv = d * f_v / (t * t);
        let big_f_bv = -nt * g_bv - d * f_bv / t;
        let big_f_bb = -nt * g_bb - d * f_bb / t;
        let f_bd = -f_b / t;
        let f_dv = -f_v / t;
        let big_f_vv = -nt * g_vv - d * f_vv / t;

        let bi = &m.b_i;
        let di: Vec<f64> = m.a_i.iter().map(|a| 2.0 * a).collect();
        let dit: Vec<f64> = m.da_i_dt.iter().map(|a| 2.0 * a).collect();
        let f_n: Vec<f64> = (0..nc).map(|i| -g + big_f_b * bi[i] + big_f_d * di[i]).collect();
        let f_nt: Vec<f64> = (0..nc)
            .map(|i| (f_bt + f_bd * d_t) * bi[i] + f_dt * di[i] + big_f_d * dit[i])
            .collect();
        let f_nv: Vec<f64> = (0..nc).map(|i| f_nv_p + big_f_bv * bi[i] + f_dv * di[i]).collect();
        let mut f_nn = DenseMatrix::zeros(nc);
        for i in 0..nc {
            for j in 0..nc {
                f_nn[(i, j)] = f_nb * (bi[i] + bi[j])
                    + f_bd * (bi[i] * di[j] + bi[j] * di[i])
                    + big_f_bb * bi[i] * bi[j]
                    + big_f_d * 2.0 * a_ij[(i, j)];
            }
        }
        Ok(Helmholtz {
            f: cap_f,
            f_t: big_f_t + big_f_d * d_t,
            f_v: big_f_v,
            f_n,
            f_tt: big_f_tt + 2.0 * f_dt * d_t + big_f_d * d_tt,
            f_tv: big_f_tv + f_dv * d_t,
            f_vv: big_f_vv,
            f_nt,
            f_nv,
            f_nn,
        })
    }

    /// F(T, V, n) and its first and second derivatives. `v` is the total volume of the `n` moles.
    pub fn helmholtz(&self, t: f64, v: f64, n: &[f64]) -> Result<Helmholtz, ThermoError> {
        let mut nt = 0.0;
        for ni in n {
            nt += ni;
        }
        self.helmholtz_n(t, v, n, nt)
    }

    fn pressure_of(h: &Helmholtz, t: f64, v: f64, nt: f64) -> PressureEval {
        let rt = R * t;
        let p = -rt * h.f_v + nt * rt / v;
        PressureEval {
            p,
            dp_dv: -rt * h.f_vv - nt * rt / (v * v),
            dp_dt: -rt * h.f_tv + p / t,
            dp_dn: h.f_nv.iter().map(|f| -rt * f + rt / v).collect(),
        }
    }

    /// Pressure and its derivatives from T, total volume and mole numbers (for TV / UV work and envelopes).
    pub fn pressure(&self, t: f64, v: f64, n: &[f64]) -> Result<PressureEval, ThermoError> {
        let mut nt = 0.0;
        for ni in n {
            nt += ni;
        }
        let h = self.helmholtz_n(t, v, n, nt)?;
        Ok(Self::pressure_of(&h, t, v, nt))
    }

    /// Z, v, ln phi and their derivatives at T, P, x, all through F (one mole).
    pub fn eval_with_derivs(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        root: RootChoice,
    ) -> Result<(PhaseEval, PhaseDerivs), ThermoError> {
        let s = self.solve_plain(t, p, x, root)?;
        let v = s.v;
        let h = self.helmholtz_with(t, v, x, 1.0, false)?;
        let pe = Self::pressure_of(&h, t, v, 1.0);
        let rt = R * t;
        let nc = self.len();
        let ln_z = math::ln(s.z);
        let ln_phi: Vec<f64> = h.f_n.iter().map(|f| f - ln_z).collect();
        let vbar: Vec<f64> = pe.dp_dn.iter().map(|d| -d / pe.dp_dv).collect();
        let dlnphi_dt = (0..nc).map(|i| h.f_nt[i] + 1.0 / t - vbar[i] * pe.dp_dt / rt).collect();
        let dlnphi_dp = (0..nc).map(|i| vbar[i] / rt - 1.0 / p).collect();
        let mut dn = DenseMatrix::zeros(nc);
        for i in 0..nc {
            for j in 0..nc {
                dn[(i, j)] = h.f_nn[(i, j)] + 1.0 + pe.dp_dn[i] * pe.dp_dn[j] / (rt * pe.dp_dv);
            }
        }
        Ok((
            PhaseEval {
                z: s.z,
                v,
                ln_phi,
                n_roots: s.n_roots,
                root: s.root,
            },
            PhaseDerivs {
                dlnphi_dt,
                dlnphi_dp,
                dlnphi_dn: dn,
                dv_dt: -pe.dp_dt / pe.dp_dv,
                dv_dp: 1.0 / pe.dp_dv,
            },
        ))
    }

    /// Residual properties at T, P, x through F (THERMO-DESIGN 3.6, first block): the route that must agree
    /// with the closed forms of [`CubicEos::residual`] to 1e-12.
    pub fn residual_via_helmholtz(&self, t: f64, p: f64, x: &[f64], root: RootChoice) -> Result<Residual, ThermoError> {
        let s = self.solve(t, p, x, root)?;
        let v = s.v;
        let h = self.helmholtz_n(t, v, x, 1.0)?;
        let pe = Self::pressure_of(&h, t, v, 1.0);
        let s_tv = -R * (t * h.f_t + h.f);
        let cv = -R * t * t * h.f_tt - 2.0 * R * t * h.f_t;
        // P V - n R T written as R T (Z - 1): the same quantity without subtracting two large numbers.
        let hr = -R * t * t * h.f_t + R * t * (s.z - 1.0);
        let sr = s_tv + R * math::ln(s.z);
        Ok(Residual {
            h: hr,
            s: sr,
            g: hr - t * sr,
            cp: cv - t * pe.dp_dt * pe.dp_dt / pe.dp_dv - R,
            cv,
            dp_dt_v: pe.dp_dt,
            dp_dv_t: pe.dp_dv,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::phi;
    use crate::{CubicConstants, CubicEos, EosConfig, EosFamily, RootChoice};

    /// The series and the closed form of phi, phi', phi'' join at the switch (both families).
    #[test]
    fn phi_series_joins_the_closed_form() {
        for (d1, d2) in [
            (1.0 + core::f64::consts::SQRT_2, 1.0 - core::f64::consts::SQRT_2),
            (1.0, 0.0),
        ] {
            let e = super::EPS_SERIES;
            let (a, b) = (phi(e * (1.0 - 1e-12), d1, d2), phi(e, d1, d2));
            assert!(((a.0 - b.0) / b.0).abs() < 1e-11);
            assert!(((a.1 - b.1) / b.1).abs() < 1e-11);
            assert!(((a.2 - b.2) / b.2).abs() < 1e-9, "{} {}", a.2, b.2);
        }
    }

    /// Helmholtz route against the closed form at V008's state, on every target (wasm32 in CI).
    #[test]
    fn v008_on_every_target() {
        let c = CubicConstants {
            tc: 190.564,
            pc: 4_599_200.0,
            omega: 0.01142,
            water: false,
        };
        let ok = CubicEos::new(vec![c], EosConfig::new(EosFamily::PengRobinson, 1)).is_ok_and(|e| {
            let a = e.residual_via_helmholtz(300.0, 5e6, &[1.0], RootChoice::MinGibbs);
            let b = e.residual(300.0, 5e6, &[1.0], RootChoice::MinGibbs);
            match (a, b) {
                (Ok(a), Ok(b)) => ((a.h - b.h) / b.h).abs() < 1e-12 && ((a.cp - b.cp) / b.cp).abs() < 1e-12,
                _ => false,
            }
        });
        assert!(ok);
    }
}
