//! Residual Helmholtz equations of state for the Rice-Teja reference fluids (D148 stage 2): pressure, the liquid and
//! vapour roots at a given pressure, and saturation by equal fugacity.
//!
//! Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
//!
//! Only the residual part is needed: Rice-Teja maps each reference to a temperature and pressure and takes its liquid
//! density (D148 rule R-L). Term forms: polynomial `n d^d t^t`, exponential `n d^d t^t exp(-d^l)` and Gaussian
//! `n d^d t^t exp(-eta (d - eps)^2 - beta (t - gamma)^2)`, with `d = rho/rho_c` and `t = T_c/T`. The MBWR form of
//! Younglove and Ely 1987 (eq 1, p. 578) is kept as printed, `G T^e rho^n` with or without `exp(-(rho/rho_c)^2)` in
//! their units (MPa, mol/dm3), and integrated in closed form: `A_r = int_0^rho (P - rho R T)/rho'^2 drho'`, so a plain
//! term gives `d^(n-1) t^(1-e)` and an exponential one the lower incomplete gamma function `gamma((n-1)/2, d^2)`.

use fs_numerics::math;

/// One term of the residual Helmholtz energy.
#[derive(Debug, Clone, Copy)]
pub(crate) enum Term {
    Poly {
        n: f64,
        d: f64,
        t: f64,
    },
    Exp {
        n: f64,
        d: f64,
        t: f64,
        l: f64,
    },
    Gauss {
        n: f64,
        d: f64,
        t: f64,
        eta: f64,
        beta: f64,
        gamma: f64,
        eps: f64,
    },
    /// MBWR `g T^e rho^n` (Younglove-Ely units).
    MbwrPoly {
        g: f64,
        n: f64,
        e: f64,
    },
    /// MBWR `g T^e rho^n exp(-(rho/rho_c)^2)`, `n` odd (Younglove-Ely units).
    MbwrExp {
        g: f64,
        n: f64,
        e: f64,
    },
}

impl Term {
    pub(crate) const fn p(n: f64, d: f64, t: f64) -> Self {
        Self::Poly { n, d, t }
    }
    pub(crate) const fn e(n: f64, d: f64, t: f64, l: f64) -> Self {
        Self::Exp { n, d, t, l }
    }
    pub(crate) const fn g(n: f64, d: f64, t: f64, eta: f64, beta: f64, gamma: f64, eps: f64) -> Self {
        Self::Gauss {
            n,
            d,
            t,
            eta,
            beta,
            gamma,
            eps,
        }
    }
    pub(crate) const fn mp(g: f64, n: f64, e: f64) -> Self {
        Self::MbwrPoly { g, n, e }
    }
    pub(crate) const fn mx(g: f64, n: f64, e: f64) -> Self {
        Self::MbwrExp { g, n, e }
    }
}

/// Lower incomplete gamma function `int_0^x v^(k-1) exp(-v) dv` for a whole `k >= 1`: the series below x = 1 (no
/// cancellation near zero density), the closed form `(k-1)! (1 - exp(-x) sum_{m<k} x^m/m!)` above.
fn lower_gamma(k: u32, x: f64) -> f64 {
    if x < 1.0 {
        let mut s = 0.0;
        let mut term = math::pow(x, f64::from(k)); // x^(k+m) (-1)^m / m!
        for m in 0..40u32 {
            s += term / f64::from(k + m);
            term *= -x / f64::from(m + 1);
        }
        s
    } else {
        let mut sum = 0.0;
        let mut term = 1.0;
        let mut fact = 1.0;
        for m in 0..k {
            sum += term;
            term *= x / f64::from(m + 1);
            if m + 1 < k {
                fact *= f64::from(m + 1);
            }
        }
        fact * (1.0 - math::exp(-x) * sum)
    }
}

/// A residual Helmholtz equation of state with its own constants.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Helmholtz {
    /// K.
    pub tc: f64,
    /// mol/m3.
    pub rhoc: f64,
    /// J/(mol K), as the paper states it.
    pub r: f64,
    /// kg/mol, as the paper states it (converts to the mass density its conductivity correlation takes).
    pub molar_mass: f64,
    pub terms: &'static [Term],
}

/// The residual Helmholtz energy and its derivatives in `d` and `t` (raw, not multiplied by powers of `d` or `t`).
#[derive(Debug, Clone, Copy, Default)]
pub(crate) struct Residual {
    pub a: f64,
    pub a_d: f64,
    pub a_dd: f64,
    pub a_t: f64,
    pub a_tt: f64,
    pub a_dt: f64,
}

/// A saturated state: pressure (Pa) and the two densities (mol/m3).
#[derive(Debug, Clone, Copy)]
pub(crate) struct Saturation {
    pub p: f64,
    pub rho_liquid: f64,
    pub rho_vapour: f64,
}

impl Helmholtz {
    pub(crate) fn residual(&self, d: f64, t: f64) -> Residual {
        let mut r = Residual::default();
        for term in self.terms {
            match *term {
                Term::Poly { n, d: di, t: ti } => {
                    let v = n * math::pow(d, di) * math::pow(t, ti);
                    r.a += v;
                    r.a_d += v * di / d;
                    r.a_dd += v * di * (di - 1.0) / (d * d);
                    r.a_t += v * ti / t;
                    r.a_tt += v * ti * (ti - 1.0) / (t * t);
                    r.a_dt += v * di * ti / (d * t);
                }
                Term::Exp { n, d: di, t: ti, l } => {
                    let dl = math::pow(d, l);
                    let v = n * math::pow(d, di) * math::pow(t, ti) * math::exp(-dl);
                    let g = (di - l * dl) / d;
                    let gd = (-di - l * (l - 1.0) * dl) / (d * d);
                    r.a += v;
                    r.a_d += v * g;
                    r.a_dd += v * (g * g + gd);
                    r.a_t += v * ti / t;
                    r.a_tt += v * ti * (ti - 1.0) / (t * t);
                    r.a_dt += v * g * ti / t;
                }
                Term::Gauss {
                    n,
                    d: di,
                    t: ti,
                    eta,
                    beta,
                    gamma,
                    eps,
                } => {
                    let v = n
                        * math::pow(d, di)
                        * math::pow(t, ti)
                        * math::exp(-eta * (d - eps) * (d - eps) - beta * (t - gamma) * (t - gamma));
                    let g = di / d - 2.0 * eta * (d - eps);
                    let gd = -di / (d * d) - 2.0 * eta;
                    let h = ti / t - 2.0 * beta * (t - gamma);
                    let hd = -ti / (t * t) - 2.0 * beta;
                    r.a += v;
                    r.a_d += v * g;
                    r.a_dd += v * (g * g + gd);
                    r.a_t += v * h;
                    r.a_tt += v * (h * h + hd);
                    r.a_dt += v * g * h;
                }
                Term::MbwrPoly { g, n, e } => {
                    // g T^e rho^(n-1)/((n-1) R T) = c d^(n-1) t^(1-e).
                    let (rhoc, rr) = self.mbwr_units();
                    let (di, ti) = (n - 1.0, 1.0 - e);
                    let c = g * math::pow(self.tc, e - 1.0) * math::pow(rhoc, di) / (rr * di);
                    let v = c * math::pow(d, di) * math::pow(t, ti);
                    r.a += v;
                    r.a_d += v * di / d;
                    r.a_dd += v * di * (di - 1.0) / (d * d);
                    r.a_t += v * ti / t;
                    r.a_tt += v * ti * (ti - 1.0) / (t * t);
                    r.a_dt += v * di * ti / (d * t);
                }
                Term::MbwrExp { g, n, e } => {
                    // int_0^rho g T^e rho'^(n-2) exp(-(rho'/rho_c)^2) drho' / (R T) = c t^(1-e) gamma(k, d^2)
                    // with k = (n-1)/2 and c = g Tc^(e-1) rho_c^(n-1)/(2 R).
                    let (rhoc, rr) = self.mbwr_units();
                    let k2 = n - 1.0;
                    let ti = 1.0 - e;
                    let c = g * math::pow(self.tc, e - 1.0) * math::pow(rhoc, k2) / (2.0 * rr) * math::pow(t, ti);
                    let ex = math::exp(-d * d);
                    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
                    let v = c * lower_gamma((k2 / 2.0).round() as u32, d * d);
                    let vd = c * 2.0 * math::pow(d, k2 - 1.0) * ex;
                    let vdd = c * (2.0 * (k2 - 1.0) * math::pow(d, k2 - 2.0) - 4.0 * math::pow(d, k2)) * ex;
                    r.a += v;
                    r.a_d += vd;
                    r.a_dd += vdd;
                    r.a_t += v * ti / t;
                    r.a_tt += v * ti * (ti - 1.0) / (t * t);
                    r.a_dt += vd * ti / t;
                }
            }
        }
        r
    }

    /// rho_c in mol/dm3 and R in MPa dm3/(mol K), the units of the MBWR coefficients.
    fn mbwr_units(&self) -> (f64, f64) {
        (self.rhoc / 1000.0, self.r / 1000.0)
    }

    fn reduced(&self, temperature: f64, rho: f64) -> (f64, f64, Residual) {
        let d = rho / self.rhoc;
        let t = self.tc / temperature;
        (d, t, self.residual(d, t))
    }

    /// Pa, from K and mol/m3.
    #[cfg(test)]
    pub(crate) fn pressure(&self, temperature: f64, rho: f64) -> f64 {
        let (d, _, r) = self.reduced(temperature, rho);
        rho * self.r * temperature * (1.0 + d * r.a_d)
    }

    /// Pressure and its isothermal density derivative, Pa and Pa m3/mol.
    fn p_dp(&self, temperature: f64, rho: f64) -> (f64, f64) {
        let (d, _, r) = self.reduced(temperature, rho);
        let rt = self.r * temperature;
        (
            rho * rt * (1.0 + d * r.a_d),
            rt * (1.0 + 2.0 * d * r.a_d + d * d * r.a_dd),
        )
    }

    /// Chemical potential over RT up to a function of temperature only: `a_r + Z - 1 + ln rho` (it holds no ln p,
    /// so a root's own small pressure error does not enter the phase comparison).
    fn mu_rt(&self, temperature: f64, rho: f64) -> f64 {
        let (d, _, r) = self.reduced(temperature, rho);
        r.a + d * r.a_d + math::ln(rho)
    }

    /// The root of p(rho) = `p` on the liquid branch (above the critical density), from `guess`. `None` if the
    /// branch has no root there.
    pub(crate) fn liquid_density(&self, temperature: f64, p: f64, guess: f64) -> Option<f64> {
        let mut rho = guess.max(1.05 * self.rhoc);
        for _ in 0..300 {
            let (pr, dp) = self.p_dp(temperature, rho);
            if !(pr.is_finite() && dp.is_finite()) {
                return None;
            }
            if dp <= 0.0 {
                rho *= 1.02;
                continue;
            }
            let step = ((pr - p) / dp).clamp(-0.2 * rho, 0.2 * rho);
            rho -= step;
            if rho <= self.rhoc {
                return None;
            }
            if step.abs() <= 1e-13 * rho {
                return (self.p_dp(temperature, rho).1 > 0.0).then_some(rho);
            }
        }
        None
    }

    /// The root of p(rho) = `p` on the vapour branch (below the critical density), from the ideal gas or `guess`.
    pub(crate) fn vapour_density(&self, temperature: f64, p: f64, guess: Option<f64>) -> Option<f64> {
        let mut rho = guess.unwrap_or(p / (self.r * temperature)).min(0.95 * self.rhoc);
        for _ in 0..300 {
            let (pr, dp) = self.p_dp(temperature, rho);
            if !(pr.is_finite() && dp.is_finite()) {
                return None;
            }
            if dp <= 0.0 {
                rho *= 0.8;
                continue;
            }
            let step = ((pr - p) / dp).clamp(-0.5 * rho, 0.5 * rho);
            rho -= step;
            if rho >= self.rhoc {
                return None;
            }
            if step.abs() <= 1e-13 * rho {
                return (self.p_dp(temperature, rho).1 > 0.0).then_some(rho);
            }
        }
        None
    }

    /// Saturation at `temperature` by equal chemical potential: Newton on ln p. The
    /// start is the zero-pressure liquid at Tr <= 0.7 (`p0 = rho R T exp(a_r + Z - 1)`), carried up in steps of
    /// 0.02 Tc above that. `None` if it does not converge to two distinct phases.
    pub(crate) fn saturation(&self, temperature: f64) -> Option<Saturation> {
        if !(temperature > 0.0 && temperature < self.tc) {
            return None;
        }
        let t_start = temperature.min(0.7 * self.tc);
        let rho_l0 = self.liquid_density(t_start, 0.0, 3.5 * self.rhoc)?;
        let (d, _, r) = self.reduced(t_start, rho_l0);
        let z0 = 1.0 + d * r.a_d;
        let mut p = rho_l0 * self.r * t_start * math::exp(r.a + z0 - 1.0);
        let mut guess = (rho_l0, None);
        let mut t = t_start;
        loop {
            let s = self.saturation_at(t, p, guess)?;
            if t >= temperature {
                return Some(s);
            }
            let t_next = (t + 0.02 * self.tc).min(temperature);
            // Clapeyron step in ln p for the next start.
            p = s.p * math::exp((t_next - t) / t * self.slope_ln_p(t, &s));
            guess = (s.rho_liquid, Some(s.rho_vapour));
            t = t_next;
        }
    }

    /// d ln p_sat / d ln T from the Clapeyron equation with the residual entropy difference.
    fn slope_ln_p(&self, temperature: f64, s: &Saturation) -> f64 {
        let h = |rho: f64| {
            let (d, t, r) = self.reduced(temperature, rho);
            // h_r/RT = t a_t + d a_d; the ideal-gas part cancels between the phases.
            t * r.a_t + d * r.a_d
        };
        let dh = h(s.rho_vapour) - h(s.rho_liquid);
        let dv = 1.0 / s.rho_vapour - 1.0 / s.rho_liquid;
        // dp/dT = dH/(T dV); d ln p / d ln T = dH/(p dV) with dH in J/mol.
        dh * self.r * temperature / (s.p * dv)
    }

    fn saturation_at(&self, temperature: f64, p_start: f64, guess: (f64, Option<f64>)) -> Option<Saturation> {
        let mut lnp = math::ln(p_start);
        let (mut rho_l, mut rho_v) = guess;
        for _ in 0..200 {
            let p = math::exp(lnp);
            let l = self.liquid_density(temperature, p, rho_l)?;
            let v = self.vapour_density(temperature, p, rho_v)?;
            // d(mu_L - mu_V)/RT / d ln p = p (1/rho_L - 1/rho_V)/(R T).
            let slope = p / (self.r * temperature) * (1.0 / l - 1.0 / v);
            let step = ((self.mu_rt(temperature, l) - self.mu_rt(temperature, v)) / slope).clamp(-0.5, 0.5);
            lnp -= step;
            rho_l = l;
            rho_v = Some(v);
            if step.abs() <= 1e-12 {
                let p = math::exp(lnp);
                let l = self.liquid_density(temperature, p, l)?;
                let v = self.vapour_density(temperature, p, Some(v))?;
                return (l > 1.01 * v).then_some(Saturation {
                    p,
                    rho_liquid: l,
                    rho_vapour: v,
                });
            }
        }
        None
    }
}
