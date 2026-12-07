#!/usr/bin/env python3
"""Herrig (2018) MEA equation of state: the ideal-gas constants a1, a2 from the stated reference state (D88).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Herrig, S. New Helmholtz-energy equations of state for pure fluids and CCS-relevant mixtures. Dissertation,
Ruhr-Universitat Bochum, 2018 (hss-opus docId 6284). Residual part: the owner's transcription of Tables D.1, D.2
(validation/literature/owner-tools/herrig2018_mea_check.py, D77). Ideal part, Eq. 5.14 (p. 103), the form of
Eq. 3.37 (p. 18):

    alpha0 = a1 + a2 tau + ln delta + (c0 - 1) ln tau + sum v_k ln(1 - exp(-u_k tau / Tc))

so cp0/R = c0 + Planck-Einstein terms (Eq. 3.36, p. 17), and c0 is the low-temperature limit of cp0/R. Table D.1
prints c0 = 3.0; the equation was evaluated with c0 = 4.0 (owner's ruling, D88): with 4.0, the reference state
(h = 0, s = 0 for the saturated liquid at 443.564 K, pp. 18 and 103) gives Table D.1's a1 and a2.

Standard library only (CI's data checks). Run: python3 -I data/tools/herrig_mea.py
"""
import math

R = 8.3144598
TC = 671.4
RHOC = 5.39e3  # mol/m3
T_REF = 443.564
TABLE_A1 = -1.0371130462
TABLE_A2 = 3.7839413218
PLANCK = [(13.7, 970.0), (11.1, 3380.0)]

# (n, t, d), (n, t, d, l), (n, t, d, eta, beta, gamma, eps): the owner's transcription of Table D.2.
POLY = [(0.343716570e-1, 1.000, 4), (0.280481500e1, 0.530, 1), (-0.353280220e1, 1.146, 1), (-0.260521060, 0.950, 2),
        (0.737280990e-1, 0.350, 3)]
EXPO = [(-0.923286400, 1.470, 1, 2), (-0.152436360, 2.800, 3, 2), (0.448379380, 0.900, 2, 1),
        (-0.175175650, 3.000, 2, 2), (-0.129363620e-1, 0.830, 7, 1)]
GAUSS = [(0.108237190e1, 1.030, 1, 0.71, 1.82, 1.04, 0.84), (-0.567555230, 0.760, 1, 1.16, 1.50, 1.04, 0.77),
         (-0.388084020, 0.700, 3, 0.733, 1.74, 1.04, 0.60), (-0.673884460e1, 1.040, 3, 4.08, 57.0, 1.37, 0.59)]


def residual(d, t):
    """alpha^r and its first derivatives in delta and tau (analytic)."""
    a = ad = at = 0.0
    for n, tt, dd in POLY:
        f = n * d ** dd * t ** tt
        a += f
        ad += f * dd / d
        at += f * tt / t
    for n, tt, dd, l in EXPO:
        f = n * d ** dd * t ** tt * math.exp(-d ** l)
        a += f
        ad += f * (dd - l * d ** l) / d
        at += f * tt / t
    for n, tt, dd, eta, beta, gamma, eps in GAUSS:
        f = n * d ** dd * t ** tt * math.exp(-eta * (d - eps) ** 2 - beta * (t - gamma) ** 2)
        a += f
        ad += f * (dd / d - 2.0 * eta * (d - eps))
        at += f * (tt / t - 2.0 * beta * (t - gamma))
    return a, ad, at


def pressure(rho, temp):
    d, t = rho / RHOC, TC / temp
    return rho * R * temp * (1.0 + d * residual(d, t)[1])


def ln_phi(rho, temp):
    d, t = rho / RHOC, TC / temp
    a, ad, _ = residual(d, t)
    z = 1.0 + d * ad
    return a + z - 1.0 - math.log(z)


def bisect(f, lo, hi, n=200):
    flo = f(lo)
    for _ in range(n):
        m = 0.5 * (lo + hi)
        fm = f(m)
        if (fm > 0) == (flo > 0):
            lo, flo = m, fm
        else:
            hi = m
    return 0.5 * (lo + hi)


def roots(p, temp):
    """Vapour and liquid densities at p, temp (mol/m3)."""
    rv = bisect(lambda r: pressure(r, temp) - p, 1e-9, 3.0 * p / (R * temp))
    r = 20000.0
    while r > RHOC:
        if (pressure(r, temp) - p) * (pressure(r - 50.0, temp) - p) <= 0.0:
            return rv, bisect(lambda x: pressure(x, temp) - p, r - 50.0, r)
        r -= 50.0
    raise SystemExit("no liquid root")


def saturation(temp):
    """Saturation pressure (Pa) and the liquid density (mol/m3) by equal fugacities."""
    def g(lnp):
        rv, rl = roots(math.exp(lnp), temp)
        return ln_phi(rl, temp) - ln_phi(rv, temp)
    lnp = bisect(g, math.log(5e4), math.log(2e5), 120)
    p = math.exp(lnp)
    return p, roots(p, temp)[1]


def normal_boiling_point():
    """T where Psat = 101.325 kPa, by secant from 443.564 K (the text's rounded value)."""
    t0, t1 = T_REF, T_REF + 1e-3
    f0, f1 = saturation(t0)[0] - 101325.0, saturation(t1)[0] - 101325.0
    for _ in range(20):
        t2 = t1 - f1 * (t1 - t0) / (f1 - f0)
        t0, f0, t1 = t1, f1, t2
        f1 = saturation(t1)[0] - 101325.0
        if abs(t1 - t0) < 1e-10:
            break
    return t1


def reference_constants(c0, temp=None):
    """a1, a2 that make h = 0 and s = 0 for the saturated liquid at temp (default: the normal boiling point, the
    reference state of pp. 18 and 103, which the text gives rounded as 443.564 K), with the ideal-part constant c0."""
    temp = normal_boiling_point() if temp is None else temp
    _, rho_l = saturation(temp)
    d, t = rho_l / RHOC, TC / temp
    a, ad, at = residual(d, t)
    planck_t = sum(v * (u / TC) / math.expm1(u * t / TC) for v, u in PLANCK)
    planck = sum(v * math.log(-math.expm1(-u * t / TC)) for v, u in PLANCK)
    # h / (R T) = 1 + tau (alpha0_tau + alphar_tau) + delta alphar_delta = 0, alpha0_tau = a2 + (c0 - 1) / tau + ...
    a2 = -(1.0 + d * ad + t * at) / t - (c0 - 1.0) / t - planck_t
    alpha0_t = a2 + (c0 - 1.0) / t + planck_t
    # s / R = tau (alpha0_tau + alphar_tau) - alpha0 - alphar = 0
    a1 = t * (alpha0_t + at) - a - (a2 * t + math.log(d) + (c0 - 1.0) * math.log(t) + planck)
    return a1, a2, rho_l


def cp0(temp, c0=4.0):
    """Ideal-gas Cp, J/(mol K)."""
    return R * (c0 + sum(v * (u / temp) ** 2 * math.exp(u / temp) / math.expm1(u / temp) ** 2 for v, u in PLANCK))


def main():
    print(f"normal boiling point {normal_boiling_point():.6f} K")
    for c0 in (4.0, 3.0):
        a1, a2, rho = reference_constants(c0)
        print(f"c0 {c0}: a1 {a1:.10f} (Table D.1 {TABLE_A1}), a2 {a2:.10f} (Table D.1 {TABLE_A2}), "
              f"rho' {rho / 1e3:.4f} mol/dm3")
    print(f"cp0(298.15 K) = {cp0(298.15):.4f} J/(mol K)")


if __name__ == "__main__":
    main()
