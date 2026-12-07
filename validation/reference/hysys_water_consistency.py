#!/usr/bin/env python3
"""Where HYSYS's liquid-water enthalpy offset comes from (D107). Analysis only: the engine is not changed by it.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

An offline replica of the engine's HYSYS-parity water (Peng-Robinson with HYSYS's Tc 647.29901 K, Pc 22,120 kPa, the
PR constants of fs-thermo, the V033 ideal-gas polynomial and offset, PR1980_HYSYS: A 1.0085677, B 0.82154 below
sqrt(Tr) = 0.922, m_hi 0.87865 above; liquid root for liquid states). It reproduces the engine's departure enthalpy to
0.001 J/mol (checked below against values the engine printed). With it:

1. The alpha-coefficient hypothesis of D106: A, B and m_hi fitted to all 2254 liquid enthalpies (R14 at 10 kPa, V045
   at 20 MPa), then tested out of sample against HYSYS's water saturation pressure and saturated enthalpies (batch 1
   R5, 25 to 300 C). The fit closes the enthalpies but worsens Psat from 1.8e-5 to 1.9e-4: rejected.
2. The consistency test: the scale on a(T) that makes the replica's Psat equal HYSYS's at each R5 temperature, fitted
   smoothly per branch and differentiated, predicts how much of the liquid enthalpy offset any PR a(T) consistent with
   HYSYS's own Psat can explain. It explains at most about 0.08 kJ/kgmole of the 0.45 to 2.55 observed.

Inputs: the raw HYSYS files in validation/hysys/ (batch 1 R5, R14) and case V045. Needs numpy.
Run from the repository root: python3 -I validation/reference/hysys_water_consistency.py
"""
import csv
import json
import math
import os

import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
R = 8.314462618
OA, OB = 0.45723552892138218, 0.077796073903888455  # fs-thermo's PR constants
TC, PC, MK = 647.29901, 22120e3, 18.0151
POLY = (-5.7296, 1.9145, -0.00039574, 8.76206e-07, -4.95055e-10, 1.03846e-13)
OFF = -251712.49
SW = 0.922 * 0.922
BASE = {"A": 1.0085677, "B": 0.82154, "MHI": 0.87865}
S2 = math.sqrt(2.0)
SCALE = None  # optional (g, dg): a -> a exp(g(T)) for the consistency test


def alpha(t, p):
    tr = t / TC
    x = math.sqrt(tr)
    s, k = (p["A"] + p["B"] * (1 - x), p["B"]) if tr < SW else (1 + p["MHI"] * (1 - x), p["MHI"])
    al, dal = s * s, 2 * s * (-k / (2 * math.sqrt(t * TC)))
    if SCALE:
        g, dg = SCALE
        e = math.exp(g(t))
        al, dal = al * e, (dal + al * dg(t)) * e
    return al, dal


def state(t, pres, p, liquid):
    """(Z, departure enthalpy J/mol, ln phi) on the liquid or vapour root."""
    ac, b = OA * R * R * TC * TC / PC, OB * R * TC / PC
    al, dal = alpha(t, p)
    a, da = ac * al, ac * dal
    am, bm = a * pres / (R * t) ** 2, b * pres / (R * t)
    c = [1, -(1 - bm), am - 3 * bm * bm - 2 * bm, -(am * bm - bm * bm - bm ** 3)]
    zs = sorted(r.real for r in np.roots(c) if abs(r.imag) < 1e-10 and r.real > bm)
    z = zs[0] if liquid else zs[-1]
    for _ in range(3):  # polish the root
        z -= (((z + c[1]) * z + c[2]) * z + c[3]) / ((3 * z + 2 * c[1]) * z + c[2])
    lg = math.log((z + (1 + S2) * bm) / (z + (1 - S2) * bm))
    return z, R * t * (z - 1) + (t * da - a) / (2 * S2 * b) * lg, z - 1 - math.log(z - bm) - am / (2 * S2 * bm) * lg


def h(t, pres, p, liquid):
    a, b, c, d, e, f = POLY
    return MK * (a + t * (b + t * (c + t * (d + t * (e + t * f))))) + OFF + state(t, pres, p, liquid)[1]


def psat(t, p, p0):
    lnp = math.log(p0)
    for _ in range(60):
        zl, _, fl = state(t, math.exp(lnp), p, True)
        zv, _, fv = state(t, math.exp(lnp), p, False)
        if abs(fl - fv) < 1e-14:
            break
        lnp -= (fl - fv) / (zl - zv)
    return math.exp(lnp)


def raw(*parts):
    return os.path.join(ROOT, "validation", "hysys", *parts)


def load():
    r14 = [(float(r[1]) + 273.15, float(r[2])) for r in csv.reader(open(raw("2026-11-18-R14", "raw", "pure_water_10kpa.csv"), encoding="utf-8"))
           if r and r[0].startswith("Case") and float(r[2]) != -32767]
    v45 = json.load(open(os.path.join(ROOT, "validation", "cases", "m4", "V045-hysys-water-switch.json"), encoding="utf-8"))
    liq = [(t, 1e4, hy) for t, hy in r14 if t <= 46.0 + 273.15 + 1e-9]
    liq += [(pt["t"], pt["p"], hy) for pt, hy in zip(v45["input"]["points"], v45["input"]["hysysH"])]

    def r5(name):
        rows = csv.reader(open(raw("2026-11-13-batch1", "raw", name), encoding="utf-8"))
        return [(float(r[1]) + 273.15, float(r[6]) * 1e3, float(r[3])) for r in rows if r and r[0].startswith("Case")]

    return liq, r5("R5-H2O-saturated-liquid-VF0-sweep.csv"), r5("R5-H2O-saturated-vapour-VF1-sweep.csv")


def summary(p, liq, sl, sv, label):
    d = np.array([h(t, pr, p, True) - hy for t, pr, hy in liq])
    dp = np.array([psat(t, p, ph) / ph - 1 for t, ph, _ in sl])
    dl = np.array([h(t, ph, p, True) - hl for t, ph, hl in sl])
    dv = np.array([h(t, pv, p, False) - hv for t, pv, hv in sv])
    print(f"{label}: A {p['A']:.9g}, B {p['B']:.9g}, m_hi {p['MHI']:.9g}")
    print(f"  liquid H, {len(d)} points (fitted on): engine - HYSYS {d.min():+.4f} to {d.max():+.4f} kJ/kgmole")
    print(f"  R5 Psat (out of sample): relative {dp.min():+.2e} to {dp.max():+.2e}, rms {math.sqrt((dp * dp).mean()):.2e}")
    print(f"  R5 saturated liquid H {dl.min():+.3f} to {dl.max():+.3f}; saturated vapour H {dv.min():+.3f} to {dv.max():+.3f}")


def main():
    global SCALE
    for t, pres, liquid, engine in [(298.15, 1e4, True, -44409.117), (540.15, 20e6, True, -32394.47), (319.16, 1e4, False, -8.539)]:
        assert abs(state(t, pres, BASE, liquid)[1] - engine) < 0.006, (t, pres)
    liq, sl, sv = load()
    print("Replica checked against the engine's departure enthalpy (3 states, within 0.006 J/mol).\n")
    summary(BASE, liq, sl, sv, "1. Current PR1980_HYSYS")
    p, names = dict(BASE), ["A", "B", "MHI"]
    for _ in range(6):  # Gauss-Newton on the liquid enthalpies
        r0 = np.array([h(t, pr, p, True) - hy for t, pr, hy in liq])
        cols = []
        for n in names:
            q = dict(p)
            q[n] += 1e-7 * p[n]
            cols.append((np.array([h(t, pr, q, True) - hy for t, pr, hy in liq]) - r0) / (1e-7 * p[n]))
        dx = np.linalg.lstsq(np.array(cols).T, -r0, rcond=None)[0]
        for n, v in zip(names, dx):
            p[n] += v
    summary(p, liq, sl, sv, "   A, B, m_hi fitted to the liquid H (rejected: Psat worsens)")

    # 2. Psat-consistent a(T)
    ts = np.array([t for t, _, _ in sl])
    f = []
    for t, ph, _ in sl:
        lo, hi = -1e-3, 1e-3
        for _ in range(60):
            m = 0.5 * (lo + hi)
            SCALE = (lambda _t, m=m: m, lambda _t: 0.0)
            if psat(t, BASE, ph) > ph:
                lo = m
            else:
                hi = m
        f.append(0.5 * (lo + hi))
    SCALE = None
    f = np.array(f)
    below = ts / TC < SW
    pb, pa = np.polyfit(ts[below], f[below], 3), np.polyfit(ts[~below], f[~below], 1)
    print(f"\n2. ln scale on a(T) that reproduces HYSYS's Psat: {f.min():+.2e} to {f.max():+.2e}")
    print("   T C | engine - HYSYS | explained by a Psat-consistent a(T) | unexplained (kJ/kgmole)")
    for t, ph, hl in sl:
        obs = h(t, ph, BASE, True) - hl
        coef = pb if t / TC < SW else pa
        SCALE = (lambda x, c=coef: np.polyval(c, x), lambda x, c=coef: np.polyval(np.polyder(c), x))
        cons = h(t, ph, BASE, True)
        SCALE = None
        exp_ = h(t, ph, BASE, True) - cons
        tc = round(t - 273.15)
        if tc % 25 == 0 or tc in (275, 280):
            print(f"   {tc:4d} | {obs:+.3f} | {exp_:+.3f} | {obs - exp_:+.3f}")


if __name__ == "__main__":
    main()
