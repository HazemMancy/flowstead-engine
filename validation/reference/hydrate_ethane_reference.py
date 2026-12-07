#!/usr/bin/env python3
"""V044 ethane reference at Deaton and Frost's gas, 97.1 % ethane (CH4 0.8, C3H8 2.1; Table 1): owner's ruling on
M4-4, D122 ("rerun the reference at 97.1 % ethane; the D98 tolerance stays").

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

The owner session's method (validation/literature/owner-tools/munck_check.py), unchanged except that the gas is a
mixture: [MSR88] Eq. 9 with Tables 1, 3, 6, dmu0(ice) = dmu0(liq) (D98), ln(f_w/f_w0) = 0 (hydrocarbon solubility
neglected, as the session), gas fugacities from CoolProp 8.0.0: (a) the reference EOS (HEOS, GERG mixing) and (b) SRK
(the paper's choice; CoolProp's cubic backend, k_ij 0). sI and sII both solved; the lower pressure is reported
(ethane and propane enter sII). First the session's own pure-ethane numbers are reproduced (SRK liquid 2.8 %, ice
2.6 %) to check this script; then the mixture. Independent of the engine (no engine code or constants).

Run from the repository root: python3 -I validation/reference/hydrate_ethane_reference.py
"""
import csv
import math
import os

import CoolProp.CoolProp as CP
from scipy.optimize import brentq

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DF = os.path.join(ROOT, "validation", "literature", "hydrate", "deaton_frost_1946.csv")
R, T0, ATM = 8.314462618, 273.15, 101325.0
NU = {1: (2 / 46, 6 / 46), 2: (16 / 136, 8 / 136)}
T3 = {1: dict(dmu=1264, dH_liq=-4858, dH_ice=1151, dV_liq=4.6, dV_ice=3.0, dCp_liq=39.16),
      2: dict(dmu=883, dH_liq=-5201, dH_ice=808, dV_liq=5.0, dV_ice=3.4, dCp_liq=39.16)}
T6 = {("methane", 1): (0.7228, 3187, 23.35, 2653), ("methane", 2): (0.2207, 3453, 100.0, 1916),
      ("ethane", 1): (0.0, 0.0, 3.039, 3861), ("ethane", 2): (0.0, 0.0, 240.0, 2967),
      ("propane", 2): (0.0, 0.0, 5.455, 4638)}
FL = {"methane": "Methane", "ethane": "Ethane", "propane": "Propane"}


def lhs(T, P, s, phase):
    c = T3[s]
    if phase == "liquid":
        dmu, dH, dCp, dV = c["dmu"], c["dH_liq"], c["dCp_liq"], c["dV_liq"]
    else:
        dmu, dH, dCp, dV = c["dmu"], c["dH_ice"], 0.0, c["dV_ice"]
    integ = dH / R * (1 / T0 - 1 / T) + dCp / R * (math.log(T / T0) + T0 / T - 1)
    return dmu / (R * T0) - integ + dV * 1e-6 * P / (R * (T + T0) / 2)


def rhs(T, f_atm, s):
    out = 0.0
    for m in (0, 1):
        tot = 0.0
        for gas, f in f_atm.items():
            k = T6.get((gas, s))
            if k is None or k[2 * m] == 0.0:
                continue
            tot += (k[2 * m] * 1e-3 / T) * math.exp(k[2 * m + 1] / T) * f
        out += NU[s][m] * math.log(1 + tot)
    return out


def fug(gas, T, P, backend):
    names = list(gas)
    AS = CP.AbstractState(backend, "&".join(FL[g] for g in names))
    if len(names) > 1:
        AS.set_mole_fractions([gas[g] for g in names])
    AS.specify_phase(CP.iphase_gas)
    AS.update(CP.PT_INPUTS, P, T)
    return {g: AS.fugacity(i) / ATM for i, g in enumerate(names)}


def p_hyd(gas, T, phase, backend):
    best = None
    for s in (1, 2):
        if not any((g, s) in T6 for g in gas):
            continue
        g = lambda lp: lhs(T, math.exp(lp), s, phase) - rhs(T, fug(gas, T, math.exp(lp), backend), s)
        try:
            p = math.exp(brentq(g, math.log(2e3), math.log(3e7), xtol=1e-10))
        except Exception:
            continue
        best = p if best is None else min(best, p)
    if best is None:
        raise ValueError("no root")
    return best


def run(gas, backend, rows):
    out = {"liquid": [], "ice": []}
    for r in rows:
        try:
            out[r["water"]].append(100 * (p_hyd(gas, float(r["T_K"]), r["water"], backend) / (float(r["P_kPa"]) * 1e3) - 1))
        except Exception:
            out[r["water"]].append(None)
    msg = []
    for ph, d in out.items():
        ok = [x for x in d if x is not None]
        msg.append(f"{ph} n={len(ok)}/{len(d)} AAD {sum(map(abs, ok)) / len(ok):.2f} % bias {sum(ok) / len(ok):+.2f} %")
    return "; ".join(msg)


if __name__ == "__main__":
    rows = [r for r in csv.DictReader(open(DF, encoding="utf-8")) if r["system"] == "ethane"]
    print("pure ethane, SRK (check: session 2.8 %, 2.6 %):", run({"ethane": 1.0}, "SRK", rows))
    mix = {"methane": 0.008, "ethane": 0.971, "propane": 0.021}
    for backend in ("SRK", "HEOS"):
        print(f"ethane 97.1 %, {backend}:", run(mix, backend, rows))
