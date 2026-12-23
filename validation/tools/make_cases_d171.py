#!/usr/bin/env python3
"""Validation case files V077: viscosity and conductivity of dense fluids through the API (D171).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

- Carbon dioxide and ethane on both sides of the critical temperature against CoolProp 8.0.0
  (validation/reference/coolprop-8.0.0-dense-fluid.csv).
- The points of Lee, Gonzalez and Eakin (1966) denser than the EOS critical volume (the same 31 with both equations).
- Without a reference: carbon dioxide with 5 % nitrogen, methane + n-hexane near 480 K, a rich gas.
The limits were fixed before any result: the published deviations V056 and V059 use.

Run from the repository root: python3 -I validation/tools/make_cases_d171.py
"""
import csv
import json
import math
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "cases", "m5")
REF = os.path.join(ROOT, "validation", "reference", "coolprop-8.0.0-dense-fluid.csv")
MU = 9.19
MU_WHY = "Chung et al. (1988) Table VII: 9.19 % AAD, dense nonpolar mixtures, the limit of V056; fixed before any result"
K = round(math.sqrt(8.7**2 + 2.0**2), 4)
K_WHY = (f"sqrt(8.7^2 + 2.0^2) = {K} %: Pedersen and Fredenslund (1987) p. 185, AAD 8.7 %, with the reference's stated 2 % "
         "(Huber et al. 2016 p. 013102-14 Fig. 19; Friend et al. 1991 p. 333, dense states), as V059; fixed before any result")


def write(name, case):
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(case, fh, indent=1, ensure_ascii=False)
        fh.write("\n")


def acc(path, tol, source, why):
    return {"path": path, "expected": 0.0, "tol": {"abs": tol}, "tier": "accuracy", "blocking": True, "source": source,
            "tolReason": why}


def count(path, n, source):
    return {"path": path, "expected": float(n), "tol": {"abs": 0.0}, "tier": "identity", "blocking": True, "source": source,
            "tolReason": "a count"}


def case(part, title, package, compounds, gases, points, checks):
    return {"id": "V077", "part": part, "title": title, "milestone": 5, "target": "transport.dense_fluid",
            "input": {"package": package, "compounds": compounds, "gases": gases, "points": points}, "checks": checks}


rows = list(csv.DictReader(open(REF, encoding="utf-8")))
lee = json.load(open(os.path.join(OUT, "V056-chung-lee-1966.json"), encoding="utf-8"))["input"]
# Measured density, kg/m3, from which a point is denser than the EOS critical volume, with PR and SRK alike (gas 3: none).
DENSE = {"gas1": 165.0, "gas2": 160.0, "gas4": 160.0}

COOLPROP = "CoolProp 8.0.0 (pinned; validation/reference/coolprop_dense_fluid.py)"
for pk, label in (("pr", "Peng-Robinson"), ("srk", "SRK")):
    for key, name in (("carbon-dioxide", "Carbon dioxide"), ("ethane", "Ethane")):
        pts = [["pure", float(r["t_K"]), float(r["p_Pa"]), float(r["eta_Pa_s"]), float(r["lambda_W_mK"])]
               for r in rows if r["compound"] == key]
        write(f"V077-dense-{key}-{pk}.json", case(
            f"{key}, {label}", f"Viscosity and conductivity of dense {key} on both sides of the critical temperature, {label}, "
            f"through the API, {len(pts)} states", pk, [name], {"pure": [1.0]}, pts,
            [acc("aad_viscosity", MU, COOLPROP, MU_WHY), acc("aad_conductivity", K, COOLPROP, K_WHY),
             count("n_viscosity", len(pts), "every state has a value"),
             count("n_conductivity", len(pts), "every state has a value")]))
    src = "Lee, Gonzalez and Eakin (1966) Tables 1 to 5, measured viscosity (D143 Q11)"
    pts = [[g, t, p, mu, None] for g, t, p, rho, mu, _ in lee["points"] if g in DENSE and rho >= DENSE[g]]
    assert len(pts) == 31, len(pts)
    write(f"V077-dense-lee-1966-{pk}.json", case(
        f"Lee et al. 1966, {label}", f"Viscosity of dense natural gas, {label}, through the API, {len(pts)} points of Lee, "
        "Gonzalez and Eakin (1966) denser than the EOS critical volume", pk, lee["compounds"],
        {g: lee["gases"][g] for g in DENSE}, pts,
        [acc("aad_viscosity", MU, src, MU_WHY), count("n_viscosity", len(pts), "every point has a value")]))
    # Report-only: no measured value. The values are outputs, so a change shows in the determinism hash.
    gases = {"co2_n2": [0.95, 0.05, 0, 0, 0, 0, 0, 0], "c1_nc6": [0, 0, 0.1, 0, 0, 0, 0, 0.9],
             "rich": [0, 0, 0.70, 0.12, 0.08, 0.05, 0.03, 0.02]}
    pts = [["co2_n2", t, p, None, None] for p in (1.3e7, 2.5e7) for t in (280.0, 295.0, 305.0, 330.0)]
    pts += [["c1_nc6", t, 6e6, None, None] for t in (440.0, 460.0, 480.0, 500.0)]
    pts += [["rich", t, p, None, None] for p in (2.5e7, 4e7) for t in (240.0, 280.0, 320.0, 360.0)]
    write(f"V077-dense-mixtures-{pk}.json", case(
        f"mixtures, {label}", f"Viscosity and conductivity of dense mixtures without a reference, {label}, through the API",
        pk, ["Carbon dioxide", "Nitrogen", "Methane", "Ethane", "Propane", "N-butane", "N-pentane", "N-hexane"], gases, pts,
        [count("n_viscosity", len(pts), "every state has a value"),
         count("n_conductivity", len(pts), "every state has a value")]))
print("V077: 8 cases")
