#!/usr/bin/env python3
"""Validation case files V075, densities of dense phases against measured mixtures (D167).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Reads validation/literature/mixture-density/subset.csv and the errors measured when the method was built
(d167_measured.json: a regression lock at 1.5 times them, not an accuracy claim).

Run from the repository root: python3 -I validation/tools/make_cases_d167.py
"""
import csv
import json
import math
import os

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "cases", "m5")
SRC = "D167; sources in validation/literature/mixture-density/README.md"


def main():
    with open(os.path.join(ROOT, "validation", "literature", "mixture-density", "subset.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    # Components without COSTALD constants, or with those of Table 6 (D169 part 2).
    with open(os.path.join(ROOT, "validation", "literature", "mixture-density", "subset-without-constants.csv"),
              encoding="utf-8") as fh:
        rows += list(csv.DictReader(fh))
    path = os.path.join(ROOT, "validation", "tools", "d167_measured.json")
    measured = {}
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            measured = json.load(fh)
    systems = {}
    for r in rows:
        systems.setdefault(r["system"], []).append(r)
    saturated = "methane + n-decane, saturated liquid"
    with open(os.path.join(ROOT, "validation", "literature", "mixture-density", "saturated-methane-n-decane.csv"),
              encoding="utf-8") as fh:
        for x, t, p, rho, _ in list(csv.reader(fh))[1:]:
            systems.setdefault(saturated, []).append(
                {"T K": t, "P Pa": p, "rho kg/m3": rho, "x (in the order of the system)": f"{x};{1.0 - float(x):.4f}"})
    for system, pts in systems.items():
        for package in ("pr", "srk"):
            got = measured.get(f"{system} {package}")
            lock = math.ceil(15.0 * got) / 10.0 if got is not None else 100.0
            report = {"abs": 1e12}
            checks = [
                {"path": "rms", "expected": 0.0, "tol": {"abs": lock}, "tier": "black-box", "blocking": True, "source": SRC,
                 "tolReason": f"regression lock: 1.5 times the RMS error measured, {got} %, on this subset; not an accuracy claim"},
                {"path": "n_two_phase", "expected": 0.0, "tol": report, "tier": "black-box", "blocking": False, "source": SRC,
                 "tolReason": "report-only: points the EOS splits, left out; no band"},
            ] + [
                {"path": p, "expected": 0.0, "tol": report, "tier": "black-box", "blocking": False, "source": SRC,
                 "tolReason": f"report-only: {why}; no band"}
                for p, why in (("bias", "mean error, %"), ("max", "largest error, %"),
                               ("rms_hysys", "RMS error of HYSYS's rule at every temperature (costaldHysys), %"))
            ]
            name = system.replace(",", "").replace(" + ", "-").replace(" ", "-")
            with open(os.path.join(OUT, f"V075-{name}-{package}.json"), "w", encoding="utf-8", newline="\n") as fh:
                json.dump({
                    "id": "V075",
                    "part": f"{system}, {package.upper()}",
                    "title": f"Measured densities of {system} against the default density method ({package.upper()})",
                    "milestone": 5,
                    "target": "density.mixture",
                    "input": {"package": package, "compounds": system.split(",")[0].split(" + "),
                              **({"saturated": True} if system.endswith(", saturated liquid") else {}), "points": [
                        {"t": float(r["T K"]), "p": float(r["P Pa"]), "rho": float(r["rho kg/m3"]),
                         "x": [float(v) for v in r["x (in the order of the system)"].split(";")]} for r in pts]},
                    "checks": checks,
                }, fh, indent=2)
                fh.write("\n")
    hysys()


def hysys():
    """HYSYS's densities of R18 with its constants as inputs: parity of `costaldHysys`, and of the default up to Tr_m 0.95."""
    folder = os.path.join(ROOT, "validation", "hysys", "2026-12-23-R18")
    src = "HYSYS V15, R18 (validation/hysys/2026-12-23-R18/)"
    with open(os.path.join(folder, "constants.csv"), encoding="utf-8") as fh:
        const = {r["component"]: r for r in csv.DictReader(fh)}
    with open(os.path.join(folder, "densities.csv"), encoding="utf-8") as fh:
        rows = list(csv.DictReader(fh))
    for name in dict.fromkeys(r["set"] for r in rows):
        pts = [({k: float(v) for k, v in (q.split("=") for q in r["composition"].split(";"))}, r) for r in rows if r["set"] == name]
        comps = [c for c in const if any(c in z for z, _ in pts)]
        kij = [[comps.index(a), comps.index(b), k] for a, b, k in
               (("Methane", "n-Decane", 0.04360872507), ("Ethane", "Propane", 0.00126)) if a in comps and b in comps]
        for q in kij:
            q[:2] = sorted(q[:2])
        lock = {"path": "max", "expected": 0.0, "tol": {"abs": 0.05}, "tier": "black-box", "blocking": True, "source": src,
                "tolReason": "0.05 % of HYSYS's density; the rule was identified from these points with a largest difference of 0.040 %"}
        report = [(p, why) for p, why in (("rms", "costaldHysys, %"), ("n_above", "points above Tr_m 0.95"),
                                          ("default_rms_above", "the default above Tr_m 0.95, %"),
                                          ("default_max_above", "the default above Tr_m 0.95, largest, %"))]
        with open(os.path.join(OUT, f"V075-hysys-r18-{name}.json"), "w", encoding="utf-8", newline="\n") as fh:
            json.dump({
                "id": "V075",
                "part": f"HYSYS R18, {name}",
                "title": f"HYSYS's densities ({name}), PR: its rule at every temperature, and the default up to Tr_m 0.95",
                "milestone": 5,
                "target": "density.hysys",
                "input": {
                    "model": {"eos": "PR", "kij": kij},
                    "components": [{"name": c, "tc": float(const[c]["Tc K"]), "pc": float(const[c]["Pc Pa"]),
                                    "omega": float(const[c]["acentric factor"]),
                                    "molarMass": float(const[c]["molar mass kg/kmol"])} for c in comps],
                    "costald": [{"vstar": float(const[c]["COSTALD V* m3/kmol"]), "omegaSrk": float(const[c]["COSTALD omega_SRK"])}
                                for c in comps],
                    "points": [[[z.get(c, 0.0) for c in comps], float(r["T K"]), float(r["P Pa"]), float(r["density kg/m3"])]
                               for z, r in pts]},
                "checks": [lock, dict(lock, path="default_max_below")] + [
                    {"path": p, "expected": 0.0, "tol": {"abs": 1e12}, "tier": "black-box", "blocking": False, "source": src,
                     "tolReason": f"report-only: {why}; no band"} for p, why in report],
            }, fh, indent=1)
            fh.write("\n")


if __name__ == "__main__":
    main()
