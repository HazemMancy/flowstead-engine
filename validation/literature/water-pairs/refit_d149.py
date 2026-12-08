"""D149: the water-pair k_ij refitted after the critical-constants audit changed Tc, pc, Vc and omega of n-heptane,
methanol and ethanol (coordinator's ruling Q1 (a): D130's procedure, data, objective and held-out sets unchanged).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Standard library only; the engine binary `eval-water-pairs` must be built from the current database. Run from the
repository root:
    python validation/literature/water-pairs/refit_d149.py [--out d149_results.json]

1. `fit_water_pairs.main()` on the three pairs only (D130's objective, splits and pass standard).
2. Methanol: D134's gamma_w statistics (`fit_methanol_gamma_w.evaluate`) for the D130 k and the refitted k.
3. Ethanol: D131 rule 3's measures (fit-set bubble P and y, out-of-sample bubble T and y) for k = 0, the shipped
   D130 constant and the refitted constant.
The "before" record (the database before D149) is in d149_results.json under "before", from the same script run on
the previous compound files.
"""

import json
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fit_methanol_gamma_w as G  # noqa: E402
import fit_water_pairs as F  # noqa: E402

PAIRS = ("Methanol", "Ethanol", "N-heptane")
D130_K = {"Methanol": -0.0729, "Ethanol": -0.0988}
LOAD_ALL = F.load


def pair_points(names):
    pts = [p for p in LOAD_ALL() if p["pair"] in names]
    for i, p in enumerate(pts):
        p["i"] = i
    return pts


def refit():
    orig = LOAD_ALL
    F.load = lambda: pair_points(PAIRS)
    tmp = os.path.join(tempfile.mkdtemp(prefix="d149-"), "fit.json")
    argv = sys.argv
    sys.argv = [argv[0], "--out", tmp]
    try:
        F.main()
    finally:
        F.load, sys.argv = orig, argv
    with open(tmp, encoding="utf-8") as f:
        return json.load(f)["pairs"]


def checks(fits):
    out = {}
    pts = G.points()
    eng = F.Engine(pts)
    for k in sorted({D130_K["Methanol"], fits["Methanol"]["k"][0]}):
        r = G.evaluate(eng, pts, (k, 0.0, 0.0))
        out[f"methanol_d134_k{k}"] = {"fit_gamma_w": r["fit_gamma_w"], "oos": r["oos"], "report": r["report"]}
    ep = pair_points(("Ethanol",))
    e2 = F.Engine(ep)
    fit = [p for p in ep if p["role"] == "fit"]
    oos = [p for p in ep if p["role"] == "oos"]
    for k in sorted({0.0, D130_K["Ethanol"], fits["Ethanol"]["k"][0]}):
        m = e2.run("Ethanol", [(k, 0.0, 0.0)])[0]
        out[f"ethanol_d131_k{k}"] = {"fit": F.by_kind(fit, m), "oos": F.by_kind(oos, m)}
    return out


def main():
    fits = refit()
    res = {"fits": fits, "checks": checks(fits)}
    if "--out" in sys.argv:
        path = sys.argv[sys.argv.index("--out") + 1]
        old = {}
        if os.path.exists(path):
            with open(path, encoding="utf-8") as f:
                old = json.load(f)
        old["before" if "--before" in sys.argv else "after"] = res
        with open(path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(old, f, indent=1)


if __name__ == "__main__":
    main()
