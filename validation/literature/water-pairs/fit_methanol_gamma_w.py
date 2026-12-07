"""M4-14 (D134): refit methanol / water on the water activity coefficient, under the owner's ruling.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Standard library only; the engine evaluates every point (`cargo build --release -p fs-validation --bin
eval-water-pairs`). Run from the repository root:
    python validation/literature/water-pairs/fit_methanol_gamma_w.py [--out d134_results.json]

Owner's ruling (2026-11-19, fixed before the fit):
- Objective (A): least squares in ln gamma_w (water) on Kurihara 1995's printed gamma2, the points with methanol
  mole fraction x_m <= 0.35 (the hydrate range). The engine's gamma_w is a_w / x_w (`a_w` point kind: liquid roots
  at the printed T and P). ln(a_w model / a_w printed) = ln(gamma_w model / gamma_w printed).
- Pass requires both, out-of-sample on Kurihara 1993:
  - gamma_w AAD <= 0.010 (absolute) against the printed gamma2, points with x_m <= 0.35;
  - D130's standard: bubble T AAD <= 1.0 K and vapour water fraction AAD <= 0.02 (all 20 points).
- Forms in D130 order: the constant, then k0 + k1 T and k0 + k2 / T (D130's searches). If none passes, methanol /
  water goes on the CPA list; no further variants.
Reported, not judged: bubble P and y on Kurihara 1995 (all 52 points), gamma_w on all points of both papers.
"""

import csv
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fit_water_pairs as fw  # noqa: E402

HERE = fw.HERE
PAIR = "Methanol"
XM_CAP = 0.35
GW_LIMIT = 0.010
BT_LIMIT = 1.0
Y_LIMIT = 0.02
D130_K = -0.0729


def read(name):
    with open(os.path.join(HERE, name), encoding="utf-8") as f:
        return [r for r in csv.DictReader(f) if r["system"] == "methanol / water"]


def points():
    pts = []

    def add(kind, t, p, x_w, v, set_, role, gamma=None):
        pts.append({"pair": PAIR, "kind": kind, "T_K": f"{t:.4f}", "P_Pa": f"{p:.3f}", "x_w": f"{x_w:.6f}",
                    "T": t, "v": v, "set": set_, "role": role, "x_m": 1.0 - x_w, "gamma": gamma, "i": len(pts)})

    for r in read("kurihara1995_alcohol_water_isothermal.csv"):
        x1 = float(r["x1_alcohol"])
        if x1 in (0.0, 1.0):
            continue
        t, p, xw = float(r["T_K"]), float(r["P_kPa"]) * 1e3, 1.0 - x1
        g = float(r["gamma2_printed"])
        add("a_w", t, p, xw, g * xw, "k1995", "fit" if x1 <= XM_CAP else "report", g)
        add("bubble_p", t, 0.0, xw, p, "k1995", "report")
        add("y_w_t", t, 0.0, xw, 1.0 - float(r["y1_alcohol"]), "k1995", "report")
    for r in read("kurihara1993_alcohol_water_isobaric.csv"):
        x1 = float(r["x1_alcohol"])
        if x1 in (0.0, 1.0):
            continue
        t, p, xw = float(r["T_K"]), float(r["P_kPa"]) * 1e3, 1.0 - x1
        g = float(r["gamma2_printed"])
        add("a_w", t, p, xw, g * xw, "k1993", "oos" if x1 <= XM_CAP else "report", g)
        add("bubble_t", t, p, xw, t, "k1993", "oos")
        add("y_w_p", t, p, xw, 1.0 - float(r["y1_alcohol"]), "k1993", "oos")
    return pts


def gw_stats(sel, model):
    """gamma_w model - printed (absolute)."""
    ds = [model[p["i"]] / (1.0 - p["x_m"]) - p["gamma"] for p in sel if model.get(p["i"]) is not None]
    n = max(len(ds), 1)
    return {"n": len(sel), "solved": len(ds), "aad": sum(abs(d) for d in ds) / n, "bias": sum(ds) / n,
            "worst": max(ds, key=abs) if ds else 0.0}


def evaluate(eng, pts, k):
    m = eng.run(PAIR, [k])[0]
    pick = lambda set_, kind, roles: [p for p in pts if p["set"] == set_ and p["kind"] == kind and p["role"] in roles]
    gw_oos = gw_stats(pick("k1993", "a_w", {"oos"}), m)
    bt = fw.stats(pick("k1993", "bubble_t", {"oos"}), m)
    yw = fw.stats(pick("k1993", "y_w_p", {"oos"}), m)
    ok = (gw_oos["solved"] == gw_oos["n"] and gw_oos["aad"] <= GW_LIMIT and bt["solved"] == bt["n"]
          and bt["aad"] <= BT_LIMIT and yw["solved"] == yw["n"] and yw["aad"] <= Y_LIMIT)
    fit_sel = pick("k1995", "a_w", {"fit"})
    return {
        "k": list(k),
        "obj": fw.objective(fit_sel, m),
        "fit_gamma_w": gw_stats(fit_sel, m),
        "oos": {"gamma_w_xm_le_0.35": gw_oos, "bubble_t": bt, "y_w_p": yw},
        "report": {
            "k1995_bubble_p": fw.stats(pick("k1995", "bubble_p", {"report"}), m),
            "k1995_y_w_t": fw.stats(pick("k1995", "y_w_t", {"report"}), m),
            "k1995_gamma_w_all": gw_stats(pick("k1995", "a_w", {"fit", "report"}), m),
            "k1993_gamma_w_all": gw_stats(pick("k1993", "a_w", {"oos", "report"}), m),
        },
        "pass": ok,
        "why": (f"gamma_w {gw_oos['aad']:.4f} ({gw_oos['solved']}/{gw_oos['n']}; limit {GW_LIMIT}); "
                f"bubble_t {bt['aad']:.3f} K ({bt['solved']}/{bt['n']}; limit {BT_LIMIT}); "
                f"y_w_p {yw['aad']:.4f} ({yw['solved']}/{yw['n']}; limit {Y_LIMIT})"),
    }


def main():
    out_path = sys.argv[sys.argv.index("--out") + 1] if "--out" in sys.argv else None
    pts = points()
    eng = fw.Engine(pts)
    fit_sel = [p for p in pts if p["set"] == "k1995" and p["kind"] == "a_w" and p["role"] == "fit"]
    tref = sum(p["T"] for p in fit_sel) / len(fit_sel)
    tried = []
    kc = fw.fit_const(eng, PAIR, fit_sel)
    r = evaluate(eng, pts, (kc, 0.0, 0.0))
    r["form"] = "const"
    tried.append(r)
    if not r["pass"]:
        for form in ("k1T", "k2overT"):
            kk = fw.fit_two(eng, PAIR, fit_sel, form, tref, kc)
            if kk is None:
                tried.append({"form": form, "k": None, "pass": False, "why": "not identifiable"})
                continue
            r2 = evaluate(eng, pts, kk)
            r2["form"] = form
            tried.append(r2)
    passing = [t for t in tried if t["pass"]]
    d130 = evaluate(eng, pts, (D130_K, 0.0, 0.0))
    d130["form"] = "D130 shipped constant (reference)"
    res = {"pair": PAIR, "x_m_cap": XM_CAP, "fit_points": len(fit_sel), "tried": tried, "d130_reference": d130,
           "adopted": (passing[0]["form"] if passing else None), "cpa_list": not passing}
    if out_path:
        with open(out_path, "w", encoding="utf-8", newline="\n") as f:
            json.dump(res, f, indent=1)
    for t in tried + [d130]:
        if t.get("k") is None:
            print(f"{t['form']}: {t['why']}")
            continue
        rp = t["report"]
        print(f"{t['form']:8s} k {t['k'][0]:+.5f} {t['k'][1]:+.4e} {t['k'][2]:+.4f} | fit gw AAD "
              f"{t['fit_gamma_w']['aad']:.4f} bias {t['fit_gamma_w']['bias']:+.4f} (n{t['fit_gamma_w']['n']}) | "
              f"{'PASS' if t['pass'] else 'FAIL'} {t['why']} | 1995 bubble P AAD {rp['k1995_bubble_p']['aad']:.2f} % "
              f"bias {rp['k1995_bubble_p']['bias']:+.2f} %, y {rp['k1995_y_w_t']['aad']:.4f}; gw all 1995 "
              f"{rp['k1995_gamma_w_all']['aad']:.4f}, 1993 {rp['k1993_gamma_w_all']['aad']:.4f}; "
              f"bubble T bias {t['oos']['bubble_t']['bias']:+.3f} K, oos gw bias {t['oos']['gamma_w_xm_le_0.35']['bias']:+.4f}")
    print("adopted:", res["adopted"], "| CPA list:", res["cpa_list"])


if __name__ == "__main__":
    main()
