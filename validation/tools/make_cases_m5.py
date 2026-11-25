#!/usr/bin/env python3
"""Validation case files for milestone 5, gas viscosity (task M5-1, D143).

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

V055: Chung (1988) on seven pure gases against CoolProp 8.0.0 (validation/reference/coolprop-8.0.0-gas-viscosity.csv),
fed the reference density (D143 Q10). Blocking at the AAD of Chung et al. (1988) Table III for the compound inside
that table's T and P range; report-only outside it and with the engine's own density. Propane in range is a known
failure (D143); hydrogen sulfide is refused (no dipole moment, D143 Q3).

V056: Chung and Lee-Gonzalez-Eakin on the measured viscosities of four natural gases of Lee, Gonzalez and Eakin (1966)
Tables 1 to 5 (validation/literature/gas-viscosity/), fed the measured density; report-only (D143 Q11). Pentanes,
hexanes and heptanes plus are taken as n-pentane, n-hexane, n-heptane; compositions normalised to 100 % (D143).

V061 (gas part): identities of Chung's method on random compositions of seven non-polar gases.

Run from the repository root: python3 -I validation/tools/make_cases_m5.py
"""
import csv
import json
import os
import random

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
OUT = os.path.join(ROOT, "validation", "cases", "m5")
REF = os.path.join(ROOT, "validation", "reference", "coolprop-8.0.0-gas-viscosity.csv")
LIT = os.path.join(ROOT, "validation", "literature", "gas-viscosity")
C88 = "Chung, Ajlan, Lee and Starling (1988) Table III"
COOLPROP = "CoolProp 8.0.0 (pinned; validation/reference/coolprop_gas_viscosity.py), viscosity correlation per row"

# Database name; C88 Table III: T range K, P range bar, AAD %. Hydrogen sulfide is not in Table III.
PURE = {
    "methane": ("Methane", (91, 511), (1, 680), 2.40),
    "ethane": ("Ethane", (311, 444), (4, 544), 1.90),
    "propane": ("Propane", (173, 411), (7, 544), 2.18),
    "n-butane": ("N-butane", (213, 444), (7, 544), 2.13),
    "nitrogen": ("Nitrogen", (183, 373), (1, 257), 1.24),
    "carbon-dioxide": ("Carbon dioxide", (297, 475), (1, 68), 1.96),
    "hydrogen-sulfide": ("Hydrogen sulfide", None, None, None),
}
PROPANE_REASON = (
    "KNOWN FAILURE (D143, coordinator under the owner's delegation of 2026-11-25): 3.31 % in range against 2.18 %. "
    "The in-range grid points sit at 375 to 400 K near Tc (369.9 K) and reduced density 1.4 to 2.1, where Chung is "
    "-4 to -5.6 %; Table III's 136 propane points are mostly liquid; the dilute values are +2.2 to +3.2 % (Chung et al. "
    "1984 Table II gives propane 1.48 % AAD). No change to the database Vc, no trimming of the grid."
)

LGE_MAP = {"nitrogen": "Nitrogen", "carbon dioxide": "Carbon dioxide", "helium": "Helium", "methane": "Methane",
           "ethane": "Ethane", "propane": "Propane", "n-butane": "N-butane", "i-butane": "Isobutane",
           "pentanes": "N-pentane", "hexanes": "N-hexane", "heptanes plus": "N-heptane"}


def write(name, case):
    with open(os.path.join(OUT, name), "w", encoding="utf-8", newline="\n") as fh:
        json.dump(case, fh, indent=2)
        fh.write("\n")


def acc(path, tol, blocking, source, reason, status=None):
    c = {"path": path, "expected": 0.0, "tol": {"abs": tol}, "tier": "accuracy", "blocking": blocking,
         "source": source, "tolReason": reason}
    if status:
        c["status"] = status
    return c


def ident(path, expected, source, reason):
    return {"path": path, "expected": float(expected), "tol": {"abs": 0.0}, "tier": "identity", "blocking": True,
            "source": source, "tolReason": reason}


def v055():
    rows = list(csv.DictReader(open(REF, encoding="utf-8")))
    for key, (name, rk, rb, aad) in PURE.items():
        pts = [[float(r["t_K"]), float(r["p_Pa"]), float(r["rho_mol_per_m3"]), float(r["eta_Pa_s"])]
               for r in rows if r["compound"] == key]
        inp = {"compound": name, "method": "chung", "rangeK": list(rk or (0, 0)), "rangeBar": list(rb or (0, 0)),
               "points": pts}
        if aad is None:
            checks = [ident("refused", 1, "D143 Q3: a polar compound without a dipole moment is refused",
                            "an identity: the database has no dipole moments (a data task after M5)")]
        else:
            n_in = sum(1 for t, p, _, _ in pts if rk[0] <= t <= rk[1] and rb[0] <= p * 1e-5 <= rb[1])
            band = f"{C88}: {aad} % AAD for {key}"
            checks = [
                acc("aad_in", aad, True, f"{COOLPROP}; limit {C88}",
                    PROPANE_REASON if key == "propane" else band + " (D143 Q10), inside its T and P range",
                    "known-failure" if key == "propane" else None),
                ident("n_in", n_in, "the grid inside Table III's range", "a count"),
                acc("aad_out", aad, False, f"{COOLPROP}; limit {C88}", band + "; report-only outside its range"),
                acc("aad_engine_density", aad, False, f"{COOLPROP}; limit {C88}",
                    band + "; report-only: Chung fed the engine's Peng-Robinson density, every point"),
            ]
        write(f"V055-chung-{key}.json", {
            "id": "V055", "part": key,
            "title": f"Chung gas viscosity of {key} against CoolProp 8.0.0, fed the reference density, "
                     f"{len(pts)} points",
            "milestone": 5, "target": "transport.gas_viscosity_pure", "input": inp, "checks": checks})
        print(f"V055 {key}: {len(pts)} points")


def v056():
    comp = list(csv.DictReader(open(os.path.join(LIT, "lee-1966-natural-gas-compositions.csv"), encoding="utf-8")))
    names = [LGE_MAP[r["constituent"]] for r in comp]
    gases = {f"gas{g}": [float(r[f"gas{g}"]) for r in comp] for g in range(1, 5)}
    data = list(csv.DictReader(open(os.path.join(LIT, "lee-1966-natural-gas-viscosity.csv"), encoding="utf-8")))
    pts = [[f"gas{r['gas']}", (float(r["t_F"]) + 459.67) / 1.8, float(r["p_psia"]) * 6894.757293168,
            float(r["rho_g_per_cm3"]) * 1e3, float(r["mu_E_micropoise"]) * 1e-7, 1 if r["note"] else 0] for r in data]
    src = "Lee, Gonzalez and Eakin (1966) Tables 1 to 5, measured viscosity and density (D143 Q11)"
    for method, label, tol, why in [
        ("chung", "Chung", 9.19, "Chung et al. (1988) Table VII: 9.19 % AAD, dense nonpolar mixtures; report-only"),
        ("leeGonzalezEakin", "Lee-Gonzalez-Eakin", 2.69,
         "Lee et al. (1966) p. 999: Eqs. 6 to 9 reproduce their data with a standard deviation of 2.69 %; in-sample for "
         "these gases; report-only"),
    ]:
        checks = [acc("aad", tol, False, src, why + "; every point"),
                  acc("aad_unflagged", tol, False, src,
                      why + "; without the three points non-monotonic in P at fixed T (D143)"),
                  ident("n", len(pts), src, "a count"),
                  ident("n_unflagged", sum(1 for p in pts if p[5] == 0), src, "a count")]
        write(f"V056-{method}-lee-1966.json", {
            "id": "V056", "part": f"{label}, Lee et al. 1966",
            "title": f"{label} gas viscosity of four natural gases (Lee, Gonzalez and Eakin 1966), fed the measured "
                     f"density, {len(pts)} points",
            "milestone": 5, "target": "transport.gas_viscosity_data",
            "input": {"method": method, "compounds": names, "gases": gases, "points": pts}, "checks": checks})
        print(f"V056 {method}: {len(pts)} points")


# Langelandsvik et al. (2007) Table 2 and Schley et al. (2004) Table I constituents -> database names (D143 follow-up).
# Lumped fractions are taken as the normal alkane of their carbon number, "argon + oxygen" as argon, xylene(s) as
# m-xylene; the 0.0006 mol % water of Langelandsvik's sample 1 is left out (Chung refuses water without a dipole
# moment, D143 Q3) and every composition is normalised to 100 %.
PAPER_MAP = {"hydrogen": "Hydrogen", "helium": "Helium", "argon + oxygen": "Argon", "oxygen + argon": "Argon",
             "nitrogen": "Nitrogen", "carbon dioxide": "Carbon dioxide", "methane": "Methane", "ethane": "Ethane",
             "propane": "Propane", "n-butane": "N-butane", "i-butane": "Isobutane", "isobutane": "Isobutane",
             "n-pentane": "N-pentane", "i-pentane": "Isopentane", "isopentane": "Isopentane",
             "neo-pentane": "Neopentane", "neopentane": "Neopentane", "hexanes": "N-hexane", "heptanes": "N-heptane",
             "octanes": "N-octane", "nonanes": "N-nonane", "decanes+": "N-decane", "C10 plus higher": "N-decane",
             "benzene": "Benzene", "toluene": "Toluene", "xylene": "m-Xylene", "xylenes": "m-Xylene"}
LEFT_OUT = {"water"}


def paper_gases(fname, cols, label):
    rows = list(csv.DictReader(open(os.path.join(LIT, fname), encoding="utf-8")))
    names = []
    for r in rows:
        n = r["constituent"]
        if n in LEFT_OUT:
            continue
        db = PAPER_MAP[n]
        if db not in names:
            names.append(db)
    gases = {}
    for c in cols:
        z = [0.0] * len(names)
        for r in rows:
            if r["constituent"] in LEFT_OUT:
                continue
            z[names.index(PAPER_MAP[r["constituent"]])] += float(r[c])
        gases[label(c)] = z
    return names, gases


def v056_papers():
    src_l = ("Langelandsvik, Solvang, Rousselet, Metaxa and Assael (2007) Tables 2 to 5: vibrating-wire viscosity "
             "(uncertainty +-1 %), density by AGA8-DX92 as tabulated")
    names, gases = paper_gases("langelandsvik-2007-compositions.csv", ["sample1", "sample2", "sample3"],
                               lambda c: "sample" + c[-1])
    data = list(csv.DictReader(open(os.path.join(LIT, "langelandsvik-2007-viscosity.csv"), encoding="utf-8")))
    pts_l = [[f"sample{r['sample']}", float(r["t_K"]), float(r["p_MPa"]) * 1e6, float(r["rho_kg_per_m3"]),
              float(r["eta_uPa_s"]) * 1e-6, 0] for r in data]
    src_s = ("Schley, Jaeschke, Kuchenmeister and Vogel (2004) Tables I, III, IV: vibrating-wire viscosity "
             "(uncertainty +-0.5 %), density by ISO 12213 as tabulated; flagged: influenced by slip (excluded by the "
             "authors)")
    names_s, gases_s = paper_gases("schley-2004-compositions.csv", ["H", "L"], lambda c: "gas" + c)
    data = list(csv.DictReader(open(os.path.join(LIT, "schley-2004-viscosity.csv"), encoding="utf-8")))
    pts_s = [[f"gas{r['gas']}", float(r["t_K"]), float(r["p_MPa"]) * 1e6, float(r["rho_mol_per_L"]) * 1e3,
              float(r["eta_uPa_s"]) * 1e-6, 1 if r["slip"] == "a" else 0] for r in data]
    rul = "ruled 2026-11-25 by the coordinator under the owner's delegation (D143)"
    unc = {"langelandsvik-2007": "data uncertainty +-1 %", "schley-2004": "data uncertainty +-0.5 %"}
    for method, label in [("chung", "Chung"), ("leeGonzalezEakin", "Lee-Gonzalez-Eakin")]:
        for key, paper, src, nm, gs, pts, extra in [
            ("langelandsvik-2007", "Langelandsvik et al. 2007", src_l, names, gases, pts_l, {}),
            ("schley-2004", "Schley et al. 2004", src_s, names_s, gases_s, pts_s, {"molarDensity": True}),
        ]:
            extra = {**extra, "inDomain": True}
            n_flag = sum(1 for p in pts if p[5] == 0)
            if method == "chung":
                why = "Chung et al. (1988) Table VII: 9.19 % AAD, dense nonpolar mixtures (the method's stated class deviation)"
                checks = [acc("aad_unflagged", 9.19, True, src, f"{why}; blocking, {rul}; {unc[key]}; without slip points"),
                          acc("aad", 9.19, False, src, why + "; report-only, every point")]
                checks += [acc(f"aad[{g}]", 9.19, False, src, why + f"; report-only, {g}") for g in gs]
            else:
                why = "Lee et al. (1966) p. 999: standard deviation 2.69 % for natural gases (the method's stated deviation)"
                n_dom = 55 if key == "schley-2004" else 0
                checks = []
                if n_dom:
                    checks.append(acc("aad_in_domain", 2.69, True, src,
                                      f"{why}; blocking on the points where LGE raises no warning (T 310.93 to 444.26 K, "
                                      f"P <= 55.158 MPa, natural-gas composition: gas H at 320 K), {rul}; {unc[key]}"))
                checks.append(ident("n_in_domain", n_dom, src, "a count: points where LGE raises no warning"))
                checks += [acc("aad", 2.69, False, src, why + "; report-only, every point"),
                           acc("aad_unflagged", 2.69, False, src, why + "; report-only, without slip points")]
                checks += [acc(f"aad[{g}]", 2.69, False, src, why + f"; report-only, {g}") for g in gs]
            checks += [ident("n", len(pts), src, "a count"), ident("n_unflagged", n_flag, src, "a count")]
            write(f"V056-{method}-{key}.json", {
                "id": "V056", "part": f"{label}, {paper}",
                "title": f"{label} gas viscosity of the natural gases of {paper}, fed the paper's density, "
                         f"{len(pts)} points (out-of-sample)",
                "milestone": 5, "target": "transport.gas_viscosity_data",
                "input": {"method": method, "compounds": nm, "gases": gs, "points": pts, **extra},
                "checks": checks})
            print(f"V056 {method} {key}: {len(pts)} points")


def v061():
    names = ["Methane", "Ethane", "Propane", "N-butane", "Nitrogen", "Carbon dioxide", "N-hexane"]
    rng = random.Random(143)
    comps = []
    for _ in range(20):
        z = [rng.random() for _ in names]
        s = sum(z)
        comps.append([v / s for v in z])
    states = [[250.0, 10.0], [300.0, 400.0], [350.0, 5000.0], [400.0, 10000.0], [500.0, 1000.0]]
    src = "THERMO-DESIGN 12A.2 consistency tests; VALIDATION V061"
    write("V061-gas-viscosity-chung-identities.json", {
        "id": "V061", "part": "gas viscosity, Chung",
        "title": "Chung gas viscosity: pure limit, order invariance, dilute limit, positivity on 20 random compositions "
                 "of seven non-polar gases",
        "milestone": 5, "target": "transport.gas_viscosity_identities",
        "input": {"compounds": names, "compositions": comps, "states": states},
        "checks": [
            {"path": "pure_limit", "expected": 0.0, "tol": {"abs": 1e-9}, "tier": "identity", "blocking": True,
             "source": src, "tolReason": "V061: pure-component limit 1e-9 relative"},
            {"path": "order", "expected": 0.0, "tol": {"abs": 1e-12}, "tier": "identity", "blocking": True,
             "source": src, "tolReason": "V061: component-order invariance 1e-12"},
            {"path": "dilute_limit", "expected": 0.0, "tol": {"abs": 1e-6}, "tier": "identity", "blocking": True,
             "source": src, "tolReason": "V061: at 1 Pa Chung equals the dilute-gas equation (Chung et al. 1988 Eq. 6, "
                                         "the 1984 dilute gas) to 1e-6"},
            ident("not_positive_finite", 0, src, "every value positive and finite"),
        ]})
    print("V061 gas viscosity: 20 compositions x 5 states")
    # D141 Q3: the jump where the vapour / liquid label changes, Chung against Pedersen CS at the same state, near
    # each fluid's critical point (Tc, Pc from the database: methane 190.56 K, 4.60 MPa; propane 369.89 K, 4.25 MPa).
    jump_src = "D141 Q3: V061 reports the jump between Chung vapour and Pedersen liquid at a label change"
    for part, names, x, states in [
        ("methane", ["Methane"], [1.0], [[t, p] for t in (185.0, 190.0, 195.0, 200.0) for p in (4.0e6, 4.6e6, 5.5e6)]),
        ("propane", ["Propane"], [1.0], [[t, p] for t in (360.0, 370.0, 380.0) for p in (3.8e6, 4.3e6, 5.0e6)]),
        ("methane-propane", ["Methane", "Propane"], [0.6, 0.4],
         [[t, p] for t in (300.0, 320.0, 340.0) for p in (8.0e6, 9.5e6, 11.0e6)]),
    ]:
        write(f"V061-vapour-liquid-jump-{part}.json", {
            "id": "V061", "part": f"vapour / liquid jump, {part}",
            "title": f"Chung (vapour default) against Pedersen CS (liquid default) at the same state near the critical "
                     f"point of {part}: the jump at a label change, report-only",
            "milestone": 5, "target": "transport.vapour_liquid_jump",
            "input": {"compounds": names, "x": x, "states": states},
            "checks": [
                acc("jump_mean_abs", 10.0, False, jump_src,
                    "report-only (D141 Q3): no tolerance is ruled; 10 % shown for scale"),
                acc("jump_max_abs", 10.0, False, jump_src,
                    "report-only (D141 Q3): no tolerance is ruled; 10 % shown for scale"),
                ident("n", len(states), jump_src, "a count"),
            ]})


def main():
    os.makedirs(OUT, exist_ok=True)
    v055()
    v056()
    v056_papers()
    v061()


if __name__ == "__main__":
    main()
