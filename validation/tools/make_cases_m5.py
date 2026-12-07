#!/usr/bin/env python3
"""Validation case files for milestone 5, gas viscosity (task M5-1, D143).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

V055: Chung (1988) on seven pure gases against CoolProp 8.0.0 (validation/reference/coolprop-8.0.0-gas-viscosity.csv),
fed the reference density (D143 Q10). Blocking at the AAD of Chung et al. (1988) Table III for the compound inside
that table's T and P range; report-only outside it and with the engine's own density. Propane in range is a known
failure (D143); hydrogen sulfide is refused (no dipole moment, D143 Q3).

V056: Chung and Lee-Gonzalez-Eakin on the measured viscosities of four natural gases of Lee, Gonzalez and Eakin (1966)
Tables 1 to 5 (validation/literature/gas-viscosity/), fed the measured density; report-only (D143 Q11). Pentanes,
hexanes and heptanes plus are taken as n-pentane, n-hexane, n-heptane; compositions normalised to 100 % (D143).

V061 (gas part): identities of Chung's method on random compositions of seven non-polar gases.

V059 and V061 (conductivity part, task M5-3, D146): Chung thermal conductivity of pure fluids against CoolProp 8.0.0
and its identities.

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


# V059 (task M5-3, D146 Q7): Chung thermal conductivity against CoolProp 8.0.0
# (validation/reference/coolprop-8.0.0-conductivity.csv), fed the reference density. Database name, phase; C88 Table V:
# T range K, P range bar, AAD %. Hydrogen sulfide is not in Table V and is refused (no dipole moment).
REF_K = os.path.join(ROOT, "validation", "reference", "coolprop-8.0.0-conductivity.csv")
C88_V = "Chung, Ajlan, Lee and Starling (1988) Table V"
COOLPROP_K = ("CoolProp 8.0.0 (pinned; validation/reference/coolprop_conductivity.py), conductivity correlation per row "
              "(critical enhancement included in its total)")
COND = {
    "methane": ("Methane", "vapour", (119, 726), (1, 1247), 2.90),
    "ethane": ("Ethane", "vapour", (199, 800), (1, 1194), 4.23),
    "propane": ("Propane", "vapour", (112, 444), (1, 674), 4.30),
    "n-butane": ("N-butane", "vapour", (277, 444), (1, 345), 4.12),
    "nitrogen": ("Nitrogen", "vapour", (298, 348), (6, 1015), 7.30),
    "carbon-dioxide": ("Carbon dioxide", "vapour", (300.65, 300.65), (6, 59), 5.49),
    "hydrogen-sulfide": ("Hydrogen sulfide", "vapour", None, None, None),
    "n-hexane": ("n-hexane", "liquid", (273, 633), (1, 500), 4.92),
    "n-heptane": ("n-heptane", "liquid", (192, 633), (1, 500), 3.85),
    "n-decane": ("n-decane", "liquid", (253, 433), (1, 1), 4.19),
    "toluene": ("toluene", "liquid", (193, 373), (1, 1), 8.58),
}
# M5-3a (D146, the coordinator under the owner's order of 2026-12-07): no hydrocarbon default yet, so the Chung and
# Pedersen comparisons are report-only; M5-3b sets the blocking gas and liquid limits.
M53A_REPORT = ("report-only in M5-3a (D146): Chung and Pedersen CS are options, no hydrocarbon default yet; the "
               "blocking limits are set in M5-3b")
# The blocking rule, fixed before any result was looked at (D146 Q7, the owner's ruling of 2026-12-07).
FILTER_RULE = (
    "D146 Q7 (owner's ruling 2026-12-07; rule fixed in this file before any result): blocking on the points inside "
    "Table V's T and P range whose CoolProp critical-enhancement part is below 1 % of its total (Table V's data are all "
    "outside the critical region; Chung models no enhancement); methane, whose CoolProp model does not separate the "
    "term, on every in-range point; a saturated-liquid point at or below 1 bar counts as 1 bar"
)


def v059():
    rows = list(csv.DictReader(open(REF_K, encoding="utf-8")))
    for key, (name, phase, rk, rb, aad) in COND.items():
        pts = []
        for r in rows:
            if r["compound"] != key:
                continue
            lam = float(r["lambda_W_per_m_K"]) if r["lambda_W_per_m_K"] else 0.0
            frac = float(r["lambda_critical"]) / lam if r["separated"] == "1" else -1.0
            pts.append([float(r["t_K"]), float(r["p_Pa"]), float(r["rho_mol_per_m3"]), lam, frac,
                        1.0 if r["state"] == "saturated" else 0.0])
        inp = {"compound": name, "phase": phase, "rangeK": list(rk or (0, 0)), "rangeBar": list(rb or (0, 0)),
               "criticalFractionMax": 0.01, "points": pts}
        if aad is None:
            inp["points"] = pts[:1]
            checks = [ident("refused", 1, "D143 Q3, D146 Q6: a polar compound without a dipole moment is refused",
                            "an identity: the database has no dipole moments (a data task after M5); CoolProp 8.0.0 "
                            "has no conductivity model for H2S")]
        else:
            band = f"{C88_V}: {aad} % AAD for {key}"
            checks = [
                acc("aad_in", aad, False, f"{COOLPROP_K}; limit {C88_V}",
                    f"{band}; {FILTER_RULE}; {M53A_REPORT}"),
                acc("aad_in_all", aad, False, f"{COOLPROP_K}; limit {C88_V}",
                    band + "; report-only, every in-range point including the critical region"),
                acc("aad_out", aad, False, f"{COOLPROP_K}; limit {C88_V}", band + "; report-only outside its range"),
                acc("aad_engine_density", aad, False, f"{COOLPROP_K}; limit {C88_V}",
                    band + "; report-only: Chung fed the engine's density (Peng-Robinson vapour, COSTALD liquid)"),
            ]
        write(f"V059-chung-{key}.json", {
            "id": "V059", "part": key,
            "title": f"Chung thermal conductivity of {key} ({phase}) against CoolProp 8.0.0, fed the reference "
                     f"density, {len(inp['points'])} points",
            "milestone": 5, "target": "transport.conductivity_pure", "input": inp, "checks": checks})
        print(f"V059 {key}: {len(inp['points'])} points")


def v061_conductivity():
    names = ["Methane", "Ethane", "Propane", "N-butane", "Nitrogen", "Carbon dioxide", "N-hexane"]
    rng = random.Random(146)
    comps = []
    for _ in range(20):
        z = [rng.random() for _ in names]
        s = sum(z)
        comps.append([v / s for v in z])
    states = [[250.0, 10.0, 3.5], [300.0, 400.0, 4.5], [350.0, 5000.0, 6.0], [400.0, 10000.0, 8.0],
              [500.0, 1000.0, 12.0]]
    src = "THERMO-DESIGN 12A.4 consistency tests; VALIDATION V061; D146 Q9"
    write("V061-conductivity-chung-identities.json", {
        "id": "V061", "part": "thermal conductivity, Chung",
        "title": "Chung thermal conductivity: pure limit, order invariance, dilute limit, positivity on 20 random "
                 "compositions of seven non-polar gases",
        "milestone": 5, "target": "transport.conductivity_identities",
        "input": {"compounds": names, "compositions": comps, "states": states},
        "checks": [
            {"path": "pure_limit", "expected": 0.0, "tol": {"abs": 1e-9}, "tier": "identity", "blocking": True,
             "source": src, "tolReason": "V061: pure-component limit 1e-9 relative"},
            {"path": "order", "expected": 0.0, "tol": {"abs": 1e-12}, "tier": "identity", "blocking": True,
             "source": src, "tolReason": "V061: component-order invariance 1e-12"},
            {"path": "dilute_limit", "expected": 0.0, "tol": {"abs": 1e-6}, "tier": "identity", "blocking": True,
             "source": src, "tolReason": "V061: at 1 Pa Chung equals the dilute-gas conductivity (Chung et al. 1988 "
                                         "Eq. 9) to 1e-6"},
            ident("not_positive_finite", 0, src, "every value positive and finite"),
        ]})
    print("V061 conductivity: 20 compositions x 5 states")


# V059 (D146 step 2, rulings C1 to C15): Pedersen corresponding-states conductivity on the same CoolProp points. Rule
# fixed in this file before any result: liquids blocking at the stated deviation over all their points (C12b); gases
# report-only beside Chung (the coordinator's addition: the vapour default is not changed here).
PF87 = "Pedersen and Fredenslund (1987) p. 185: AAD 8.7 %, BIAS 0.5 % on the oil fractions of Baltatu (1984)"
PF87_LIMIT = 8.7
# D146 step 2b: 8.7 % is pooled over oil fractions only (PF87 p. 185 Sec. 5); no source gives a pure-liquid AAD, so it
# is shown for scale, not taken as a pass/fail limit.
PF87_POOLED = ("8.7 % is pooled over oil fractions (Pedersen and Fredenslund 1987 p. 185, Sec. 5); no source states a "
               "pure-fluid AAD, so it is shown for scale only (D146 step 2b)")
CS_RULE = ("D146 C12b (coordinator under the owner's delegation of 2026-12-07; rule fixed in this file before any "
           "result): every point of the fluid, no range or critical filter (Pedersen and Fredenslund state no range)")


def v059_pedersen():
    rows = list(csv.DictReader(open(REF_K, encoding="utf-8")))
    for key, (name, phase, rk, rb, aad) in COND.items():
        if aad is None:
            continue
        pts = []
        for r in rows:
            if r["compound"] != key:
                continue
            pts.append([float(r["t_K"]), float(r["p_Pa"]), float(r["rho_mol_per_m3"]),
                        float(r["lambda_W_per_m_K"]), -1.0, 1.0 if r["state"] == "saturated" else 0.0])
        inp = {"compound": name, "phase": phase, "method": "pedersenCs", "rangeK": [0.0, 1.0e4],
               "rangeBar": [0.0, 1.0e5], "criticalFractionMax": 1.0, "points": pts}
        reason = (f"{PF87}; {CS_RULE}; {PF87_POOLED}; {M53A_REPORT}"
                  + ("; the vapour is evaluated on methane's lightest BWR root (D146 step 2b Q3)"
                     if phase == "vapour" else ""))
        write(f"V059-pedersen-{key}.json", {
            "id": "V059", "part": f"{key}, Pedersen CS",
            "title": f"Pedersen corresponding-states thermal conductivity of {key} ({phase}) against CoolProp 8.0.0, "
                     f"{len(pts)} points",
            "milestone": 5, "target": "transport.conductivity_pure", "input": inp,
            "checks": [acc("aad_in", PF87_LIMIT, False, f"{COOLPROP_K}; {PF87}", reason)]})
        print(f"V059 Pedersen {key}: {len(pts)} points")
    # D146 C12a: HMH75 Table 3 (p. 415), saturated liquid methane: T K, density mol/L, conductivity mW/(m K).
    t3 = [(95, 27.789, 215), (100, 27.367, 206), (105, 26.934, 197), (110, 26.491, 189), (115, 26.035, 181),
          (120, 25.566, 173), (125, 25.081, 165), (130, 24.578, 158), (135, 24.055, 150), (140, 23.508, 143),
          (145, 22.932, 136), (150, 22.322, 129), (155, 21.672, 122), (160, 20.971, 115), (165, 20.206, 108),
          (170, 19.356, 101), (175, 18.386, 94), (180, 17.226, 88), (185, 15.690, 84), (190, 12.485, 89)]
    hmh = "Hanley, McCarty and Haynes (1975) Table 3 (p. 415)"
    unc = "the stated uncertainty of Hanley, McCarty and Haynes (1975) p. 415"
    write("V059-pedersen-methane-reference.json", {
        "id": "V059", "part": "methane reference, Pedersen CS",
        "title": "The methane conductivity reference of the Pedersen model against Hanley, McCarty and Haynes 1975 "
                 "Table 3 (saturated liquid, 95 to 190 K) at the table's densities",
        "milestone": 5, "target": "transport.conductivity_methane_reference",
        "input": {"tCriticalFrom": 165.0, "points": [[float(t), r, float(l)] for t, r, l in t3]},
        "checks": [
            acc("max_abs_pct", 5.0, True, hmh,
                f"D146 C12a: {unc}, 5 %; blocking from 95 to 160 K (rule fixed before results)"),
            acc("max_abs_pct_near_critical", 20.0, False, hmh,
                f"D146 C12a, C11: {unc} in the critical region, 20 %; report-only from 165 to 190 K: the table "
                "includes the critical enhancement, which is not built"),
            ident("n", 14, hmh, "a count"),
        ]})


def v061_pedersen():
    names = ["Methane", "Ethane", "Propane", "N-butane", "Nitrogen", "Carbon dioxide", "N-hexane"]
    rng = random.Random(1462)
    comps = []
    for _ in range(20):
        z = [rng.random() for _ in names]
        s = sum(z)
        comps.append([v / s for v in z])
    states = [[250.0, 1.0e5], [300.0, 5.0e6], [350.0, 20.0e6], [400.0, 10.0e6], [300.0, 50.0e6]]
    src = "THERMO-DESIGN 12A.4 consistency tests; VALIDATION V061; D146 C12d"
    write("V061-conductivity-pedersen-identities.json", {
        "id": "V061", "part": "thermal conductivity, Pedersen CS",
        "title": "Pedersen corresponding-states thermal conductivity: pure limit, order invariance, the methane "
                 "reference, positivity on 20 random compositions of seven compounds",
        "milestone": 5, "target": "transport.conductivity_cs_identities",
        "input": {"compounds": names, "compositions": comps, "states": states},
        "checks": [
            {"path": "pure_limit", "expected": 0.0, "tol": {"abs": 1e-9}, "tier": "identity", "blocking": True,
             "source": src, "tolReason": "V061: pure-component limit 1e-9 relative"},
            {"path": "order", "expected": 0.0, "tol": {"abs": 1e-12}, "tier": "identity", "blocking": True,
             "source": src, "tolReason": "V061: component-order invariance 1e-12"},
            {"path": "methane_reference", "expected": 0.0, "tol": {"abs": 1e-12}, "tier": "identity",
             "blocking": True, "source": src,
             "tolReason": "D146 C12d: a component with the reference's own Tc, Pc and M gives the methane reference "
                          "to 1e-12"},
            ident("not_positive_finite", 0, src, "every value positive and finite"),
        ]})
    jump_src = "D146 step 2: V061 reports the conductivity jump between Chung vapour and Pedersen liquid"
    for part, names, x, states in [
        ("methane", ["Methane"], [1.0], [[t, p] for t in (185.0, 190.0, 195.0, 200.0) for p in (4.0e6, 4.6e6, 5.5e6)]),
        ("propane", ["Propane"], [1.0], [[t, p] for t in (360.0, 370.0, 380.0) for p in (3.8e6, 4.3e6, 5.0e6)]),
        ("methane-propane", ["Methane", "Propane"], [0.6, 0.4],
         [[t, p] for t in (300.0, 320.0, 340.0) for p in (8.0e6, 9.5e6, 11.0e6)]),
    ]:
        write(f"V061-conductivity-jump-{part}.json", {
            "id": "V061", "part": f"conductivity vapour / liquid jump, {part}",
            "title": f"Chung (vapour default) against Pedersen CS (liquid default) conductivity at the same state near "
                     f"the critical point of {part}: the jump at a label change, report-only",
            "milestone": 5, "target": "transport.conductivity_jump",
            "input": {"compounds": names, "x": x, "states": states},
            "checks": [
                acc("jump_mean_abs", 10.0, False, jump_src, "report-only: no tolerance is ruled; 10 % shown for scale"),
                acc("jump_max_abs", 10.0, False, jump_src, "report-only: no tolerance is ruled; 10 % shown for scale"),
                ident("n", len(states), jump_src, "a count"),
            ]})
    print("V061 Pedersen conductivity: identities and jumps")


# V053 (D146): IAPWS 2011 water conductivity against the verification tables of Huber et al. (2012) (the published paper
# of the formulation, the owner's copy supplied 2026-12-07). Each value as printed: (mantissa, exponent); blocking at
# half a unit of its last printed digit (as V052, V054).
H12 = "Huber, Perkins, Friend, Sengers, Assael, Metaxa, Miyagawa, Hellmann and Vogel (2012)"


def v053():
    def chk(path, mant, exp, src):
        dec = len(mant.split(".")[1]) if "." in mant else 0
        val = float(mant) * 10.0 ** exp
        tol = 0.5 * 10.0 ** (exp - dec)
        return {"path": path, "expected": float(repr(val)) if exp == 0 else float("%.12g" % val), "tol": {"abs": tol},
                "tier": "exact", "blocking": True, "source": src,
                "tolReason": "half a unit of the last printed digit (D146, as V052)"}
    checks = []
    t7 = "%s Table 7 (p. 13): Eq. (2), lambda2 = 0" % H12
    for i, (m, e) in enumerate([("18.4341883", 0), ("607.712868", 0), ("799.038144", 0), ("79.1034659", 0)]):
        checks.append(chk(f"background[{i}].lambda", m, e, t7))
    t8 = "%s Table 8 (p. 13): lambda0 at 647.35 K and lambda1 (lambda2 needs IAPWS-95, not in this engine)" % H12
    l1 = ["1.0068497", "2.1445173", "3.4840736", "4.2233708", "4.9681951", "5.6961250", "6.3973429", "11.5870532"]
    for i, m in enumerate(l1):
        if m == "4.9681951":
            # D146 W1 (a): Table 8 prints 4.9681951 at 322 kg/m3; Table 14 prints the same quantity as 0.496819532 x 10,
            # and the engine gives 4.968195324: Table 8's 7th decimal is a misprint. Checked against Table 14's digit.
            c = chk(f"background[{4 + i}].lambda1", "4.96819532", 0,
                    "%s Table 14 (p. 20); Table 8 (p. 13) prints 4.9681951, a misprint (D146 W1); the paper also cites "
                    "Eq. (6) for lambda1 on p. 13, a misprint for Eq. (5)" % H12)
            checks.append(c)
        else:
            checks.append(chk(f"background[{4 + i}].lambda1", m, 0, t8))
        checks.append(chk(f"background[{4 + i}].lambda0", "51.5764797", 0, t8))
    keys = ["lambda", "lambda0", "lambda1", "lambda2", "rho", "drho_dp", "drho_dp_tr", "xi", "cp", "cv", "z", "mu"]
    # Tables 12 (Region 1) and 13 (Region 2), p. 19-20: (p MPa, T K) and the 12 printed rows as (mantissa, exponent).
    t12 = [
        ((20.0, 620.0), [("0.481485195", 3), ("0.484911627", 2), ("0.966869008", 1), ("0.126391714", 2),
                         ("0.613227777", 3), ("0.520937820", 1), ("0.935037951", 0), ("0.377694973", 0),
                         ("0.763433705", 1), ("0.303793441", 1), ("0.166942638", 0), ("0.709051068", 2)]),
        ((50.0, 620.0), [("0.545038940", 3), ("0.484911627", 2), ("0.111212177", 2), ("0.575816285", 1),
                         ("0.699226043", 3), ("0.184869007", 1), ("0.639306277", 0), ("0.189692422", 0),
                         ("0.532047725", 1), ("0.291692653", 1), ("0.113592223", 0), ("0.841527945", 2)]),
        ((0.3, 650.0), [("0.522311024", 2), ("0.518787461", 2), ("0.100678943", 1), ("0.129246457", -3),
                        ("0.100452141", 1), ("0.336351419", 1), ("0.223819386", 1), ("0.104305448", -2),
                        ("0.207010035", 1), ("0.159675313", 1), ("0.121437275", -2), ("0.234877453", 2)]),
        ((50.0, 800.0), [("0.177709914", 3), ("0.698329394", 2), ("0.244965343", 1), ("0.664341394", 1),
                         ("0.218030012", 3), ("0.661484493", 1), ("0.312182530", 1), ("0.193491903", 0),
                         ("0.590718707", 1), ("0.252343426", 1), ("0.137263826", 0), ("0.393727534", 2)]),
    ]
    for i, (_, rows) in enumerate(t12):
        src = "%s Table %d (p. %d): industrial form, Region %d" % ((H12,) + ((12, 19, 1) if i < 2 else (13, 20, 2)))
        for k, (m, e) in zip(keys, rows):
            checks.append(chk(f"if97[{i}].{k}", m, e, src))
        checks.append({"path": f"if97[{i}].checked_equal", "expected": 1.0, "tol": {"abs": 0.0}, "tier": "identity",
                       "blocking": True, "source": "D146", "tolReason": "the engine path gives the same value"})
    # Table 14 (Region 3, p. 20): fed the table's own rho, cp, cv, (d rho/d p)_T and mu (no Region 3 in the engine).
    t14 = [
        ((647.35, 222.0), {"cp": "101.054488", "cv": "4.37466458", "d": "177.778595", "mu": "31.2204749"},
         [("lambda", "0.366879411", 3), ("lambda0", "0.515764797", 2), ("lambda1", "0.348407362", 1),
          ("lambda2", "0.187183159", 3), ("drho_dp_tr", "0.311832789", 1), ("xi", "0.158223683", 1),
          ("z", "0.217577777", 0), ("mu_r12", "0.312204749", 2)]),
        ((647.35, 322.0), {"cp": "3120.90124", "cv": "4.52163449", "d": "6926.51138", "mu": "39.3455495"},
         [("lambda", "0.124182415", 4), ("lambda0", "0.515764797", 2), ("lambda1", "0.496819532", 1),
          ("lambda2", "0.985582122", 3), ("drho_dp_tr", "0.275192511", 1), ("xi", "0.124722016", 2),
          ("z", "0.322306729", -1), ("mu_r12", "0.393455495", 2)]),
    ]
    given = []
    src14 = "%s Table 14 (p. 20): industrial form, Region 3, fed the table's rho, cp, cv, (d rho/d p)_T, mu" % H12
    # D146 W2 (a): lambda and lambda2 of the Region 3 rows are checked at half a unit plus the input-rounding bound
    # B = sum_k |d lambda / d x_k| h_k over the printed inputs x = (cp, cv, (d rho/d p)_T, mu), h_k half a unit of each
    # input's last printed digit (rho and T are the table's exact independent variables, h = 0); the partials by one-sided
    # differences of step h_k in the engine. B, mW/(m K): 1.328e-6 at 222 kg/m3, 3.161e-6 at 322 kg/m3 (the same for
    # lambda2). Regions 1 and 2 stay at half a unit.
    bounds = [1.328e-6, 3.161e-6]
    for i, ((t, rho), g, rows) in enumerate(t14):
        given.append([t, rho, float(g["cp"]), float(g["cv"]), float(g["d"]), float(g["mu"])])
        for k, m, e in rows:
            c = chk(f"given[{i}].{k}", m, e, src14)
            if k in ("lambda", "lambda2"):
                c["tol"]["abs"] = c["tol"]["abs"] + bounds[i]
                c["tolReason"] = ("half a unit of the last printed digit plus the first-order input-rounding bound "
                                  f"B = {bounds[i]} mW/(m K) of the printed Region 3 inputs (D146 W2)")
            checks.append(c)
    background = [[298.15, 0.0], [298.15, 998.0], [298.15, 1200.0], [873.15, 0.0]] + \
        [[647.35, r] for r in (1.0, 122.0, 222.0, 272.0, 322.0, 372.0, 422.0, 750.0)]
    write("V053-iapws-2011-water-conductivity.json", {
        "id": "V053",
        "title": "IAPWS 2011 water thermal conductivity (Huber et al. 2012), industrial form with IF97, against the "
                 "paper's verification Tables 7, 8, 12, 13 and 14",
        "milestone": 5, "target": "transport.water_conductivity",
        "input": {"background": background, "if97": [list(pt) for pt, _ in t12], "given": given},
        "checks": checks})
    print(f"V053: {len(checks)} checks")


# V059 mixtures (D146, report-only). Rules for the critical enhancement written here before any result:
# - Roder and Friend (1985) Table II (p. 612): dilute-gas conductivities extrapolated to zero density from each
#   isotherm (the measured points themselves are in NBSIR 85-3024, not in the paper). At zero density the paper's
#   enhancement (Eq. 4, Fig. 3: remainders that vanish toward zero density) does not enter; no point is set aside.
# - Christensen and Fredenslund (1979) via PCS24 Table 10.17 (p. 302): gas at 2.6 to 18 bar and 228 to 267 K, far from
#   the mixture's critical density; no point is set aside. Possibly in-sample for Pedersen CS (the Pedersen group's own
#   data, before PF87; D146).
RF85 = "Roder and Friend (1985) Int. J. Thermophys. 6, 607-617, Table II (p. 612)"
RF85_RULE = ("rule written before results (D146): zero-density extrapolations; the paper's critical enhancement does "
             "not enter at zero density, so no point is set aside")
CF79 = ("Christensen and Fredenslund (1979) J. Chem. Eng. Data 24, 281-283, as PCS24 Table 10.17 (p. 302); possibly "
        "in-sample for Pedersen CS")
CF79_RULE = ("rule written before results (D146): gas at 2.6 to 18 bar, far from the critical region; no point set "
             "aside")


def v059_mixtures():
    rf = {
        "70-30": ([0.68526, 0.31474], [(194.205, 0.01566), (203.697, 0.01676), (214.446, 0.01856), (223.108, 0.01873),
                                       (234.056, 0.02017), (242.269, 0.02186), (253.801, 0.02254), (274.560, 0.02558),
                                       (296.388, 0.02878), (324.238, 0.03247)]),
        "50-50": ([0.50217, 0.49783], [(231.565, 0.01805), (240.324, 0.01939), (250.199, 0.02002), (260.262, 0.02143),
                                       (265.141, 0.02211), (269.302, 0.02243), (290.455, 0.02517), (310.922, 0.02803),
                                       (330.306, 0.03091)]),
        "35-65": ([0.34528, 0.65472], [(227.701, 0.01607), (238.942, 0.01729), (251.417, 0.01855), (259.715, 0.01960),
                                       (269.358, 0.02080), (277.848, 0.02198), (283.225, 0.02247), (304.469, 0.02550),
                                       (324.791, 0.02823)]),
    }
    outs = ["chung.aad", "chung.bias", "pedersen.aad", "pedersen.bias"]
    for key, (x, pts) in rf.items():
        write(f"V059-mixture-roder-friend-{key}.json", {
            "id": "V059", "part": f"methane-ethane {key}, Roder and Friend 1985",
            "title": f"Chung and Pedersen CS against the zero-density conductivity of methane-ethane {key} (Roder and "
                     f"Friend 1985 Table II), {len(pts)} isotherms, report-only",
            "milestone": 5, "target": "transport.conductivity_mixture",
            "input": {"compounds": ["Methane", "Ethane"], "x": x, "points": [[t, 0.0, l, 1.0] for t, l in pts]},
            "checks": [acc(o, 5.0, False, RF85, f"report-only (D146); 5 % shown for scale; {RF85_RULE}") for o in outs]})
    cf = [(267.12, 17.91, 24.45), (246.77, 11.12, 21.77), (266.93, 12.14, 23.39), (228.32, 2.64, 19.14),
          (246.75, 2.86, 20.65), (253.94, 2.95, 21.68)]
    write("V059-mixture-christensen-fredenslund-co2-methane.json", {
        "id": "V059", "part": "CO2-methane, Christensen and Fredenslund 1979",
        "title": "Chung and Pedersen CS against measured conductivity of 49.39 % CO2 + 50.61 % methane gas (PCS24 "
                 "Table 10.17), 6 points, report-only",
        "milestone": 5, "target": "transport.conductivity_mixture",
        "input": {"compounds": ["Carbon dioxide", "Methane"], "x": [0.4939, 0.5061],
                  "points": [[t, p * 1e5, l * 1e-3, 1.0] for t, p, l in cf]},
        "checks": [acc(o, 5.0, False, CF79, f"report-only (D146); 5 % shown for scale; {CF79_RULE}") for o in outs]})
    print("V059 mixtures: Roder-Friend Table II and Christensen-Fredenslund")


def main():
    os.makedirs(OUT, exist_ok=True)
    v055()
    v056()
    v056_papers()
    v061()
    v059()
    v061_conductivity()
    v059_pedersen()
    v061_pedersen()
    v053()
    v059_mixtures()


if __name__ == "__main__":
    main()
