"""Write the M5-4 validation cases (D145): V052 (IAPWS R12-08 Table 4), V054 (IAPWS R1-76(2014) Table 1), V060
(Weinaug-Katz 1943 methane-propane data, report-only; pure fluids against CoolProp 8.0.0, report-only).

Values of the releases and of the paper are transcribed from the page images (cited per check). Run from the
repository root:  python validation/reference/m5_4_cases.py   (needs CoolProp==8.0.0 for the pure-fluid part)
"""
import csv
import json
import os

OUT = "validation/cases/m5"

# IAPWS R12-08 Table 4 (p. 8), mu2 = 1: T K, density kg/m3, mu uPa s (6 decimals).
R12_T4 = [(298.15, 998, 889.735100), (298.15, 1200, 1437.649467), (373.15, 1000, 307.883622),
          (433.15, 1, 14.538324), (433.15, 1000, 217.685358), (873.15, 1, 32.619287), (873.15, 100, 35.802262),
          (873.15, 600, 77.430195), (1173.15, 1, 44.217245), (1173.15, 100, 47.640433), (1173.15, 400, 64.154608)]

# IAPWS R1-76(2014) Table 1 (pp. 4-5), column 4 (the equation's values): t C, sigma mN/m (2 decimals).
R1_T1 = [(0.01, 75.65), (5, 74.94), (10, 74.22), (15, 73.49), (20, 72.74), (25, 71.97), (30, 71.19), (35, 70.40),
         (40, 69.60), (45, 68.78), (50, 67.94), (55, 67.10), (60, 66.24), (65, 65.37), (70, 64.48), (75, 63.58),
         (80, 62.67), (85, 61.75), (90, 60.82), (95, 59.87), (100, 58.91), (105, 57.94), (110, 56.96), (115, 55.97),
         (120, 54.97), (125, 53.96), (130, 52.93), (135, 51.90), (140, 50.86), (145, 49.80), (150, 48.74),
         (155, 47.67), (160, 46.59), (165, 45.50), (170, 44.41), (175, 43.30), (180, 42.19), (185, 41.07),
         (190, 39.95), (195, 38.81), (200, 37.67), (205, 36.53), (210, 35.38), (215, 34.23), (220, 33.07),
         (225, 31.90), (230, 30.74), (235, 29.57), (240, 28.39), (245, 27.22), (250, 26.04), (255, 24.87),
         (260, 23.69), (265, 22.51), (270, 21.34), (275, 20.16), (280, 18.99), (285, 17.83), (290, 16.66),
         (295, 15.51), (300, 14.36), (305, 13.22), (310, 12.09), (315, 10.97), (320, 9.86), (325, 8.77),
         (330, 7.70), (335, 6.65), (340, 5.63), (345, 4.63), (350, 3.67), (355, 2.74), (360, 1.88), (365, 1.08),
         (370, 0.39)]

PURE = [("Methane", "Methane"), ("Ethane", "Ethane"), ("Propane", "Propane"), ("N-butane", "n-Butane"),
        ("N-pentane", "n-Pentane"), ("N-hexane", "n-Hexane"), ("N-heptane", "n-Heptane"), ("N-octane", "n-Octane"),
        ("N-nonane", "n-Nonane"), ("N-decane", "n-Decane"), ("Carbon dioxide", "CarbonDioxide")]


def write(name, case):
    with open(os.path.join(OUT, name), "w", newline="\n") as f:
        json.dump(case, f, indent=2)
        f.write("\n")


def v052():
    checks = [{"path": f"viscosity[{i}]", "expected": mu, "tol": {"abs": 5e-7}, "tier": "exact", "blocking": True,
               "source": "IAPWS R12-08, Table 4 (p. 8)", "tolReason": "6 printed decimals: half a unit of the last"}
              for i, (_, _, mu) in enumerate(R12_T4)]
    write("V052-iapws-r12-08-water-viscosity.json", {
        "id": "V052", "title": "IAPWS R12-08 water viscosity, Eq. (10) with mu2 = 1 (industrial use, section 3), "
        "against Table 4", "milestone": 5, "target": "transport.water",
        "input": {"viscosity": [[t, float(r)] for t, r, _ in R12_T4]}, "checks": checks})


def v054():
    # 0.01 C is the triple point, 273.16 K.
    ts = [273.16 if t == 0.01 else round(t + 273.15, 2) for t, _ in R1_T1]
    checks = [{"path": f"surface_tension[{i}]", "expected": s, "tol": {"abs": 0.005 + 1e-9}, "tier": "exact",
               "blocking": True, "source": "IAPWS R1-76(2014), Table 1 column 4 (pp. 4-5)",
               "tolReason": "2 printed decimals: half a unit of the last"} for i, (_, s) in enumerate(R1_T1)]
    write("V054-iapws-r1-76-water-surface-tension.json", {
        "id": "V054", "title": "IAPWS R1-76(2014) water surface tension against Table 1 (equation values)",
        "milestone": 5, "target": "transport.water", "input": {"surface_tension": ts}, "checks": checks})


def v060_binary():
    with open("validation/literature/weinaug-katz-1943/table1-table4.csv") as f:
        rows = list(csv.DictReader(f))
    pts = [{"x1": float(r["x_c1"]), "y1": float(r["y_c1"]), "d_l": float(r["d_l_g_cc"]), "d_v": float(r["d_v_g_cc"])}
           for r in rows]
    obs = [float(r["sigma_obs_dyn_cm"]) for r in rows]
    in_aad = [float(r["t_F"]) > 50.0 for r in rows]
    checks = []
    for i, (o, r) in enumerate(zip(obs, rows)):
        checks.append({
            "path": f"sigma[{i}]", "expected": o, "tol": {"abs": 0.1}, "tier": "accuracy", "blocking": False,
            "source": "Weinaug and Katz 1943, Table I (p. 241), %s F, %s psia" % (r["t_F"], r["p_psia"]),
            "tolReason": "report-only (D141 Q8): the paper's own data, the fit set of the mixing form; 0.1 dyn/cm "
            "is the paper's stated agreement (p. 239)"})
    checks.append({"path": "aad", "expected": 0.0, "tol": {"abs": 0.05}, "tier": "accuracy", "blocking": False,
                   "source": "Weinaug and Katz 1943, p. 244: arithmetic average deviation above 50 F, 0.05 dyn/cm",
                   "tolReason": "report-only: the paper's 0.05 is with its own parachors (CH4 77.0, C3H8 150.3) and "
                   "densities; the engine uses 72.6 and 150.8 (Quayle 1953), D145 Q2"})
    write("V060-surface-tension-weinaug-katz-methane-propane.json", {
        "id": "V060", "part": "a, Weinaug-Katz methane-propane", "title": "Weinaug-Katz Eq. 6 at the paper's own "
        "phase compositions and densities against its observed surface tensions (report-only)", "milestone": 5,
        "target": "transport.surface_tension_binary",
        "input": {"components": ["Methane", "Propane"], "points": pts, "observed": obs, "in_aad": in_aad},
        "checks": checks})


def v060_pure():
    import CoolProp
    from CoolProp.CoolProp import PropsSI
    assert CoolProp.__version__ == "8.0.0", CoolProp.__version__
    for name, cp in PURE:
        tc, tt = PropsSI("Tcrit", cp), PropsSI("Ttriple", cp)
        ts = [round(tr * tc, 2) for tr in (0.5, 0.6, 0.7, 0.8, 0.9, 0.95) if tr * tc > tt + 1.0]
        exp = [PropsSI("I", "T", t, "Q", 0, cp) * 1e3 for t in ts]
        checks = [{"path": f"sigma[{i}]", "expected": e, "tol": {"rel": 0.1}, "tier": "accuracy", "blocking": False,
                   "source": f"CoolProp 8.0.0 surface tension of {cp} at {t} K (its pure-fluid correlation)",
                   "tolReason": "report-only (D141 Q8): the reference's stated uncertainty is not read yet; 10 % is "
                   "the reporting band"} for i, (t, e) in enumerate(zip(ts, exp))]
        slug = name.lower().replace(" ", "-")
        write(f"V060-surface-tension-pure-{slug}.json", {
            "id": "V060", "part": f"b, {name}", "title": f"Macleod-Sugden on saturated {name} (Peng-Robinson "
            "pressure, COSTALD liquid and EOS vapour densities, database parachor) against CoolProp 8.0.0 "
            "(report-only)", "milestone": 5, "target": "transport.surface_tension_pure",
            "input": {"component": name, "t": ts}, "checks": checks})


# V060 (c), Stegemeier et al. 1962 (D145). Rules fixed before any engine result was seen: (1) the critical rows (0.0)
# and every point within 300 psia of the paper's critical pressure for its isotherm are excluded as near-critical;
# (2) points where the engine's PT flash gives one phase for every feed in FEEDS are excluded (listed in
# SINGLE_PHASE after the first run, by the engine's phase count only).
STEG_PC = {100: 5310, 130: 5260, 160: 5180, 190: 5072}
FEEDS = [0.5, 0.6, 0.7, 0.4, 0.8, 0.3, 0.9]
SINGLE_PHASE = []  # (t_F, p_psia)
PSI = 6894.757293168361


def v060_flash():
    with open("validation/literature/stegemeier-1962/table1.csv") as f:
        rows = [(int(r["t_F"]), int(r["p_psia"]), float(r["ift_dyn_cm"])) for r in csv.DictReader(f)]
    keep = [(t, p, v) for t, p, v in rows if v > 0.0 and p <= STEG_PC[t] - 300 and (t, p) not in SINGLE_PHASE]
    pts = [{"t": round((t - 32) / 1.8 + 273.15, 6), "p": p * PSI, "observed": v, "group": f"{t}F"}
           for t, p, v in keep]
    checks = [{"path": f"sigma[{i}]", "expected": v, "tol": {"rel": 0.2}, "tier": "accuracy", "blocking": False,
               "source": "Stegemeier et al. 1962, Table 1 (p. 258), smoothed, %d F, %d psia" % (t, p),
               "tolReason": "report-only (D145): the paper states no uncertainty; the engine's own flash gives the "
               "compositions and densities, so the comparison includes the EOS phase-split and density error"}
              for i, (t, p, v) in enumerate(keep)]
    for g in sorted({f"{t}F" for t, _, _ in keep}):
        for k in ("aad", "bias"):
            checks.append({"path": f"{k}[{g}]", "expected": 0.0, "tol": {"abs": 0.1}, "tier": "accuracy",
                           "blocking": False, "source": "Stegemeier et al. 1962, Table 1, isotherm " + g,
                           "tolReason": "report-only (D145): no stated uncertainty, so no blocking limit (D141 Q8)"})
    checks.append({"path": "api_points", "expected": float(len(keep)), "tol": {"abs": 0.0}, "tier": "identity",
                   "blocking": True, "source": "D145 ruling (b): the API gives surfaceTension on the denser of two "
                   "non-aqueous phases with no vapour", "tolReason": "every point has an API value"})
    checks.append({"path": "api_max_rel_diff", "expected": 0.0, "tol": {"abs": 1e-12}, "tier": "identity",
                   "blocking": True, "source": "D145 ruling (b): the API value equals Weinaug-Katz on the same phases",
                   "tolReason": "the same arithmetic; the molar mass passes through g/mol in the API"})
    write("V060-surface-tension-stegemeier-methane-n-decane.json", {
        "id": "V060", "part": "c, Stegemeier methane-n-decane", "title": "Surface tension of methane / n-decane "
        "through the engine (Peng-Robinson flash, reported densities, Weinaug-Katz) against Stegemeier et al. 1962 "
        "Table 1 (smoothed; report-only)", "milestone": 5, "target": "transport.surface_tension_flash",
        "input": {"package": "Peng-Robinson (PR)", "components": ["Methane", "N-decane"], "feeds": FEEDS,
                  "points": pts}, "checks": checks})


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    v052()
    v054()
    v060_binary()
    v060_pure()
    v060_flash()
