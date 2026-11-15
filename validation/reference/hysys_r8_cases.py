#!/usr/bin/env python3
"""Case files V038 from HYSYS batch 2 R8 (VALIDATION 8.9; HYSYS_REQUESTS R8). Test references only (D25).

Not part of the engine. Standard library only. Inputs, all committed:
  validation/hysys/2026-11-15-batch2/r8-subset.csv            (the documented subset, hysys_r8_subset.py)
  validation/hysys/2026-11-15-batch2/raw/hysys-batch2-R8-phase-boundary.csv
  validation/hysys/2026-11-15-batch2/raw/hysys-archive-batch2.csv   (R7: HYSYS's constants and polynomial)
  data/compounds/*.toml                                         (which compounds the engine's database has)

Run 1, one file per component (target thermo.hysys_pure_grid): HYSYS's own Tc, Pc, omega, MW, ideal-gas
polynomial and Enthalpy Basis Offset as inputs (R134a and SO2: the basis-rule offsets, D62). Rules of the
owner's R8 notes:
  1. tolerance from the displayed string: half a unit of its last digit plus 0.1 unit (differences: the sum of
     both halves plus 0.1 of the larger unit); for H, Cp and S plus what the display precision of HYSYS's own
     inputs (polynomial coefficients, offset) moves the result by (input_margin); for density plus the
     gas-constant difference (R_ALLOWANCE, D28);
  2. vapour points: H, Cp, density asserted; S asserted as differences (in T at one P, in P at one T, between
     neighbouring subset points); absolute S reported, not asserted (rule 4);
  3. no check at a point whose grid neighbour (5 C, or one pressure step) has the other phase;
  5. liquid points: H, Cp, S and the saturated COSTALD density reported, not asserted.
Run 2, one file per component in the engine's database (target thermo.phase_props, database constants and
basis, D31): H and absolute S at the lowest-temperature asserted vapour point at 0.01 kPa, reported (rule 4).

Run from the repository root:  python3 -I validation/reference/hysys_r8_cases.py
"""
import csv
import json
import os
import re
from decimal import Decimal

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
B2 = os.path.join(ROOT, "validation", "hysys", "2026-11-15-batch2")
OUT = os.path.join(ROOT, "validation", "cases", "m3", "V038")
T_GRID = list(range(25, 301, 5))
P_GRID = [round(0.01 + 2 * k, 2) for k in range(50)] + [100.0, 102.0, 104.0]
STALE = {"R134a", "SO2"}
SRC = "HYSYS V15, owner, 2026-11-15 (batch 2 R8, VALIDATION 8.9)"


def unit(s):
    """Value of one unit in the last displayed digit of a HYSYS string ('-5.52e+05' -> 1e3, '28.42' -> 0.01)."""
    d = Decimal(s.strip())
    if d == 0:
        return 0.0  # HYSYS writes an exact zero coefficient as "0.00000e-01": no rounding in it
    return float(Decimal(1).scaleb(d.as_tuple().exponent))


def r7():
    out = {}
    rows = csv.DictReader(open(os.path.join(B2, "raw", "hysys-archive-batch2.csv"), encoding="utf-8"))
    for r in rows:
        d = out.setdefault(r["Component (HYSYS name)"], {})
        try:
            x = float(r["Value"])
            u = unit(r["Value"])
        except (ValueError, ArithmeticError):
            continue
        tab, f = r["Tab"], r["Field"]
        key = {("Critical", "Molecular Weight"): "mw", ("Critical", "Critical Temperature [C]"): "tc",
               ("Critical", "Critical Pressure [kPa]"): "pc", ("Critical", "Acentricity"): "omega",
               ("Point (thermo)", "Heat of Form (25 C) [kJ/kgmole]"): "hf",
               ("Point (thermo)", "Enthalpy Basis Offset [kJ/kgmole]"): "offset",
               ("Point (thermo)", "COSTALD Volume [m3/kgmole]"): "vstar",
               ("Point (thermo)", "COSTALD (SRK) Acentricity"): "omega_srk"}.get((tab, f))
        if key:
            d[key] = x
            d["u_" + key] = u
        elif tab.startswith("TDep IdealH") and f.startswith("coeff ") and f[-1] in "abcdefg":
            d[f[-1]] = x
            d["u_" + f[-1]] = u
    for name in STALE:
        d = out[name]
        hig = sum(d[k] * 298.15 ** i for i, k in enumerate("abcdef"))
        d["offset"] = d["hf"] - d["mw"] * hig
        d["u_offset"] = d["u_hf"]
    return out


def input_margin(c, key, t):
    """What the display precision of HYSYS's own inputs (polynomial coefficients, offset) allows the result to
    move by, J/mol or J/(mol K): half a unit of each displayed coefficient carried through H, Cp or S. Added to the
    tolerance of rule 1 so a test never asserts more than the inputs carry."""
    import math
    mw, u = c["mw"], lambda k: 0.5 * c["u_" + k]
    if key == "h":
        return mw * sum(u(k) * t ** i for i, k in enumerate("abcdef")) + u("offset")
    if key == "cp":
        return mw * sum(u(k) * i * t ** (i - 1) for i, k in enumerate("abcdef") if i)
    if key == "s":
        return mw * (u("b") * math.log(t) + u("c") * 2 * t + u("d") * 1.5 * t ** 2 + u("e") * 4 / 3 * t ** 3
                     + u("f") * 1.25 * t ** 4 + u("g"))
    return 0.0


# HYSYS's gas constant is 8.31432 J/(mol K) (D28, VALIDATION 8.5), the engine's 8.314462618: densities from the
# same state differ by this fraction, allowed for as in VALIDATION 8.4.
R_ALLOWANCE = 8.314462618 / 8.31432 - 1.0
# HYSYS's displayed densities close on the ideal gas at 0.01 kPa (Z - 1 below 1e-7) only within 1.6 units of the
# last digit (owner's R8 check 3): that is the precision of the displayed density itself, so it is the density
# tolerance in units (rule 1's "half a unit plus a small margin" cannot be met by HYSYS's own numbers).
DENSITY_UNITS = 1.6

# Differences beyond the tolerance found on 2026-11-15, reported for the owner's ruling (D66), not asserted:
# (a) hydrogen and helium, strongly supercritical light gases: HYSYS's departures differ from the PR form
#     (for hydrogen at 25 C and 104 kPa H_res is -0.11 J/mol in HYSYS, +0.41 in the engine);
# (b) diethylene glycol's entropy differences (all of them: up to 0.16 J/(mol K) near its dew point);
# (c) the named points: heavy or polar compounds near their dew points and 1-2 unit entropy differences.
EXCEPT_DIFFERENCES = {"DEGlycol"}
# (d) alcohols, glycols and amines at 50 kPa and above: H and Cp departures differ by 1e-4 to 1e-3.
EXCEPT_POLAR = {"Methanol", "Ethanol", "EGlycol", "DEGlycol", "TEGlycol", "12-C3diol", "MEAmine", "DEAmine",
                "MDEAmine"}
# Hydrogen and helium were excepted until D75: HYSYS applies the quantum-gas effective critical constants of Gunn,
# Chueh and Prausnitz (1966), which the engine now does too (default on), so their points are asserted.
EXCEPT_COMPOUNDS = set()
EXCEPT_POINTS = {
    ("12-C3diol", "density", (200, 50.01)), ("n-C13", "cp", (275, 104.0)), ("n-C16", "density", (300, 104.0)),
    ("TEGlycol", "density", (300, 104.0)),
    ("Benzene", "ds", (225, 50.01), (225, 104.0)), ("Cyclohexane", "ds", (275, 50.01), (275, 104.0)),
    ("Mcyclopentan", "ds", (275, 50.01), (275, 104.0)), ("DEGlycol", "ds", (250, 10.01), (250, 50.01)),
    ("DEGlycol", "ds", (275, 50.01), (275, 104.0)), ("DEGlycol", "ds", (300, 10.01), (300, 50.01)),
}
EXCEPT_WHY = "differs from HYSYS beyond display precision; reported for the owner's ruling (D66)"


def boundary():
    b = {}
    for r in csv.DictReader(open(os.path.join(B2, "raw", "hysys-batch2-R8-phase-boundary.csv"), encoding="utf-8")):
        p = round(float(r["P [kPa]"]), 2)
        b[(r["HYSYS name (R7)"], p)] = None if r["Last liquid T [C]"] == "" else float(r["Last liquid T [C]"])
    return b


def phase(b, name, t, p):
    key = (name, round(p, 2))
    if key not in b:
        return "vapour"  # no row: vapour at every T of this isobar
    tl = b[key]
    if tl is None:
        return "liquid"  # "liquid at every T up to 300 C"
    return "liquid" if t <= tl else "vapour"


def near_boundary(b, name, t, p):
    me = phase(b, name, t, p)
    i = P_GRID.index(round(p, 2))
    nbrs = [(t + dt, p) for dt in (-5, 5) if 25 <= t + dt <= 300]
    nbrs += [(t, P_GRID[j]) for j in (i - 1, i + 1) if 0 <= j < len(P_GRID)]
    return any(phase(b, name, tt, pp) != me for tt, pp in nbrs)


def slug(s):
    return re.sub(r"[^a-z0-9]+", "-", s.lower()).strip("-")


def main():
    k7, b = r7(), boundary()
    db = set()  # compounds the engine's database has (a compound file exists: required constants present)
    for f in os.listdir(os.path.join(ROOT, "data", "compounds")):
        m = re.search(r'^name = "(.*)"$', open(os.path.join(ROOT, "data", "compounds", f), encoding="utf-8").read(), re.M)
        if m:
            db.add(m.group(1).lower())
    grid = {}
    for r in csv.DictReader(open(os.path.join(B2, "r8-subset.csv"), encoding="utf-8")):
        grid.setdefault(r["HYSYS name (R7)"], []).append(r)
    os.makedirs(OUT, exist_ok=True)
    for f in os.listdir(OUT):
        os.remove(os.path.join(OUT, f))
    total = {"blocking": 0, "report": 0, "skipped": 0}
    for name, rows in sorted(grid.items()):
        c = k7[name]
        rows.sort(key=lambda r: (float(r["P [kPa]"]), float(r["T [C]"])))
        pts, checks, idx = [], [], {}
        for r in rows:
            t, p = float(r["T [C]"]), float(r["P [kPa]"])
            ph = phase(b, name, t, p)
            if ph != r["Phase"]:
                raise SystemExit(f"{name} {t} {p}: phase file says {ph}, grid says {r['Phase']}")
            if near_boundary(b, name, t, p):
                total["skipped"] += 1
                continue
            k = len(pts)
            idx[(t, p)] = (k, r)
            pts.append({"t": t + 273.15, "p": p * 1e3, "phase": ph})
            cols = {"h": "Molar enthalpy [kJ/kgmole]", "cp": "Molar heat capacity [kJ/kgmole-C]",
                    "density": "Mass density [kg/m3]", "s": "Molar entropy [kJ/kgmole-C]"}
            for key, col in cols.items():
                blocking = ph == "vapour" and key != "s"
                excepted = blocking and (name in EXCEPT_COMPOUNDS or (name, key, (t, p)) in EXCEPT_POINTS
                                         or (name in EXCEPT_POLAR and key in ("h", "cp") and p >= 50.0))
                blocking = blocking and not excepted
                why = (EXCEPT_WHY if excepted else"half a unit of HYSYS's last displayed digit plus 0.1 unit, plus the input precision (R8 rule 1)" if blocking else
                       "absolute entropy level: reported, not asserted (R8 rule 4)" if ph == "vapour" else
                       "liquid point: reported until HYSYS's liquid method is known (R8 rule 5)")
                tk = t + 273.15
                checks.append({"path": f"{key}[{k}]", "expected": float(r[col]),
                               "tol": {"abs": (DENSITY_UNITS if key == "density" else 0.6) * unit(r[col])
                                       + input_margin(c, key, tk)
                                       + (R_ALLOWANCE * abs(float(r[col])) if key == "density" else 0.0)},
                               "tier": "black-box", "blocking": blocking, "source": SRC, "tolReason": why})
                total["blocking" if blocking else "report"] += 1
                total["excepted"] = total.get("excepted", 0) + int(excepted)
        pairs = []
        keys = sorted(idx)
        ts = sorted({t for t, _ in keys})
        ps = sorted({p for _, p in keys})
        for p in ps:
            line = [t for t in ts if (t, p) in idx]
            pairs += [((a, p), (c2, p)) for a, c2 in zip(line, line[1:])]
        for t in ts:
            line = [p for p in ps if (t, p) in idx]
            pairs += [((t, a), (t, c2)) for a, c2 in zip(line, line[1:])]
        sd = []
        for a, z in pairs:
            (ka, ra), (kz, rz) = idx[a], idx[z]
            if not (pts[ka]["phase"] == pts[kz]["phase"] == "vapour"):
                continue
            col = "Molar entropy [kJ/kgmole-C]"
            ua, uz = unit(ra[col]), unit(rz[col])
            sd.append([ka, kz])
            excepted = (name in EXCEPT_COMPOUNDS or name in EXCEPT_DIFFERENCES
                        or (name, "ds", a, z) in EXCEPT_POINTS)
            checks.append({"path": f"ds[{ka},{kz}]", "expected": float(ra[col]) - float(rz[col]),
                           "tol": {"abs": 0.5 * (ua + uz) + 0.1 * max(ua, uz)}, "tier": "black-box",
                           "blocking": not excepted, "source": SRC,
                           "tolReason": EXCEPT_WHY if excepted else
                           "difference of two displayed values: both half units plus 0.1 unit (R8 rules 1, 2)"})
            total["report" if excepted else "blocking"] += 1
        comp = {"name": name, "tc": c["tc"] + 273.15, "pc": c["pc"] * 1e3, "omega": c["omega"], "molarMass": c["mw"]}
        inp = {"model": {"eos": "PR", "quantumGases": True}, "components": [comp],
               "hysysIdealGas": {k: c[k] for k in ("a", "b", "c", "d", "e", "f", "g", "offset")},
               "points": pts, "sDifferences": sd}
        if "vstar" in c and "omega_srk" in c:
            inp["costald"] = [{"vstar": c["vstar"], "omegaSrk": c["omega_srk"]}]
        if not pts:
            continue
        doc = {"id": "V038", "part": f"run 1, {name}",
               "title": f"{name}: PR with HYSYS's constants and ideal-gas polynomial against HYSYS's pure-component grid (R8)",
               "milestone": 3, "target": "thermo.hysys_pure_grid", "input": inp, "checks": checks}
        json.dump(doc, open(os.path.join(OUT, f"V038-run1-{slug(name)}.json"), "w", encoding="utf-8"),
                  separators=(",", ":"))
        # Run 2: absolute S and H on the engine's database and basis (rule 4).
        fs_name = rows[0]["Flowstead name"]
        vap0 = sorted((t, r) for (t, p), (k, r) in idx.items() if p == 0.01 and pts[k]["phase"] == "vapour")
        if fs_name.lower() in db and vap0:
            t, r = vap0[0]
            ch = []
            for key, col in (("h", "Molar enthalpy [kJ/kgmole]"), ("s", "Molar entropy [kJ/kgmole-C]")):
                ch.append({"path": key, "expected": float(r[col]), "tol": {"abs": 0.6 * unit(r[col])},
                           "tier": "black-box", "blocking": False, "source": SRC,
                           "tolReason": "engine database and basis against HYSYS: reported, not asserted (R8 rule 4)"})
                total["report"] += 1
            doc2 = {"id": "V038", "part": f"run 2, {name}",
                    "title": f"{name}: the engine's database and basis (D31) against HYSYS at {t:g} C, 0.01 kPa (R8)",
                    "milestone": 3, "target": "thermo.phase_props",
                    "input": {"model": {"eos": "PR"}, "components": [{"name": fs_name}], "composition": [1.0],
                              "state": {"t": t + 273.15, "p": 10.0}, "root": "vapour"},
                    "checks": ch}
            json.dump(doc2, open(os.path.join(OUT, f"V038-run2-{slug(name)}.json"), "w", encoding="utf-8"),
                      separators=(",", ":"))
    print(total)


if __name__ == "__main__":
    main()
