#!/usr/bin/env python3
"""Turn an owner HYSYS batch (raw files exactly as received) into one long table of test reference values,
and run consistency checks on the data itself. No thermodynamics here: values are only reshaped and compared
with each other. Standard library only.

Usage:  python3 -I hysys_normalise.py <batch dir>      (writes <batch dir>/points.csv, prints the checks)

Rules (docs/DECISIONS.md D25):
- HYSYS "Maximum" and "Minimum" summary rows of a case-study export are column-wise extremes, not states: skipped.
- Every value keeps its source file and row, so each test reference can be traced to what the owner sent.
- Values are kept as the text HYSYS displayed (8 significant figures); nothing is rounded or converted.
"""
import csv
import math
import os
import sys

R = 8.314462618

def sweeps(raw):
    out = []
    for name in sorted(os.listdir(raw)):
        if not (name.startswith("R3-") or name.startswith("R5-")) or not name.endswith(".csv"):
            continue
        req = name[:2]
        comp = name.split("-")[1]
        state = {"R3": "pure, vapour, 1.000 kPa", }.get(req)
        if req == "R5":
            state = "pure, vapour fraction = 0" if "VF0" in name else "pure, vapour fraction = 1"
        with open(os.path.join(raw, name), newline="", encoding="utf-8") as f:
            rows = list(csv.reader(f))
        head, units = rows[0], rows[2]
        props = [h.split(" - ", 1)[1] for h in head[1:]]
        for k, row in enumerate(rows[3:], start=4):
            if not row or not row[0].startswith("Case"):
                continue                      # Maximum / Minimum summary rows are not states
            vals = dict(zip(props, row[1:]))
            t = vals.pop("Temperature")
            p = vals.pop("Pressure", None)
            pk = "1.000" if req == "R3" else ""
            if p is not None:
                out.append([req, comp, t, "", state, "Pressure", units[props.index("Pressure") + 1], p, name, k])
            for prop, v in vals.items():
                out.append([req, comp, t, pk, state, prop, units[props.index(prop) + 1], v, name, k])
    return out

def filled(raw):
    out = []
    with open(os.path.join(raw, "batch1-filled.csv"), newline="", encoding="utf-8") as f:
        rows = list(csv.reader(f))
    for k, r in enumerate(rows[1:], start=2):
        if len(r) < 8:
            continue
        out.append(r[:8] + ["batch1-filled.csv", k])
    return out

def num(s):
    try:
        return float(s)
    except ValueError:
        return None

def main():
    d = sys.argv[1]
    raw = os.path.join(d, "raw")
    F, S = filled(raw), sweeps(raw)
    with open(os.path.join(d, "points.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["Request", "Component", "T [C]", "P [kPa]", "Stream / where", "Property", "Unit", "HYSYS value",
                    "File", "Row"])
        w.writerows(F + S)
    print(f"points.csv: {len(F)} rows from batch1-filled.csv, {len(S)} rows from the sweeps")

    # Check 1: every R3 / R5 point of batch1-filled.csv appears identically in the sweep.
    names = {"Molar enthalpy": "Molar Enthalpy", "Molar entropy": "Molar Entropy",
             "Molar heat capacity (Cp)": "Molar Heat Capacity", "Mass density": "Mass Density", "Pressure": "Pressure"}
    idx = {(r[0], r[1].lower(), float(r[2]), r[4].split(",")[1].strip() if r[0] == "R5" else "", r[5]): r[7] for r in S}
    bad = n = 0
    for r in F:
        if r[0] not in ("R3", "R5"):
            continue
        key = (r[0], r[1].lower(), float(r[2]), r[4].split(",")[1].strip() if r[0] == "R5" else "", names[r[5]])
        n += 1
        if key not in idx or num(idx[key]) != num(r[7]):
            bad += 1
            print("  MISMATCH", r[:8], "sweep:", idx.get(key))
    print(f"check 1, filled sheet against sweeps: {n} values compared, {bad} mismatches")

    # Check 2: sweep temperatures on a 5 C grid, no gaps; H, S increasing with T along each sweep.
    by = {}
    for r in S:
        by.setdefault((r[8], r[5]), []).append((float(r[2]), num(r[7])))
    for (f_, prop), pts in sorted(by.items()):
        ts = [t for t, _ in pts]
        grid = all(abs((b - a) - 5) < 1e-9 for a, b in zip(ts, ts[1:]))
        mono = all(b > a for (_, a), (_, b) in zip(pts, pts[1:])) if prop in ("Molar Enthalpy", "Molar Entropy") else None
        if not grid or mono is False:
            print(f"  {f_} {prop}: grid={grid} increasing={mono}")
    print("check 2, 5 C grid and H, S increasing in T: see lines above (none printed = all pass)")

    # Check 3: ideal-gas pressure term from R4 and R3 (methane, 25 C): S(P1) - S(P2) against R ln(P2/P1).
    s = {float(r[3]): num(r[7]) for r in F if r[0] in ("R3", "R4") and r[1] == "Methane" and r[2] == "25"
         and r[5] == "Molar entropy"}
    for p1, p2 in ((1.0, 6.895), (6.895, 100.0), (100.0, 1000.0)):
        print(f"check 3, methane 25 C: S({p1}) - S({p2}) = {s[p1] - s[p2]:.5f}; R ln({p2}/{p1}) = "
              f"{R * math.log(p2 / p1):.5f}  (difference at higher pressure is the EOS departure)")

    # Check 4: R5 both sweeps give the same saturation pressure at every T.
    pv = {}
    for r in S:
        if r[0] == "R5" and r[5] == "Pressure":
            pv.setdefault(float(r[2]), []).append(num(r[7]))
    worst = max(abs(a / b - 1) for a, b in pv.values())
    print(f"check 4, water saturation pressure from VF=0 and VF=1 sweeps: largest relative difference {worst:.2e}")

    # Check 5: enthalpy closure noted by the owner: polynomial x MW + offset = heat of formation at 298.15 K.
    con = {}
    for r in F:
        if r[0] == "R1":
            con.setdefault(r[1], {})[r[5]] = r[7]
    for c, v in con.items():
        try:
            a = [num(v["Ideal gas enthalpy coefficient " + x]) for x in "abcdef"]
            mw, off, hf = num(v["Molecular weight"]), num(v["Enthalpy Basis Offset"]), num(v["Heat of formation (25 C)"])
        except KeyError:
            continue
        T = 298.15
        h = sum(ai * T ** i for i, ai in enumerate(a)) * mw + off
        print(f"check 5, {c}: polynomial x MW + offset at 298.15 K = {h:.3f}; displayed heat of formation {hf:.3f}; "
              f"difference {h - hf:+.3f} kJ/kgmole")

if __name__ == "__main__":
    main()
