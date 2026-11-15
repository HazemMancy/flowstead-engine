#!/usr/bin/env python3
"""Case files V039 from HYSYS batch 3 R11, compressed-liquid density (VALIDATION 8.11; HYSYS_REQUESTS R11; D65 as
ruled). Test references only (D25).

Not part of the engine. Standard library only. Inputs, all committed:
  validation/hysys/2026-11-15-batch3/raw/R11-A.csv, R11-B.csv     (HYSYS mass density, 8 significant figures)
  validation/hysys/2026-11-15-batch2/raw/batch2-R7-components.csv  (HYSYS's Tc, Pc, omega, MW, Vc, V*, omega_SRK)
  validation/hysys/2026-11-15-batch2/raw/R9-kij-pairs.csv          (HYSYS's k_ij, equal to those shown in R11)

Owner's rulings (2026-11-15): drop the -32767 rows (9 per file) and the Maximum/Minimum summary rows, 491 points per
file; every point asserted to 0.05 kg/m3 with HYSYS's R7 constants as inputs and the engine's own bubble pressure as
Ps; the ratio rho(50 MPa) / rho(10 MPa) asserted to 5e-5. Report the residual; do not tune.

Run from the repository root:  python3 -I validation/reference/hysys_r11_cases.py
"""
import csv
import json
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
B2 = os.path.join(ROOT, "validation", "hysys", "2026-11-15-batch2", "raw")
B3 = os.path.join(ROOT, "validation", "hysys", "2026-11-15-batch3", "raw")
OUT = os.path.join(ROOT, "validation", "cases", "m3")
SRC = "HYSYS V15, owner, 2026-11-15 (batch 3 R11, VALIDATION 8.11)"
T = 298.15

CASES = [
    ("A", "n-heptane", ["n-Heptane"], [1.0], "R11-A.csv"),
    ("B", "n-butane-n-heptane-n-decane", ["n-Butane", "n-Heptane", "n-Decane"], [0.3, 0.4, 0.3], "R11-B.csv"),
]
DB_NAME = {"n-Butane": "N-butane", "n-Heptane": "N-heptane", "n-Decane": "N-decane"}


def load(name):
    """(P kPa, rho kg/m3) of the valid rows: 'Case' rows without HYSYS's failure marker -32767."""
    rows = list(csv.reader(open(os.path.join(B3, name), encoding="utf-8")))
    pts = [(float(r[1]), float(r[2])) for r in rows if r and r[0].startswith("Case") and r[2] != "-32767"]
    failed = [float(r[1]) for r in rows if r and r[0].startswith("Case") and r[2] == "-32767"]
    assert len(pts) == 491 and len(failed) == 9, (name, len(pts), len(failed))
    return pts, failed


def main():
    r7 = {r["HYSYS name"]: r for r in csv.DictReader(open(os.path.join(B2, "batch2-R7-components.csv"), encoding="utf-8"))}
    kij = {}
    for r in csv.DictReader(open(os.path.join(B2, "R9-kij-pairs.csv"), encoding="utf-8")):
        kij[frozenset((r["component i"], r["component j"]))] = float(r["kij"])
    for letter, slug, names, z, fname in CASES:
        pts, failed = load(fname)
        comps, costald, vc = [], [], []
        for n in names:
            r = r7[n]
            comps.append({
                "name": DB_NAME[n],
                "tc": float(r["Tc [C]"]) + 273.15,
                "pc": float(r["Pc [kPa]"]) * 1e3,
                "omega": float(r["Acentricity"]),
                "molarMass": float(r["MW"]),
            })
            costald.append({"vstar": float(r["COSTALD V* [m3/kgmole]"]), "omegaSrk": float(r["COSTALD omega_SRK"])})
            vc.append(float(r["Vc [m3/kgmole]"]))
        pairs = [[i, j, kij[frozenset((names[i], names[j]))]] for i in range(len(names)) for j in range(i + 1, len(names))]
        pressures = [p * 1e3 for p, _ in pts]
        lo = [p for p, _ in pts].index(10000.0)
        hi = [p for p, _ in pts].index(50000.0)
        checks = []
        for k, (p, rho) in enumerate(pts):
            checks.append({
                "path": f"density[{k}]", "expected": rho, "tol": {"abs": 0.05}, "tier": "black-box",
                "blocking": True, "source": SRC,
                "tolReason": f"{p:.0f} kPa; owner's ruling: 0.05 kg/m3 (D65, R11)",
            })
            # The options are reported at 0.1 MPa and every 5 MPa only (the report stays readable).
            for opt in ("density_published", "density_thomson") if p == 100 or p % 5000 == 0 else ():
                checks.append({
                    "path": f"{opt}[{k}]", "expected": rho, "tol": {"abs": 0.05}, "tier": "black-box",
                    "blocking": False, "source": SRC,
                    "tolReason": f"{p:.0f} kPa; an option, reported against HYSYS, not asserted (D65)",
                })
        checks.append({
            "path": "density_ratio", "expected": pts[hi][1] / pts[lo][1], "tol": {"abs": 5e-5}, "tier": "black-box",
            "blocking": True, "source": SRC,
            "tolReason": "rho(50 MPa) / rho(10 MPa), independent of the saturated density and Ps; owner's ruling 5e-5",
        })
        case = {
            "id": "V039",
            "part": f"case {letter}, {slug}",
            "title": f"Compressed liquid at 25 C, 0.1 to 50 MPa, {' / '.join(names)} {' / '.join(map(str, z))}: "
                     "default COSTALD pressure correction against HYSYS (R11; HYSYS failed at "
                     f"{', '.join(f'{p:.0f}' for p in failed)} kPa, dropped)",
            "milestone": 3,
            "target": "thermo.compressed_liquid",
            "input": {
                "model": {"eos": "PR", "kij": pairs},
                "components": comps,
                "composition": z,
                "costald": costald,
                "vc": vc,
                "t": T,
                "pressures": pressures,
                "ratio": [hi, lo],
            },
            "checks": checks,
        }
        path = os.path.join(OUT, f"V039-case-{letter.lower()}-{slug}.json")
        with open(path, "w", encoding="utf-8") as f:
            json.dump(case, f, indent=1)
            f.write("\n")
        print(path, len(checks), "checks")


if __name__ == "__main__":
    main()
