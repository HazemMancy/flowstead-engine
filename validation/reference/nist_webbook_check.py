#!/usr/bin/env python3
"""Task M1-9: re-check 10 reference values of docs/VALIDATION.md (reference EOS via CoolProp 8.0.0) against the
NIST Chemistry WebBook (SRD 69) directly.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root:  python3 -I validation/reference/nist_webbook_check.py [raw-dir]

It queries webbook.nist.gov/cgi/fluid.cgi (12 digits), prints the comparison as a Markdown table for VALIDATION
section 2, and saves the raw responses in raw-dir if given. The raw pages are not committed: NIST SRD is licence
class B (DATA_SOURCES 5.1); only the compared numbers are quoted, with their URLs.
"""
import os
import sys
import urllib.parse
import urllib.request

BASE = "https://webbook.nist.gov/cgi/fluid.cgi"
R = 8.314462618  # J/(mol K), CODATA 2018
ID = {"methane": "C74828", "ethane": "C74840", "propane": "C74986", "carbon dioxide": "C124389"}

# (case, fluid, kind, T K, p MPa or None, column, factor to the VALIDATION unit, label, CoolProp value)
POINTS = [
    ("V009", "methane", "iso", 300.0, 5.0, "Density (kg/m3)", 1.0, "density, kg/m3", 34.97171),
    ("V009", "methane", "iso", 300.0, 5.0, "Cp (J/mol*K)", 1.0, "Cp, J/(mol K)", 41.23421),
    ("V009", "methane", "iso", 300.0, 5.0, "Sound Spd. (m/s)", 1.0, "speed of sound, m/s", 439.2547),
    ("V009", "methane", "iso", 300.0, 5.0, "Joule-Thomson (K/MPa)", 1e-6, "Joule-Thomson, K/Pa", 3.942829e-6),
    ("V010", "methane", "iso", 200.0, 5.0, "Cp (J/mol*K)", 1.0, "Cp, J/(mol K)", 116.67265),
    ("V011", "methane", "iso", 250.0, 10.0, "Z", 1.0, "Z (from density, R = 8.314462618)", 0.686495),
    ("V012", "ethane", "iso", 300.0, 3.0, "Sound Spd. (m/s)", 1.0, "speed of sound, m/s", 254.1104),
    ("V014", "carbon dioxide", "iso", 320.0, 10.0, "Cp (J/mol*K)", 1.0, "Cp, J/(mol K)", 335.24445),
    ("V021", "propane", "sat", 300.0, None, "Pressure (MPa)", 1e6, "saturation pressure, Pa", 997682.62),
    ("V022", "carbon dioxide", "sat", 280.0, None, "Pressure (MPa)", 1e6, "saturation pressure, Pa", 4160739.12),
]


def url(fluid, kind, t, p, dunit):
    q = {"Action": "Data", "Wide": "on", "ID": ID[fluid], "Digits": "12", "RefState": "DEF", "TUnit": "K",
         "PUnit": "MPa", "DUnit": dunit, "HUnit": "kJ/mol", "WUnit": "m/s", "VisUnit": "uPa*s", "STUnit": "N/m"}
    if kind == "iso":
        q.update({"Type": "IsoTherm", "T": t, "PLow": p, "PHigh": p, "PInc": 1})
    else:
        q.update({"Type": "SatP", "TLow": t, "THigh": t, "TInc": 1})
    return BASE + "?" + urllib.parse.urlencode(q)


def fetch(u, raw_dir, name):
    req = urllib.request.Request(u, headers={"User-Agent": "Mozilla/5.0 (compatible; validation-check)"})
    with urllib.request.urlopen(req, timeout=60) as r:
        text = r.read().decode("utf-8")
    if raw_dir:
        with open(os.path.join(raw_dir, name), "w", encoding="utf-8") as fh:
            fh.write(f"# {u}\n{text}")
    lines = [ln for ln in text.splitlines() if ln.strip()]
    head = lines[0].split("\t")
    row = lines[1].split("\t")
    return dict(zip(head, row))


def main():
    raw_dir = sys.argv[1] if len(sys.argv) > 1 else None
    if raw_dir:
        os.makedirs(raw_dir, exist_ok=True)
    print("| Case | Fluid, state | Property | WebBook | CoolProp 8.0.0 (VALIDATION) | Difference, rel |")
    print("|---|---|---|---|---|---|")
    worst = 0.0
    for k, (case, fluid, kind, t, p, col, f, label, cp) in enumerate(POINTS):
        dunit = "kg/m3" if col == "Density (kg/m3)" else "mol/l"
        u = url(fluid, kind, t, p, dunit)
        row = fetch(u, raw_dir, f"{k:02d}-{case}.tsv")
        if col == "Z":
            c = float(row["Density (mol/l)"]) * 1e3
            nist = p * 1e6 / (c * R * t)
        else:
            nist = float(row[col]) * f
        if kind == "sat":
            # one row per phase: both carry the same pressure; check the temperature matched
            assert abs(float(row["Temperature (K)"]) - t) < 1e-9, row
        d = cp / nist - 1.0
        worst = max(worst, abs(d))
        state = f"{t:g} K, {p:g} MPa" if p else f"saturation at {t:g} K"
        print(f"| {case} | {fluid}, {state} | {label} | {nist:.10g} | {cp:.10g} | {d:+.1e} |")
    print(f"\nworst |difference| {worst:.1e}")


if __name__ == "__main__":
    main()
