#!/usr/bin/env python3
"""Tasks M2-4 / D51: reference liquid densities for the COSTALD, Rackett and volume-shift tests of
crates/thermo/tests/density.rs.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root:  python3 -I validation/reference/liquid_density_reference.py

Prints (1) saturated liquid densities at 298.15 K from the NIST Chemistry WebBook (SRD 69, fluid.cgi, 12 digits)
beside CoolProp 8.0.0 (the same reference equations of state); (2) saturated liquid densities of every database
compound with a CoolProp fluid at Tr 0.6 and 0.8; (3) compressed-liquid and mixture densities (CoolProp; mixtures by
its GERG-2008-type multi-fluid model). The numbers are quoted in the test file with this script as their source.
NIST pages are not stored (DATA_SOURCES 5.1).
"""
import csv
import os
import urllib.parse
import urllib.request

import CoolProp
import CoolProp.CoolProp as CP

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
BASE = "https://webbook.nist.gov/cgi/fluid.cgi"
NIST = [("Propane", "C74986", "n-Propane"), ("N-butane", "C106978", "n-Butane"), ("N-hexane", "C110543", "n-Hexane"),
        ("Benzene", "C71432", "Benzene")]


def nist_sat_liquid_density(cid, t):
    q = {"Action": "Data", "Wide": "on", "ID": cid, "Type": "SatP", "Digits": "12", "THigh": t, "TLow": t, "TInc": 1,
         "RefState": "DEF", "TUnit": "K", "PUnit": "MPa", "DUnit": "kg/m3", "HUnit": "kJ/mol", "WUnit": "m/s",
         "VisUnit": "uPa*s", "STUnit": "N/m"}
    req = urllib.request.Request(BASE + "?" + urllib.parse.urlencode(q), headers={"User-Agent": "flowstead-engine-validation/1.0"})
    lines = urllib.request.urlopen(req, timeout=60).read().decode().strip().splitlines()
    head, row = lines[0].split("\t"), lines[1].split("\t")
    return float(row[head.index("Density (l, kg/m3)")])


def main():
    print(f"CoolProp {CoolProp.__version__}")
    print("# 1. NIST WebBook, saturated liquid at 298.15 K, kg/m3 (name, NIST, CoolProp)")
    for name, cid, fluid in NIST:
        print(f'("{name}", {nist_sat_liquid_density(cid, 298.15):.4f}, {CP.PropsSI("D", "T", 298.15, "Q", 0, fluid):.4f}),')
    print("# 2. saturated liquid at Tr 0.6 and 0.8 (name, T K, kg/m3)")
    for r in csv.DictReader(open(os.path.join(ROOT, "data", "tools", "component_list.csv"))):
        f = r["coolprop_fluid"]
        if not f:
            continue
        tc = CP.PropsSI("Tcrit", f)
        for tr in (0.6, 0.8):
            t = round(tr * tc, 2)
            if t > CP.PropsSI("Ttriple", f) + 1:
                print(f'("{r["name"]}", {t}, {CP.PropsSI("D", "T", t, "Q", 0, f):.3f}),')
    print("# 3. compressed liquids (name, T K, P Pa, kg/m3)")
    for name, f, t, p in [("Propane", "n-Propane", 260.0, 20e6), ("Propane", "n-Propane", 300.0, 30e6),
                          ("Propane", "n-Propane", 320.0, 5e6), ("N-heptane", "n-Heptane", 300.0, 1e5),
                          ("N-heptane", "n-Heptane", 400.0, 20e6), ("N-heptane", "n-Heptane", 450.0, 50e6),
                          ("Toluene", "Toluene", 350.0, 10e6), ("Cyclohexane", "CycloHexane", 330.0, 30e6),
                          ("N-decane", "n-Decane", 400.0, 30e6), ("Benzene", "Benzene", 350.0, 40e6)]:
        print(f'("{name}", {t}, {p:.0f}.0, {CP.PropsSI("D", "T", t, "P", p, f):.4f}),')
    print("# 4. mixtures, liquid at T, P (fluids, mole fractions, T K, P Pa, kg/m3)")
    for fluids, x, t, p in [(("Methane", "Ethane", "n-Propane"), (0.90, 0.07, 0.03), 115.0, 1e6),
                            (("n-Propane", "n-Butane"), (0.5, 0.5), 300.0, 2e6),
                            (("Ethane", "n-Heptane"), (0.3, 0.7), 320.0, 5e6),
                            (("n-Pentane", "n-Octane"), (0.4, 0.6), 330.0, 1e6),
                            (("Methane", "n-Decane"), (0.3, 0.7), 340.0, 15e6)]:
        st = CP.AbstractState("HEOS", "&".join(fluids))
        st.set_mole_fractions(list(x))
        st.specify_phase(CP.iphase_liquid)
        st.update(CP.PT_INPUTS, p, t)
        print(fluids, x, t, p, f"{st.rhomass():.3f}")
    print("# 5. near-ideal pairs: ideal mixing of the pure reference volumes (fluids, x, T K, P Pa, kg/m3)")
    for fluids, x, t, p in [(("n-Pentane", "n-Octane"), (0.4, 0.6), 330.0, 1e6), (("Benzene", "Toluene"), (0.5, 0.5), 320.0, 1e6)]:
        m = [CP.PropsSI("M", f) for f in fluids]
        v = sum(xi * mi / CP.PropsSI("D", "T", t, "P", p, f) for xi, mi, f in zip(x, m, fluids))
        print(fluids, x, t, p, f"{sum(xi * mi for xi, mi in zip(x, m)) / v:.3f}")
    print("# 6. volume-shift comparison: saturation at Tr 0.5 to 0.8 (name, T K, P_sat Pa, liquid kg/m3), EOS of each fluid")
    for name, f in [("Methane", "Methane"), ("Ethane", "Ethane"), ("Propane", "n-Propane"), ("Isobutane", "IsoButane"),
                    ("N-butane", "n-Butane"), ("Isopentane", "Isopentane"), ("N-pentane", "n-Pentane"),
                    ("N-hexane", "n-Hexane"), ("Nitrogen", "Nitrogen"), ("Carbon dioxide", "CarbonDioxide"),
                    ("Hydrogen sulfide", "HydrogenSulfide")]:
        print(f"// {name}: {CP.get_fluid_param_string(f, 'BibTeX-EOS')}")
        tc = CP.PropsSI("Tcrit", f)
        for tr in (0.5, 0.6, 0.7, 0.8):
            t = round(tr * tc, 2)
            if t > CP.PropsSI("Ttriple", f) + 1:
                print(f'("{name}", {t}, {CP.PropsSI("P", "T", t, "Q", 0, f):.1f}, {CP.PropsSI("D", "T", t, "Q", 0, f):.3f}),')


if __name__ == "__main__":
    main()
