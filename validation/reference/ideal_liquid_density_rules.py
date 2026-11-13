#!/usr/bin/env python3
"""Evidence for ARCHITECTURE Q9 / DECISIONS D26: do simple stated rules reproduce HYSYS's Ideal Liq Density?

Compares HYSYS V15's R6 values (validation/hysys/2026-11-13-batch1) with the real fluid from the reference
equations of state in CoolProp 8.0.0 (MIT): saturated liquid at the normal boiling point and at the triple point
for compounds supercritical at 60 F; saturated liquid at 60 F (288.7056 K) for the others. Not part of the engine.
Acetylene is not in CoolProp. Run: python3 -I ideal_liquid_density_rules.py   (needs CoolProp)
"""
import CoolProp.CoolProp as CP

T60 = 288.705556  # 60 F
SUPER = {"Methane": 299.39401, "Ethylene": 383.22601, "Nitrogen": 806.37402, "Oxygen": 1137.6801,
         "Argon": 1370.1801, "Hydrogen": 69.859100, "Helium": 124.06400, "CarbonMonoxide": 799.38800}
SUB = {"Ethane": 355.68301, "CarbonDioxide": 825.33502, "HydrogenSulfide": 788.40802, "NitrousOxide": 816.88000,
       "Propane": 506.67801, "n-Butane": 583.22302, "n-Hexane": 662.66400, "Benzene": 882.19000, "Water": 997.98602}


def pct(r, h):
    return f"{100 * (r / h - 1):+7.2f} %"


print("Supercritical at 60 F: HYSYS against saturated liquid at NBP and at the triple point")
for f, h in SUPER.items():
    tb = CP.PropsSI("T", "P", 101325, "Q", 0, f)
    rb = CP.PropsSI("D", "T", tb, "Q", 0, f)
    tt = CP.PropsSI("TTRIPLE", f)
    rt = CP.PropsSI("D", "T", tt + 1e-6, "Q", 0, f)
    print(f"  {f:15s} HYSYS {h:10.4f}  NBP {rb:10.4f} {pct(rb, h)}  triple {rt:10.4f} {pct(rt, h)}")
print("Subcritical at 60 F: HYSYS against saturated liquid at 60 F")
for f, h in SUB.items():
    rs = CP.PropsSI("D", "T", T60, "Q", 0, f)
    print(f"  {f:15s} HYSYS {h:10.4f}  sat. liquid {rs:10.4f} {pct(rs, h)}")
