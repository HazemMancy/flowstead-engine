# Checks of the Deaton-Frost transcription using the book itself and IAPWS (no hydrate model).
# 1. Every series rises with T. 2. For methane and ethane, the above-32 F line (hydrate-liquid water-gas) and the
# below-32 F line (hydrate-ice-gas) meet at 32 F. 3. Clapeyron: the slope change at the quadruple point,
# dH(H-Lw-V) - dH(H-I-V) = n * dH_fus(ice), gives the hydration number n; the book's Table 9 (p. 29) gives 7 (methane)
# and 8 (ethane) from its own measurements. dH_fus from IAPWS (R10-06 ice Gibbs function + IAPWS-95 liquid).
import csv, math, sys
from collections import defaultdict
import numpy as np
import CoolProp.CoolProp as CP
sys.path.insert(0, "../ice")
from ice_check import g_ice, Tt, pt

rows = list(csv.DictReader(open("deaton_frost_1946.csv")))
series = defaultdict(list)
for r in rows:
    series[(r["system"], r["composition"], r["source"])].append((float(r["T_K"]), float(r["P_kPa"])))
print("1. Monotonic in T (equal-T repeats allowed):")
bad = 0
for k, v in series.items():
    v = sorted(v)
    for (t1, p1), (t2, p2) in zip(v, v[1:]):
        if t2 > t1 and p2 <= p1:
            print("   not rising:", k[0], k[1][:20], k[2], (t1, p1), (t2, p2)); bad += 1
print("   all series rise" if not bad else f"   {bad} exceptions")

# IAPWS enthalpy of fusion at the triple point: h_liquid - h_ice; h_ice = g - T dg/dT
def h_ice(T, p, d=1e-4):
    return g_ice(T, p) - T * (g_ice(T + d, p) - g_ice(T - d, p)) / (2 * d)
hL = CP.PropsSI("Hmass", "T", Tt, "Q", 0, "Water")
dHfus = (hL - h_ice(Tt, pt)) * 18.015268e-3   # J/mol
print(f"2. IAPWS enthalpy of fusion at the triple point: {dHfus:.1f} J/mol")
T0 = 273.15
for gas, fl in (("methane", "Methane"), ("ethane", "Ethane")):
    above = sorted((t, p) for (s, c, src), v in series.items() if s == gas and "Table 2" in src for t, p in v)
    below = sorted((t, p) for (s, c, src), v in series.items() if s == gas and "Table 5" in src for t, p in v)
    fa = np.polyfit([1 / t for t, _ in above], [math.log(p) for _, p in above], 1)
    fb = np.polyfit([1 / t for t, _ in below], [math.log(p) for _, p in below], 1)
    pa, pb = math.exp(np.polyval(fa, 1 / T0)), math.exp(np.polyval(fb, 1 / T0))
    Tq = 1 / ((fb[1] - fa[1]) / (fa[0] - fb[0]))
    pq = math.exp(np.polyval(fa, 1 / Tq))
    Z = CP.PropsSI("Z", "T", T0, "P", pq * 1e3, fl)
    dHa, dHb = -fa[0] * Z * 8.314462618, -fb[0] * Z * 8.314462618
    print(f"   {gas}: at 273.15 K above-line {pa:.0f} kPa, below-line {pb:.0f} kPa ({100*(pa/pb-1):+.1f} %); "
          f"lines cross at {Tq-273.15:+.2f} C, {pq:.0f} kPa")
    print(f"      Clapeyron (Z {Z:.3f}): dH above {dHa/1e3:.1f} kJ/mol gas, below {dHb/1e3:.1f}; "
          f"hydration number n = {(dHa-dHb)/dHfus:.2f} (book Table 9: {7 if gas=='methane' else 8})")
