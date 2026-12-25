#!/usr/bin/env python3
"""Ethylene, diethylene and triethylene glycol: acentric factor, normal boiling point and ideal-gas Cp (task D180).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

- Vapour pressure: Wagner (2.5, 5), ln(p/pc) = (a t + b t^1.5 + c t^2.5 + d t^5) / Tr, t = 1 - Tr, fitted by the project to
  validation/literature/glycols/vapour-pressure.csv and the heats of vaporisation of heat-of-vaporisation.csv, through the
  critical point the engine ships. omega = -log10(p(0.7 Tc) / pc) - 1 (D77). 0.7 Tc of ethylene glycol (504 K) and of
  diethylene glycol (527 K) lies above the vapour pressures (471 and 485 K): extrapolated.
- Ideal-gas Cp: ethylene glycol from Chao, Hall, Marsh, Wilhoit, J. Phys. Chem. Ref. Data 15 (1986) 1369, Table 11 (p. 1387).
  Diethylene and triethylene glycol: ESTIMATED by additivity, ethylene glycol + n (diethyl ether - ethane), n = 1, 2, with the
  ideal parts of the reference equations of Thol 2014 and Buecker 2006 (CoolProp 8.0.0). The method, ethanol = (ethane +
  ethylene glycol) / 2 against Schroeder 2014, is 3.0 to 3.7 % high from 200 to 800 K.

Standard library only. Run from the repository root:
    python3 -I data/tools/d180_glycols.py
prints the rows of data/literature/critical-overrides.csv; checked by data/tools/test_d180_glycols.py.
"""
import math

R = 8.314462618
# name: Tc K, pc Pa, Wagner a, b, c, d; omega and Tb as shipped.
VP = {
    "Ethylene glycol": (720.0, 8.0e6, (-9.5926, 6.0283, -10.9367, 3.1147), 0.5007, 470.35),
    "Diethylene glycol": (753.0, 4.83e6, (-6.4969, -2.8626, -1.7289, -6.6895), 0.5640, 517.03),
    "Triethylene glycol": (788.0, 3.57e6, (-10.1521, 5.7979, -11.6417, 4.0909), 0.6484, 561.15),
}
# Chao et al. 1986 Table 11: T K, Cp J/(mol K), from the page image. (The table's head prints M = 68.0682, a misprint of 62.0682.)
CHAO = [(200.0, 65.0), (273.15, 77.9), (298.15, 82.7), (300.0, 83.0), (400.0, 102.2), (500.0, 119.4), (600.0, 133.9),
        (700.0, 145.8), (800.0, 155.9), (900.0, 164.5), (1000.0, 171.9)]
# cp0 of diethyl ether minus cp0 of ethane, J/(mol K), CoolProp 8.0.0, at the same temperatures to 800 K.
ETHER_LINK = [52.817, 64.774, 68.125, 68.360, 79.339, 88.458, 96.790, 104.498, 111.548]
# cp0 / R = 4 + sum v (u/T)^2 exp(u/T) / (exp(u/T) - 1)^2, the project's fit of the table values.
PLANCK = {
    "Ethylene glycol": ((5.464, 454.2), (12.137, 1668.8), (5.822, 4153.3)),
    "Diethylene glycol": ((13.614, 407.9), (15.368, 1525.6), (12.784, 3399.4)),
    "Triethylene glycol": ((21.849, 398.8), (19.116, 1466.7), (20.28, 3336.0)),
}


def pressure(name, t):
    tc, pc, (a, b, c, d), _, _ = VP[name]
    y = 1.0 - t / tc
    return pc * math.exp((a * y + b * y ** 1.5 + c * y ** 2.5 + d * y ** 5) * tc / t)


def omega(name):
    tc, pc = VP[name][:2]
    return -math.log10(pressure(name, 0.7 * tc) / pc) - 1.0


def boiling_point(name):
    lo, hi = 400.0, 600.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if pressure(name, mid) < 101325.0 else (lo, mid)
    return 0.5 * (lo + hi)


def cp_table(name):
    """The values the Cp constants were fitted to: (T, Cp)."""
    n = ("Ethylene glycol", "Diethylene glycol", "Triethylene glycol").index(name)
    if n == 0:
        return CHAO
    return [(t, cp + n * link) for (t, cp), link in zip(CHAO, ETHER_LINK)]


def cp(name, t):
    s = 4.0
    for v, u in PLANCK[name]:
        x = u / t
        s += v * x * x * math.exp(x) / (math.exp(x) - 1.0) ** 2
    return R * s


def main():
    for name in VP:
        print(f"{name}: omega {omega(name):.4f}, Tb {boiling_point(name):.2f} K, Cp(298.15 K) {cp(name, 298.15):.1f} J/(mol K)")


if __name__ == "__main__":
    main()
