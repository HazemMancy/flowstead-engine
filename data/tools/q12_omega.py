#!/usr/bin/env python3
"""Acentric factors of the Q12 compounds whose papers give a vapour-pressure equation (owner's digest, 2026-11-15;
docs/Q12_CHECKLIST.md). omega = -log10(Psat(0.7 Tc) / Pc) - 1, with each paper's own Tc, Pc and equation (the
equations and constants as transcribed by the owner from the papers; the papers are cited, not stored):

- Methyl diethanolamine: VonNiederhausern, Wilson, Giles, J. Chem. Eng. Data 51 (2006) 1990-1995, Table 7:
  ln(p/Pa) = A + B/T + C ln T + D T^6; fitted 519.7 to 738.4 K. Tc 741.9 K, Pc 4.16 MPa (Table 2 A).
- Sulfolane: Steele, Chirico, Knipmeyer, Nguyen, J. Chem. Eng. Data 42 (1997) 1021-1036, Table 5: Wagner,
  ln(p/pc) = (1/Tr)[A Y + B Y^1.5 + C Y^2.5 + D Y^5], Y = 1 - Tr; Tc 855 K and pc 7290 kPa, both estimated (the
  compound decomposes).
- Carbon disulfide: Seshadri, Viswanath, Kuloor, J. Indian Inst. Sci. 50(4) (1968) 295, eq. 1:
  log10(P/atm) = A + B/T + C log10 T + D T, valid 1 to 78 atm. Tc 552.16 K, Pc 78.0 atm (Table I).

Not part of the engine. Standard library only. Run from the repository root:
    python3 -I data/tools/q12_omega.py
Writes data/literature/acentric-factors.csv; checked by data/tools/test_q12_omega.py.
"""
import csv
import math
import os

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ATM = 101325.0


def mdea_p(t):
    a, b, c, d = 82.8943, -11011.8, -8.03383, 1.68146e-18
    return math.exp(a + b / t + c * math.log(t) + d * t ** 6)


SULFOLANE_TC, SULFOLANE_PC = 855.0, 7290e3


def sulfolane_p(t):
    a, b, c, d = -12.37702, 9.78168, -6.99953, -1.91145
    tr = t / SULFOLANE_TC
    y = 1.0 - tr
    return SULFOLANE_PC * math.exp((a * y + b * y ** 1.5 + c * y ** 2.5 + d * y ** 5) / tr)


def cs2_p(t):
    a, b, c, d = 4.299296, -1385.15367, -2.087939e-2, 2.929449e-4
    return ATM * 10 ** (a + b / t + c * math.log10(t) + d * t)


def omega(p_of, tc, pc):
    return -math.log10(p_of(0.7 * tc) / pc) - 1.0


COMPOUNDS = [
    # name, cas, source id, Tc K, Pc Pa, equation, grade, note
    ("Methyl diethanolamine", "105-59-9", "vonniederhausern-wilson-giles-2006", 741.9, 4.16e6, mdea_p, "single source",
     "omega from the paper's vapour-pressure equation (Table 7) at Tr = 0.7 (519.33 K), the bottom edge of its fitted "
     "range (519.7 to 738.4 K), with the paper's Tc and Pc (Table 2 A)"),
    ("Sulfolane", "126-33-0", "steele-chirico-knipmeyer-nguyen-1997", SULFOLANE_TC, SULFOLANE_PC, sulfolane_p, "estimated",
     "omega from the paper's Wagner equation (Table 5) at Tr = 0.7 with its estimated Tc and pc (the compound "
     "decomposes; one consistent estimated set; the paper prints 0.5234)"),
    ("Carbon disulfide", "75-15-0", "seshadri-viswanath-kuloor-1968", 552.16, 78.0 * ATM, cs2_p, "single source",
     "omega from the paper's eq. 1 at Tr = 0.7 (386.51 K) with its selected Tc and Pc (Table I); the primary "
     "measurements are of 1882, 1898 and 1943"),
]


def main():
    path = os.path.join(ROOT, "data", "literature", "acentric-factors.csv")
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f)
        w.writerow(["name", "cas", "source_id", "omega", "grade", "note"])
        for name, cas, sid, tc, pc, p_of, grade, note in COMPOUNDS:
            om = omega(p_of, tc, pc)
            w.writerow([name, cas, sid, f"{om:.6f}", grade, note])
            print(f"{name:24s} omega {om:.6f}  (Psat(0.7 Tc) {p_of(0.7 * tc) / 1e3:.3f} kPa)")


if __name__ == "__main__":
    main()
