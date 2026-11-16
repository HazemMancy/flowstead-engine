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

Owner's digest v2 (2026-11-15; D77). Rule: omega by its definition with the Tc and pc the engine ships (the IUPAC
values), p from the paper's equation (as OMEGA_FROM_DEFINITION, D58):
- n-C13, n-C14, n-C16, n-C20: Ambrose and Walton, Pure Appl. Chem. 61 (1989) 1395, Table 1, Wagner (2.5, 5),
  ln(p/pc) = (a t + b t^1.5 + c t^2.5 + d t^5) / Tr with the paper's own Tc, pc
  (data/literature/ambrose-walton-1989-table1.csv), evaluated at 0.7 Tc(IUPAC).
- 1,3-Butadiene: Scott, Meyers, Rands, Brickwedde, Bekkedahl, J. Res. NBS 35 (1945) 39, Eq. 4 (triple point to Tc).
- Methylcyclopentane, methylcyclohexane: Willingham, Taylor, Pignocco, Rossini, J. Res. NBS 35 (1945) 219, Table 3
  Antoine, measured below 0.7 Tc; a Wagner (2.5, 5) equation least-squares fitted to the Antoine values over the
  measured range (40 points) and constrained through the IUPAC critical point (Ambrose's method). The method is
  checked on the same paper's cyclohexane, benzene and toluene against the database's reference-EOS omega.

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


MMHG = 101325.0 / 760.0


def ambrose_walton():
    """name -> (Tc K, pc Pa, a, b, c, d) of Ambrose and Walton (1989) Table 1."""
    out = {}
    for r in csv.DictReader(open(os.path.join(ROOT, "data", "literature", "ambrose-walton-1989-table1.csv"), encoding="utf-8")):
        out[r["alkane"]] = (float(r["Tc [K] (A&W)"]), float(r["pc [MPa] (A&W)"]) * 1e6,
                            float(r["a"]), float(r["b"]), float(r["c"]), float(r["d"]))
    return out


def wagner(tc, pc, a, b, c, d):
    def p(t):
        tr = t / tc
        x = 1.0 - tr
        return pc * math.exp((a * x + b * x ** 1.5 + c * x ** 2.5 + d * x ** 5) / tr)
    return p


def normal_boiling_point(p_of, lo, hi):
    """T where p_of(T) = 101.325 kPa, by bisection on [lo, hi] (D81 ruling 3)."""
    for _ in range(200):
        m = 0.5 * (lo + hi)
        if p_of(m) < 101325.0:
            lo = m
        else:
            hi = m
    return 0.5 * (lo + hi)


def butadiene_p(t):
    """Scott et al. (1945) Eq. 4, T = t + 273.16; Pa."""
    x = 125000.0 - t * t
    lp = 7.2363 - (1165.21 + 1.5875e-4 * x * (10 ** (0.766e-10 * x * x) - 1.0)) / t
    if t < 243.16:
        lp -= 2e-14 * (t - 243.16) ** 6
    return 10 ** lp * MMHG


def antoine(a, b, c):
    """Willingham et al. (1945) Table 3: log10(p/mmHg) = A - B / (C + t), t in C; Pa."""
    return lambda t: 10 ** (a - b / (c + t - 273.15)) * MMHG


def solve4(m, v):
    """Gaussian elimination with partial pivoting, 4 x 4."""
    n = len(v)
    m = [row[:] + [v[i]] for i, row in enumerate(m)]
    for k in range(n):
        piv = max(range(k, n), key=lambda i: abs(m[i][k]))
        m[k], m[piv] = m[piv], m[k]
        for i in range(k + 1, n):
            f = m[i][k] / m[k][k]
            for j in range(k, n + 1):
                m[i][j] -= f * m[k][j]
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (m[i][n] - sum(m[i][j] * x[j] for j in range(i + 1, n))) / m[i][i]
    return x


def wagner_through_critical(p_of, t_lo, t_hi, tc, pc, n=40):
    """Least-squares Wagner (2.5, 5) fit of p_of over [t_lo, t_hi] (n points), through (Tc, pc) by construction."""
    rows, ys = [], []
    for k in range(n):
        t = t_lo + (t_hi - t_lo) * k / (n - 1)
        tr = t / tc
        x = 1.0 - tr
        rows.append([x, x ** 1.5, x ** 2.5, x ** 5])
        ys.append(math.log(p_of(t) / pc) * tr)
    ata = [[sum(r[i] * r[j] for r in rows) for j in range(4)] for i in range(4)]
    aty = [sum(r[i] * y for r, y in zip(rows, ys)) for i in range(4)]
    return wagner(tc, pc, *solve4(ata, aty))


# (name, A, B, C, measured from, to, in C) of Willingham et al. (1945) Table 3.
WILLINGHAM = {
    "Methylcyclopentane": (6.86283, 1186.059, 226.042, 15.0, 72.6),
    "Methylcyclohexane": (6.82689, 1272.864, 221.630, 25.6, 101.8),
    # The method check (compounds already in the database).
    "Cyclohexane": (6.84498, 1203.526, 222.863, 19.9, 81.6),
    "Benzene": (6.89324, 1203.835, 219.924, 14.5, 80.9),
    "Toluene": (6.95337, 1343.943, 219.377, 35.4, 111.5),
}


def willingham_p(name, tc, pc):
    a, b, c, lo, hi = WILLINGHAM[name]
    return wagner_through_critical(antoine(a, b, c), lo + 273.15, hi + 273.15, tc, pc)


def iupac(name):
    for r in csv.DictReader(open(os.path.join(ROOT, "data", "literature", "critical-constants.csv"), encoding="utf-8")):
        if r["name"] == name:
            return float(r["tc_K"]), float(r["pc_MPa"]) * 1e6
    raise KeyError(name)


def v2_compounds():
    """The compounds of the v2 digest: (name, cas, source id, Tc, pc, p(T), note)."""
    aw = ambrose_walton()
    out = []
    for name, cas, key in [("N-tridecane", "629-50-5", "tridecane"), ("N-tetradecane", "629-59-4", "tetradecane"),
                           ("N-hexadecane", "544-76-3", "hexadecane"), ("N-eicosane", "112-95-8", "eicosane")]:
        tc, pc = iupac(name)
        out.append((name, cas, "ambrose-walton-1989", tc, pc, wagner(*aw[key]),
                    f"omega by its definition with the IUPAC Tc and pc (Ambrose and Tsonopoulos 1995) and p from Ambrose "
                    f"and Walton (1989) Table 1 ({key}, Wagner 2.5, 5, with that paper's own Tc and pc); the vapour "
                    f"pressures are measured, Tc and pc above C12 are estimates in both reviews"))
    tc, pc = iupac("1,3-butadiene")
    out.append(("1,3-butadiene", "106-99-0", "scott-et-al-1945", tc, pc, butadiene_p,
                "omega by its definition with the IUPAC Tc and pc and p from Scott et al. (1945) Eq. 4, measured from the "
                "triple point to Tc (it gives 101.30 kPa at the paper's normal boiling point, 268.74 K)"))
    for name, cas in [("Methylcyclopentane", "96-37-7"), ("Methylcyclohexane", "108-87-2")]:
        tc, pc = iupac(name)
        a, b, c, lo, hi = WILLINGHAM[name]
        out.append((name, cas, "willingham-et-al-1945", tc, pc, willingham_p(name, tc, pc),
                    f"omega by its definition with the IUPAC Tc and pc; p from a Wagner (2.5, 5) fit to Willingham et al. "
                    f"(1945) Table 3 Antoine over its measured range ({lo} to {hi} C, below 0.7 Tc) through the IUPAC "
                    f"critical point; the method reproduces the reference-EOS omega of cyclohexane, benzene and toluene "
                    f"from the same paper within 0.001 (data/tools/test_q12_omega.py)"))
    return out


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
        for name, cas, sid, tc, pc, p_of, note in v2_compounds():
            om = omega(p_of, tc, pc)
            w.writerow([name, cas, sid, f"{om:.6f}", "single source", note])
            print(f"{name:24s} omega {om:.6f}  (Psat(0.7 Tc) {p_of(0.7 * tc) / 1e3:.3f} kPa)")
        # Monoethanolamine: Herrig (2018) Table 5.6 gives omega 0.573 from its EOS, with its pc and rho_c (one set).
        w.writerow(["Monoethanolamine", "141-43-5", "herrig-2018", "0.573", "single source",
                    "omega 0.573 from Herrig's equation of state (Table 5.6), one consistent set with its pc and rho_c; "
                    "the owner's coding of the EOS gives 0.57264"])


if __name__ == "__main__":
    main()
