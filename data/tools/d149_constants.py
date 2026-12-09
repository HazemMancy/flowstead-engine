"""D149: values the critical-constants audit derives (not transcribed) for data/literature/critical-overrides.csv.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

1. Acentric factors of the compounds whose Tc and pc D149 replaces with the IUPAC review's (n-heptane, methanol,
   ethanol): omega by its definition, -log10(p_sat(0.7 Tc) / pc) - 1, with the IUPAC Tc and pc and p_sat from the
   compound's reference equation of state (CoolProp 8.0.0, the source of the values replaced). Needs CoolProp.
2. n-eicosane Vc: Ambrose and Tsonopoulos (1995) Table 1 (p. 532) recommends Vc up to n-octadecane only. The estimate
   is a quadratic in the carbon number n fitted to the paper's C8 to C16 Vc and evaluated at n = 20. Out-of-sample
   test: the same fit at C17 and C18 against the paper's own values (standard library only; data/tools/test_d149.py).

Run from the repository root: python data/tools/d149_constants.py
"""

import math

# Ambrose and Tsonopoulos (1995) Table 1, p. 532: n -> Vc / (cm3/mol), as printed (read from the page image, D149).
AT95_VC = {8: 492, 9: 555, 10: 624, 11: 689, 12: 754, 13: 823, 14: 894, 15: 966, 16: 1034, 17: 1103, 18: 1189}
FIT_N = range(8, 17)
TEST_N = (17, 18)

# IUPAC Tc / K and pc / MPa of the replaced sets: AT95 Table 1 p. 532 (n-heptane); Gude and Teja (1995) Table 1
# p. 1027 (methanol, ethanol).
IUPAC = {"n-Heptane": (540.2, 2.74), "Methanol": (512.5, 8.084), "Ethanol": (514.0, 6.137)}


def quadratic_fit(xs, ys):
    """Least-squares a + b x + c x^2 by the normal equations (3 x 3, Cramer's rule)."""
    s = [sum(x ** k for x in xs) for k in range(5)]
    t = [sum(y * x ** k for x, y in zip(xs, ys)) for k in range(3)]
    m = [[s[0], s[1], s[2]], [s[1], s[2], s[3]], [s[2], s[3], s[4]]]

    def det(a):
        return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))

    d = det(m)
    coef = []
    for j in range(3):
        mj = [row[:] for row in m]
        for i in range(3):
            mj[i][j] = t[i]
        coef.append(det(mj) / d)
    return coef


def eicosane_vc():
    """(Vc at n = 20 in cm3/mol, {n: relative miss} at the out-of-sample carbon numbers)."""
    a, b, c = quadratic_fit(list(FIT_N), [AT95_VC[n] for n in FIT_N])
    v = lambda n: a + b * n + c * n * n  # noqa: E731
    return v(20), {n: v(n) / AT95_VC[n] - 1 for n in TEST_N}


def omegas():
    import CoolProp.CoolProp as CP

    out = {}
    for fluid, (tc, pc) in IUPAC.items():
        ps = CP.PropsSI("P", "T", 0.7 * tc, "Q", 0, fluid)
        out[fluid] = (-math.log10(ps / (pc * 1e6)) - 1, CP.PropsSI("acentric", fluid), ps)
    return out


if __name__ == "__main__":
    vc20, miss = eicosane_vc()
    print(f"n-eicosane Vc estimate {vc20:.2f} cm3/mol; out-of-sample " +
          ", ".join(f"C{n} {100 * r:+.2f} %" for n, r in miss.items()))
    for fluid, (w, w_old, ps) in omegas().items():
        print(f"{fluid}: omega {w:.6f} (reference EOS {w_old:.6f}); p_sat(0.7 Tc) {ps:.3f} Pa")
