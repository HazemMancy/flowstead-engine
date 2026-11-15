#!/usr/bin/env python3
"""Independent reference calculations for docs/VALIDATION.md.

Not part of the engine. Plain-Python evaluation of the published cubic-EOS formulae
(Peng & Robinson 1976; Soave 1972; departure functions as in Poling, Prausnitz & O'Connell,
5th ed., ch. 4 and 6; Rachford & Rice 1952) written straight from docs/THERMO-DESIGN.md.
Every case carries its own constants, so the numbers do not depend on the engine's database.

Run:  python3 -I cubic_reference.py            (prints the "hand calculation" values)
      python3 -I cubic_reference.py --coolprop  (also prints reference-EOS values; needs CoolProp, MIT)
"""
import math
import sys

R = 8.314462618  # J/(mol K), CODATA 2018 (exact)

# Case constants: Tc [K], Pc [Pa], omega [-], M [kg/mol]. Rounded values, fixed here for the cases.
C = {
    "methane": (190.564, 4.5992e6, 0.01142, 16.0428e-3),
    "ethane": (305.322, 4.8722e6, 0.0995, 30.069e-3),
    "propane": (369.89, 4.2512e6, 0.1521, 44.0956e-3),
    "co2": (304.1282, 7.3773e6, 0.22394, 44.0098e-3),
    "nitrogen": (126.192, 3.3958e6, 0.0372, 28.0134e-3),
    "nbutane": (425.125, 3.796e6, 0.201, 58.1222e-3),
    "ndecane": (617.7, 2.103e6, 0.4884, 142.2817e-3),
}

EOS = {
    # name: (delta1, delta2, Omega_a, Omega_b, m(omega))
    "PR": (1 + math.sqrt(2), 1 - math.sqrt(2), 0.45723552892138218, 0.077796073903888455,
           lambda w: 0.37464 + 1.54226 * w - 0.26992 * w * w),
    "PR78": (1 + math.sqrt(2), 1 - math.sqrt(2), 0.45723552892138218, 0.077796073903888455,
             lambda w: (0.37464 + 1.54226 * w - 0.26992 * w * w) if w <= 0.491
             else 0.379642 + 1.48503 * w - 0.164423 * w * w + 0.016666 * w ** 3),
    "SRK": (1.0, 0.0, 0.42748023354034140, 0.086640349964957721,
            lambda w: 0.480 + 1.574 * w - 0.176 * w * w),
}


def pure_ab(eos, comp, T):
    """a_i, da_i/dT, d2a_i/dT2, b_i for one component."""
    d1, d2, Oa, Ob, mfun = EOS[eos]
    Tc, Pc, w, _ = C[comp]
    m = mfun(w)
    ac = Oa * R * R * Tc * Tc / Pc
    b = Ob * R * Tc / Pc
    sq = math.sqrt(T / Tc)
    s = 1 + m * (1 - sq)
    a = ac * s * s
    da = -ac * m * s / math.sqrt(T * Tc)
    d2a = ac * m * (1 + m) / (2 * T * math.sqrt(T * Tc))
    return a, da, d2a, b


def mix(eos, comps, x, T, kij=None):
    n = len(comps)
    p = [pure_ab(eos, c, T) for c in comps]
    k = lambda i, j: 0.0 if kij is None else kij[i][j]
    a = da = d2a = 0.0
    aij = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            ai, dai, d2ai, _ = p[i]
            aj, daj, d2aj, _ = p[j]
            r = math.sqrt(ai * aj)
            aij[i][j] = (1 - k(i, j)) * r
            a += x[i] * x[j] * aij[i][j]
            dr = (ai * daj + aj * dai) / (2 * r)
            da += x[i] * x[j] * (1 - k(i, j)) * dr
            d2r = (2 * dai * daj + ai * d2aj + aj * d2ai) / (2 * r) - (ai * daj + aj * dai) ** 2 / (4 * r ** 3)
            d2a += x[i] * x[j] * (1 - k(i, j)) * d2r
    b = sum(x[i] * p[i][3] for i in range(n))
    return a, da, d2a, b, aij, [q[3] for q in p]


def z_roots(eos, A, B):
    d1, d2 = EOS[eos][0], EOS[eos][1]
    u, w = d1 + d2, d1 * d2
    c2 = (u - 1) * B - 1
    c1 = A + w * B * B - u * B * (B + 1)
    c0 = -(A * B + w * B * B * (B + 1))
    # Trigonometric / Cardano solution, then Newton polish on the original polynomial.
    f = lambda z: ((z + c2) * z + c1) * z + c0
    df = lambda z: (3 * z + 2 * c2) * z + c1
    p = c1 - c2 * c2 / 3
    q = 2 * c2 ** 3 / 27 - c2 * c1 / 3 + c0
    disc = q * q / 4 + p ** 3 / 27
    if disc > 0:
        s = math.sqrt(disc)
        cbrt = lambda t: math.copysign(abs(t) ** (1 / 3), t)
        roots = [cbrt(-q / 2 + s) + cbrt(-q / 2 - s) - c2 / 3]
    else:
        r = 2 * math.sqrt(-p / 3)
        arg = max(-1.0, min(1.0, 3 * q / (p * r))) if p != 0 else 0.0
        th = math.acos(arg) / 3
        roots = [r * math.cos(th - 2 * math.pi * k / 3) - c2 / 3 for k in range(3)]
    out = []
    for z in roots:
        for _ in range(50):
            d = df(z)
            if d == 0:
                break
            dz = f(z) / d
            z -= dz
            if abs(dz) < 1e-16 * max(1.0, abs(z)):
                break
        if z > B:
            out.append(z)
    return sorted(out)


def phase(eos, comps, x, T, P, kind, kij=None):
    """kind: 'v' (largest root), 'l' (smallest root), 'g' (lowest Gibbs). Returns dict of properties."""
    d1, d2 = EOS[eos][0], EOS[eos][1]
    a, da, d2a, b, aij, bi = mix(eos, comps, x, T, kij)
    A, B = a * P / (R * T) ** 2, b * P / (R * T)
    zs = z_roots(eos, A, B)

    def props(Z):
        L = math.log((Z + d1 * B) / (Z + d2 * B)) / (d1 - d2)
        lnphi = []
        for i in range(len(comps)):
            s = 2 * sum(x[j] * aij[i][j] for j in range(len(comps)))
            lnphi.append(bi[i] / b * (Z - 1) - math.log(Z - B) - A / B * (s / a - bi[i] / b) * L)
        g = sum(x[i] * lnphi[i] for i in range(len(comps)))  # G_res/RT
        v = Z * R * T / P
        hres = R * T * (Z - 1) + (T * da - a) / b * L
        sres = R * math.log(Z - B) + da / b * L
        dPdT = R / (v - b) - da / ((v + d1 * b) * (v + d2 * b))
        dPdv = -R * T / (v - b) ** 2 + a * (2 * v + (d1 + d2) * b) / ((v + d1 * b) * (v + d2 * b)) ** 2
        cvres = T * d2a / b * L
        cpres = cvres - T * dPdT ** 2 / dPdv - R
        return dict(Z=Z, v=v, lnphi=lnphi, g=g, hres=hres, sres=sres, cvres=cvres, cpres=cpres,
                    dPdT=dPdT, dPdv=dPdv)

    cands = [props(z) for z in zs]
    if kind == "v":
        return cands[-1]
    if kind == "l":
        return cands[0]
    return min(cands, key=lambda q: q["g"])


def caloric(eos, comps, x, T, P, cp0, kind="g", kij=None):
    """Cp, Cv [J/mol/K], speed of sound [m/s], JT [K/Pa] given the ideal-gas cp0 [J/mol/K] of the mixture."""
    q = phase(eos, comps, x, T, P, kind, kij)
    M = sum(x[i] * C[c][3] for i, c in enumerate(comps))
    cp = cp0 + q["cpres"]
    cv = cp0 - R + q["cvres"]
    v = q["v"]
    w = math.sqrt(-v * v * (cp / cv) * q["dPdv"] / M)
    dvdT = -q["dPdT"] / q["dPdv"]
    mujt = (T * dvdT - v) / cp
    q.update(cp=cp, cv=cv, w=w, mujt=mujt, M=M, rho=M / v)
    return q


def rachford_rice(z, K):
    lo = 1 / (1 - max(K)) + 1e-12
    hi = 1 / (1 - min(K)) - 1e-12
    f = lambda b: sum(zi * (Ki - 1) / (1 + b * (Ki - 1)) for zi, Ki in zip(z, K))
    for _ in range(300):
        mid = 0.5 * (lo + hi)
        if f(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def flash_pt(eos, comps, z, T, P, kij=None, iters=5000):
    K = [C[c][1] / P * math.exp(5.373 * (1 + C[c][2]) * (1 - C[c][0] / T)) for c in comps]
    for _ in range(iters):
        beta = rachford_rice(z, K)
        x = [zi / (1 + beta * (Ki - 1)) for zi, Ki in zip(z, K)]
        y = [Ki * xi for Ki, xi in zip(K, x)]
        sx, sy = sum(x), sum(y)
        x, y = [v / sx for v in x], [v / sy for v in y]
        fl = phase(eos, comps, x, T, P, "l", kij)
        fv = phase(eos, comps, y, T, P, "v", kij)
        Kn = [math.exp(a - b) for a, b in zip(fl["lnphi"], fv["lnphi"])]
        err = max(abs(a / b - 1) for a, b in zip(Kn, K))
        K = Kn
        if err < 1e-14:
            break
    return beta, x, y, fl, fv


def stability_ss(eos, comps, z, T, P, start, kij=None, iters=20000):
    """Tangent plane stationary point by plain successive substitution (Michelsen 1982; THERMO-DESIGN 7.1, 7.3
    without the second-order step): ln W_i <- d_i - ln phi_i(W / sum W), d_i = ln z_i + ln phi_i(z), lowest-Gibbs
    roots, from Wilson K-values ('vapour': W = z K, 'liquid': W = z / K). Returns (W, tm, residual)."""
    f = phase(eos, comps, z, T, P, "g", kij)
    d = [math.log(zi) + lp for zi, lp in zip(z, f["lnphi"])]
    K = [C[c][1] / P * math.exp(5.373 * (1 + C[c][2]) * (1 - C[c][0] / T)) for c in comps]
    W = [zi * Ki if start == "vapour" else zi / Ki for zi, Ki in zip(z, K)]
    res = 1.0
    for _ in range(iters):
        sw = sum(W)
        q = phase(eos, comps, [w / sw for w in W], T, P, "g", kij)
        s = [math.log(w) + lp - di for w, lp, di in zip(W, q["lnphi"], d)]
        res = max(abs(v) for v in s)
        if res < 1e-15:
            break
        W = [w * math.exp(-v) for w, v in zip(W, s)]
    return W, 1.0 - sum(W), res


def dew_t(eos, comps, z, P, Tlo, Thi, kij=None):
    """Dew temperature at P by bisection on S(T) = sum(z_i / K_i) - 1 with the incipient liquid converged at each T.
    A liquid that collapses onto the vapour (trivial solution) counts as 'above the dew point'."""
    def incipient(T):
        K = [C[c][1] / P * math.exp(5.373 * (1 + C[c][2]) * (1 - C[c][0] / T)) for c in comps]
        fv = phase(eos, comps, z, T, P, "v", kij)
        S = 0.0
        x = z
        for _ in range(20000):
            xr = [zi / Ki for zi, Ki in zip(z, K)]
            S = sum(xr)
            x = [v / S for v in xr]
            fl = phase(eos, comps, x, T, P, "l", kij)
            Kn = [math.exp(a - b) for a, b in zip(fl["lnphi"], fv["lnphi"])]
            err = max(abs(math.log(a / b)) for a, b in zip(Kn, K))
            K = Kn
            if max(abs(math.log(k)) for k in K) < 1e-6:
                return -1.0, x
            if err < 1e-13:
                break
        return S - 1.0, x
    for _ in range(70):
        T = 0.5 * (Tlo + Thi)
        if incipient(T)[0] > 0:
            Tlo = T
        else:
            Thi = T
    T = 0.5 * (Tlo + Thi)
    return T, incipient(T)[1]


def psat(eos, comp, T):
    Tc, Pc, w, _ = C[comp]
    P = Pc * math.exp(5.373 * (1 + w) * (1 - Tc / T))
    for _ in range(200):
        l = phase(eos, [comp], [1.0], T, P, "l")
        v = phase(eos, [comp], [1.0], T, P, "v")
        Pn = P * math.exp(l["lnphi"][0] - v["lnphi"][0])
        if abs(Pn / P - 1) < 1e-14:
            break
        P = Pn
    return P, l, v


def main():
    cool = "--coolprop" in sys.argv
    if cool:
        import CoolProp
        import CoolProp.CoolProp as CP
        print("CoolProp", CoolProp.__version__)
    names = {"methane": "Methane", "ethane": "Ethane", "propane": "Propane", "co2": "CarbonDioxide",
             "nitrogen": "Nitrogen", "nbutane": "n-Butane"}
    pts = [("methane", 300.0, 5e6), ("methane", 200.0, 5e6), ("methane", 250.0, 10e6), ("ethane", 300.0, 3e6),
           ("propane", 350.0, 1e6), ("co2", 320.0, 10e6), ("nitrogen", 150.0, 5e6)]
    print("== pure single-phase points: Z, lnphi, Hres [J/mol], Sres [J/mol/K], Cpres, Cvres ==")
    for comp, T, P in pts:
        for eos in ("PR", "SRK"):
            q = phase(eos, [comp], [1.0], T, P, "g")
            print(f"{eos:4s} {comp:9s} T={T} P={P:.3e}  Z={q['Z']:.10f} lnphi={q['lnphi'][0]:.10f} "
                  f"Hres={q['hres']:.6f} Sres={q['sres']:.8f} Cpres={q['cpres']:.8f} Cvres={q['cvres']:.8f}")
        if cool:
            f = names[comp]
            g = lambda k: CP.PropsSI(k, "T", T, "P", P, f)
            cp0 = g("CP0MOLAR")
            print(f"   REF  Z={g('Z'):.6f} rho={g('D'):.5f} kg/m3 Hres={g('HMOLAR_RESIDUAL'):.3f} "
                  f"Sres(T,P)={g('SMOLAR_RESIDUAL') + R * math.log(g('Z')):.5f} cp0={cp0:.5f} cp={g('CPMOLAR'):.5f} "
                  f"cv={g('CVMOLAR'):.5f} w={g('A'):.4f} muJT={CP.PropsSI('d(T)/d(P)|Hmolar', 'T', T, 'P', P, f):.6e}")
            for eos in ("PR", "SRK"):
                q = caloric(eos, [comp], [1.0], T, P, cp0)
                print(f"   {eos:4s} with ref cp0: cp={q['cp']:.6f} cv={q['cv']:.6f} w={q['w']:.5f} "
                      f"muJT={q['mujt']:.8e} rho={q['rho']:.6f}")
    print("== propane saturation at 300 K ==")
    for eos in ("PR", "SRK"):
        P, l, v = psat(eos, "propane", 300.0)
        M = C["propane"][3]
        print(f"{eos}: Psat={P:.4f} Pa  ZL={l['Z']:.10f} ZV={v['Z']:.10f} rhoL={M / l['v']:.5f} rhoV={M / v['v']:.6f} "
              f"dHvap={v['hres'] - l['hres']:.4f} J/mol")
    if cool:
        print("   REF Psat=%.2f rhoL=%.4f rhoV=%.5f dHvap=%.3f" % (
            CP.PropsSI("P", "T", 300, "Q", 0, "Propane"), CP.PropsSI("D", "T", 300, "Q", 0, "Propane"),
            CP.PropsSI("D", "T", 300, "Q", 1, "Propane"),
            CP.PropsSI("HMOLAR", "T", 300, "Q", 1, "Propane") - CP.PropsSI("HMOLAR", "T", 300, "Q", 0, "Propane")))
    print("== CO2 saturation at 280 K ==")
    for eos in ("PR", "SRK"):
        P, l, v = psat(eos, "co2", 280.0)
        print(f"{eos}: Psat={P:.4f} Pa ZL={l['Z']:.10f} ZV={v['Z']:.10f}")
    if cool:
        print("   REF Psat=%.2f" % CP.PropsSI("P", "T", 280, "Q", 0, "CarbonDioxide"))

    print("== C1/C2/C3 0.80/0.15/0.05, 233.15 K, 3.0 MPa, kij = 0 ==")
    comps, z = ["methane", "ethane", "propane"], [0.80, 0.15, 0.05]
    for eos in ("PR", "SRK"):
        beta, x, y, fl, fv = flash_pt(eos, comps, z, 233.15, 3.0e6)
        print(f"{eos}: beta={beta:.10f}\n   x={[round(v, 10) for v in x]}\n   y={[round(v, 10) for v in y]}"
              f"\n   ZL={fl['Z']:.10f} ZV={fv['Z']:.10f}")
    print("== stability of the same feed (THERMO-DESIGN 7.5, V023): successive substitution to 1e-15 ==")
    for eos in ("PR", "SRK"):
        for T in (233.15, 300.0):
            f = phase(eos, comps, z, T, 3.0e6, "g")
            for start in ("vapour", "liquid"):
                W, tm, res = stability_ss(eos, comps, z, T, 3.0e6, start)
                xs = sum(W)
                trivial = sum((w / xs - zi) ** 2 for w, zi in zip(W, z)) < 1e-10
                print(f"{eos} T={T} feed Z={f['Z']:.10f} {start:6s}-like: W={[round(v, 10) for v in W]} tm={tm:.10f}"
                      f" residual={res:.1e}{' (trivial)' if trivial else ''}")
    print("== same with kij C1-C2 0.0026, C1-C3 0.0140, C2-C3 0.0011 (case-defined) ==")
    kij = [[0, 0.0026, 0.0140], [0.0026, 0, 0.0011], [0.0140, 0.0011, 0]]
    beta, x, y, fl, fv = flash_pt("PR", comps, z, 233.15, 3.0e6, kij)
    print(f"PR: beta={beta:.10f}\n   x={[round(v, 10) for v in x]}\n   y={[round(v, 10) for v in y]}")

    print("== methane/n-butane 0.5/0.5, 310.93 K, 6.895 MPa, kij = 0.0133 (case-defined): fugacity ==")
    comps2 = ["methane", "nbutane"]
    k2 = [[0, 0.0133], [0.0133, 0]]
    beta, x, y, fl, fv = flash_pt("PR", comps2, [0.5, 0.5], 310.93, 6.895e6, k2)
    print(f"PR: beta={beta:.10f} x={[round(v, 10) for v in x]} y={[round(v, 10) for v in y]}")
    print(f"   lnphiL={[round(v, 10) for v in fl['lnphi']]}\n   lnphiV={[round(v, 10) for v in fv['lnphi']]}")
    q = phase("PR", comps2, [0.5, 0.5], 400.0, 6.895e6, "g", k2)
    print(f"   single phase at 400 K: Z={q['Z']:.10f} lnphi={[round(v, 10) for v in q['lnphi']]} "
          f"Hres={q['hres']:.6f} Sres={q['sres']:.8f}")

    print("== lean natural gas N2 .01 CO2 .02 C1 .88 C2 .06 C3 .03, 313.15 K, 7.0 MPa, kij = 0 ==")
    comps3, z3 = ["nitrogen", "co2", "methane", "ethane", "propane"], [0.01, 0.02, 0.88, 0.06, 0.03]
    for eos in ("PR", "SRK"):
        q = phase(eos, comps3, z3, 313.15, 7.0e6, "g")
        M = sum(zi * C[c][3] for zi, c in zip(z3, comps3))
        print(f"{eos}: Z={q['Z']:.10f} rho={M / q['v']:.6f} kg/m3 M={M * 1e3:.6f} Hres={q['hres']:.5f} J/mol")
    print("== trace heavy end: dew temperature at 2.0 MPa, PR, kij = 0 ==")
    T0, r0 = dew_t("PR", comps3, z3, 2.0e6, 180.0, 260.0)
    print(f"lean gas: Tdew={T0:.6f} K  first-drop x={[round(v, 8) for v in r0]}")
    for ppm in (1.0, 10.0, 100.0):
        t = ppm * 1e-6
        zt = [v * (1 - t) for v in z3] + [t]
        T1, r1 = dew_t("PR", comps3 + ["ndecane"], zt, 2.0e6, 200.0, 420.0)
        print(f"lean gas + {ppm:g} ppm n-decane: Tdew={T1:.6f} K  x_C10 in first drop={r1[-1]:.8f}")
        for dT in (1.0, 5.0, 20.0):
            b = flash_pt("PR", comps3 + ["ndecane"], zt, T1 - dT, 2.0e6, iters=20000)[0]
            print(f"      {dT:g} K below: liquid fraction = {1 - b:.3e}")
    if cool:
        s = "HEOS::Nitrogen[0.01]&CarbonDioxide[0.02]&Methane[0.88]&Ethane[0.06]&Propane[0.03]"
        print("   REF (GERG-2008 mixing rules, CoolProp HEOS) Z=%.6f rho=%.4f w=%.3f" % (
            CP.PropsSI("Z", "T", 313.15, "P", 7e6, s), CP.PropsSI("D", "T", 313.15, "P", 7e6, s),
            CP.PropsSI("A", "T", 313.15, "P", 7e6, s)))
        print("== ideal-gas cp0 [J/mol/K] from the reference equations ==")
        for f, Ts in (("Methane", (200, 298.15, 500, 1000)), ("CarbonDioxide", (220, 298.15, 500, 1000)),
                      ("Nitrogen", (200, 298.15, 600, 1000)), ("Propane", (298.15, 500)), ("Water", (298.15, 500, 1000))):
            print("  ", f, [(T, round(CP.PropsSI("CP0MOLAR", "T", T, "P", 1000.0, f), 4)) for T in Ts])
        print("== water saturation (IAPWS-95 via CoolProp) ==")
        for T in (300.0, 373.15, 500.0):
            print("   T=%.2f Psat=%.3f Pa" % (T, CP.PropsSI("P", "T", T, "Q", 0, "Water")))


if __name__ == "__main__":
    main()
