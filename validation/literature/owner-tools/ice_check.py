# IAPWS ice Ih: sublimation pressure (R14-08(2011), Eq. 6) and Gibbs energy (R10-06(2009), Eq. 1, Table 2).
# Checks: (1) the releases' own verification values; (2) sublimation pressure re-derived independently from
# g_ice(T, p) = g_vapour(T, p), vapour from IAPWS-95 (CoolProp 8.0.0), compared with Eq. 6;
# (3) the ice molar volume and the Poynting factor needed for an ice fugacity.
import cmath, math
from scipy.optimize import brentq
import CoolProp.CoolProp as CP

Tt, pt, p0 = 273.16, 611.657, 101325.0
# R14-08(2011) Eq. 6: ln(p/pt) = (1/theta) sum a_i theta^b_i, theta = T/Tt, valid 50 K to 273.16 K
A = (-0.212144006e2, 0.273203819e2, -0.610598130e1)
B = (0.333333333e-2, 0.120666667e1, 0.170333333e1)


def p_subl(T):
    th = T / Tt
    return pt * math.exp(sum(a * th ** b for a, b in zip(A, B)) / th)


# R10-06(2009) Table 2 (s0 on the IAPWS-95 basis)
g0k = (-0.632020233335886e6, 0.655022213658955, -0.189369929326131e-7, 0.339746123271053e-14,
       -0.556464869058991e-21)
s0 = -0.332733756492168e4
t1 = complex(0.368017112855051e-1, 0.510878114959572e-1)
r1 = complex(0.447050716285388e2, 0.656876847463481e2)
t2 = complex(0.337315741065416, 0.335449415919309)
r2k = (complex(-0.725974574329220e2, -0.781008427112870e2), complex(-0.557107698030123e-4, 0.464578634580806e-4),
       complex(0.234801409215913e-10, -0.285651142904972e-10))
pi0 = p0 / pt


def _br(t, tau):
    return (t - tau) * cmath.log(t - tau) + (t + tau) * cmath.log(t + tau) - 2 * t * cmath.log(t) - tau * tau / t


def g_ice(T, p):
    tau, dp = T / Tt, p / pt - pi0
    g0 = sum(g * dp ** k for k, g in enumerate(g0k))
    r2 = sum(r * dp ** k for k, r in enumerate(r2k))
    return g0 - s0 * Tt * tau + Tt * (r1 * _br(t1, tau) + r2 * _br(t2, tau)).real


def v_ice(T, p):   # (dg/dp)_T, m3/kg
    tau, dp = T / Tt, p / pt - pi0
    g0p = sum(k * g * dp ** (k - 1) for k, g in enumerate(g0k) if k) / pt
    r2p = sum(k * r * dp ** (k - 1) for k, r in enumerate(r2k) if k) / pt
    return g0p + Tt * (r2p * _br(t2, tau)).real


M = 18.015268e-3   # kg/mol (IAPWS-95)
Rm = 8.314462618

if __name__ == "__main__":
    print("1. Release verification values")
    print(f"   R14 Table 3, Eq. 6 at 230 K: {p_subl(230.0)/1e6:.6e} MPa (release: 8.94735e-6)")
    for T, p, gref, vref in ((273.16, 611.657, 0.611784135, 0.109085812737e-2),
                             (273.152519, 101325.0, 0.10134274069e3, 0.109084388214e-2),
                             (100.0, 100e6, -0.222296513088e6, 0.106193389260e-2)):
        print(f"   R10 Table 6 at {T} K, {p:g} Pa: g {g_ice(T, p):.9e} (release {gref:.9e}); "
              f"v {v_ice(T, p):.12e} (release {vref:.12e})")
    print("2. Sublimation pressure from g_ice = g_vapour (IAPWS-95 via CoolProp) vs Eq. 6")
    # CoolProp's water reference is IAPWS-95's (u = s = 0 for saturated liquid at the triple point); check it:
    gL = CP.PropsSI("Gmass", "T", Tt, "Q", 0, "Water")
    print(f"   check of reference: IAPWS-95 g of liquid at Tt (CoolProp) {gL:.6f} J/kg, ice {g_ice(Tt, pt):.6f} J/kg")
    AS = CP.AbstractState("HEOS", "Water")

    def g_vap(T, p):   # IAPWS-95 vapour by (rho, T); PropsSI refuses T below the triple point
        rho = p / (Rm / M * T)
        for _ in range(50):
            AS.update(CP.DmassT_INPUTS, rho, T)
            rho *= p / AS.p()
        AS.update(CP.DmassT_INPUTS, rho, T)
        return AS.gibbsmass()
    print(f"   check of route: g_vap(Tt, pt) by (rho, T) {g_vap(Tt, pt):.6f} J/kg")
    for T in (273.0, 263.15, 253.15, 243.15, 233.15, 223.15, 200.0):
        def f(lp):
            p = math.exp(lp)
            return g_ice(T, p) - g_vap(T, p)
        ps = math.exp(brentq(f, math.log(p_subl(T) * 0.9), math.log(p_subl(T) * 1.1), xtol=1e-13))
        print(f"   {T:7.2f} K: Gibbs equality {ps:.6e} Pa, Eq. 6 {p_subl(T):.6e} Pa, diff {100*(ps/p_subl(T)-1):+.4f} %")
    print("3. Ice molar volume and Poynting factor exp(v_ice (p - psub)/RT) at 263.15 K")
    for p in (1e5, 1e6, 5e6, 10e6, 20e6):
        v = v_ice(263.15, p) * M
        print(f"   p {p/1e6:5.1f} MPa: v_ice {v*1e6:.4f} cm3/mol, Poynting {math.exp(v*(p-p_subl(263.15))/(Rm*263.15)):.5f}")
