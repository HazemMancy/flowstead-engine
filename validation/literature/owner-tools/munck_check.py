# Munck, Skjold-Jorgensen, Rasmussen, Chem. Eng. Sci. 43 (1988) 2661: van der Waals-Platteeuw hydrate model.
# Transcribed from the owner's PDF (page images): Table 1 (p. 2662), Table 3 and Eqs. 4, 7, 8 (p. 2663), Eq. 9 and
# the alpha-phase rules (p. 2664), Table 6 (p. 2666). Pure gases only (methane, ethane: sI; propane: sII).
# Liquid water: hydrocarbon solubility neglected (paper p. 2664), so ln(f_w/f_w0) = 0. Gas fugacity: (a) reference
# EOS in CoolProp 8.0.0 (independent of the paper), (b) SRK (the paper's choice; CoolProp cubic backend).
# Compared with Deaton-Frost 1946 (deaton_frost_1946.csv). NOTE: Munck fitted A, B to data that include
# Deaton-Frost (Munck Table 5, refs 5-7, 25), so this is a consistency check, not independent validation.
import csv, math
from scipy.optimize import brentq
import CoolProp.CoolProp as CP

R, T0, ATM = 8.314462618, 273.15, 101325.0
# Table 1: water molecules and cavities per unit cell -> nu = cavities per water molecule
NU = {1: (2 / 46, 6 / 46), 2: (16 / 136, 8 / 136)}
# Table 3 (J/mol, cm3/mol, J/mol/K); footnote: dmu0(ice) and dCp(ice) "set to zero"
T3 = {1: dict(dmu=1264, dH_liq=-4858, dH_ice=1151, dV_liq=4.6, dV_ice=3.0, dCp_liq=39.16),
      2: dict(dmu=883, dH_liq=-5201, dH_ice=808, dV_liq=5.0, dV_ice=3.4, dCp_liq=39.16)}
# Table 6: (A_small*1e3, B_small, A_large*1e3, B_large), A in K/atm, B in K
T6 = {("methane", 1): (0.7228, 3187, 23.35, 2653), ("methane", 2): (0.2207, 3453, 100.0, 1916),
      ("ethane", 1): (0.0, 0.0, 3.039, 3861), ("ethane", 2): (0.0, 0.0, 240.0, 2967),
      ("propane", 2): (0.0, 0.0, 5.455, 4638)}
STRUCT = {"methane": 1, "ethane": 1, "propane": 2}
FL = {"methane": "Methane", "ethane": "Ethane", "propane": "Propane"}


def lhs(T, P, s, phase, dmu_ice_zero):
    c = T3[s]
    if phase == "liquid":
        dmu, dH, dCp, dV = c["dmu"], c["dH_liq"], c["dCp_liq"], c["dV_liq"]
    else:
        dmu, dH, dCp, dV = (0.0 if dmu_ice_zero else c["dmu"]), c["dH_ice"], 0.0, c["dV_ice"]
    integ = dH / R * (1 / T0 - 1 / T) + dCp / R * (math.log(T / T0) + T0 / T - 1)
    Tbar = (T + T0) / 2
    return dmu / (R * T0) - integ + dV * 1e-6 * P / (R * Tbar)


def rhs(T, f_atm, gas, s):
    a1, b1, a2, b2 = T6[(gas, s)]
    out = 0.0
    for nu, A, B in ((NU[s][0], a1, b1), (NU[s][1], a2, b2)):
        if A == 0.0:
            continue
        C = (A * 1e-3 / T) * math.exp(B / T)
        Y = C * f_atm / (1 + C * f_atm)
        out -= nu * math.log(1 - Y)
    return out


def fug(gas, T, P, backend):
    AS = CP.AbstractState(backend, FL[gas])
    AS.specify_phase(CP.iphase_gas)
    AS.update(CP.PT_INPUTS, P, T)
    return AS.fugacity(0)


def p_hyd(gas, T, phase, backend, dmu_ice_zero=False):
    s = STRUCT[gas]
    g = lambda lp: lhs(T, math.exp(lp), s, phase, dmu_ice_zero) - rhs(T, fug(gas, T, math.exp(lp), backend) / ATM, gas, s)
    return math.exp(brentq(g, math.log(2e3), math.log(3e7), xtol=1e-10))


if __name__ == "__main__":
    rows = list(csv.DictReader(open("deaton_frost_1946.csv")))
    for gas in ("methane", "ethane", "propane"):
        sel = [r for r in rows if r["system"] == gas]
        for label, backend, iz in (("reference EOS", "HEOS", False), ("SRK", "SRK", False),
                                   ("reference EOS, dmu0(ice)=0", "HEOS", True)):
            out = {"liquid": [], "ice": []}
            for r in sel:
                if gas == "propane" and "second propane" in r["note"] and r["water"] == "liquid":
                    continue
                T, Pe = float(r["T_K"]), float(r["P_kPa"]) * 1e3
                if label.endswith("=0") and r["water"] == "liquid":
                    continue
                try:
                    out[r["water"]].append(100 * (p_hyd(gas, T, r["water"], backend, iz) / Pe - 1))
                except Exception:
                    out[r["water"]].append(None)
            msg = []
            for ph, d in out.items():
                ok = [x for x in d if x is not None]
                if ok:
                    msg.append(f"{ph} n={len(ok)}/{len(d)} AAD {sum(map(abs, ok))/len(ok):.1f} % bias {sum(ok)/len(ok):+.1f} %")
            print(f"{gas:8s} {label:27s}: " + "; ".join(msg))
