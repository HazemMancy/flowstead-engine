#!/usr/bin/env python3
"""Analysis of the owner's HYSYS values of 2026-11-13 (docs/VALIDATION.md section 8, docs/HYSYS_REQUESTS.md).

Not part of the engine. Uses cubic_reference.py (same folder) for Peng-Robinson residuals and CoolProp (MIT) for
ideal-gas heat capacities, to back out what HYSYS's ideal-gas enthalpy and entropy must be.

Run:  python3 hysys_basis_analysis.py [k12 k13 k23]     (optional trial kij for C1-C2, C1-C3, C2-C3; needs CoolProp)
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cubic_reference as c  # noqa: E402
import CoolProp.CoolProp as CP  # noqa: E402

R = c.R
c.C["water"] = (647.096, 22.064e6, 0.3443, 18.01528e-3)
def cpint(f,T0,T,n=2000):
    h=s=0.0
    for k in range(n):
        t=T0+(T-T0)*(k+0.5)/n
        cp=CP.PropsSI('CP0MOLAR','T',t,'P',1000.0,f)
        h+=cp*(T-T0)/n; s+=cp/t*(T-T0)/n
    return h,s
print("(a) methane 298.15 K 101.3 kPa")
q=c.phase('PR',['methane'],[1.0],298.15,101.3e3,'g')
print("  Z",q['Z'],"Hres",q['hres'],"Sres",q['sres']," -> HYSYS ideal h",-74920-q['hres'],"s(T,P)",183.5-q['sres'], " s at 1 bar", 183.5-q['sres']+R*math.log(101.3/100))
print("(b) water liquid")
q=c.phase('PR',['water'],[1.0],298.15,101.3e3,'l')
print("  Z",q['Z'],"Hres",q['hres'],"Sres",q['sres']," -> HYSYS ideal h",-286200-q['hres'],"s(T,P)",53.70-q['sres'], "rho EOS", 18.01528e-3/q['v'])
P,l,v=c.psat('PR','water',298.15); print("  PR psat water 25C",P,"dHvap",v['hres']-l['hres'])
print("(c) V024")
comps=['methane','ethane','propane']; z=[.8,.15,.05]; T=233.15; P=3.0e6
def show(tag,kij):
    b,x,y,fl,fv=c.flash_pt('PR',comps,z,T,P,kij)
    Mv=sum(a*c.C[n][3] for a,n in zip(y,comps)); Ml=sum(a*c.C[n][3] for a,n in zip(x,comps))
    print(f"  {tag}: beta={b:.5f} x={[round(a,4) for a in x]} y={[round(a,4) for a in y]} rhoV={Mv/fv['v']:.3f} rhoL_eos={Ml/fl['v']:.2f} molarV={1/fv['v']/1000:.4f} Mv={Mv*1e3:.3f} Ml={Ml*1e3:.3f}")
    return b,x,y,fl,fv
show('kij=0',None)
if len(sys.argv) > 3:
    k=[float(a) for a in sys.argv[1:4]]
    kij=[[0,k[0],k[1]],[k[0],0,k[2]],[k[1],k[2],0]]
    b,x,y,fl,fv=show('trial kij',kij)
else: kij=None
# basis analysis using HYSYS's own phase compositions
xh=[0.2852,0.3551,0.3597]; yh=[0.8295,0.1382,0.0323]
names=['Methane','Ethane','Propane']
ints=[cpint(n,298.15,T) for n in names]
print("  cp integrals 298.15->233.15 (h J/mol, s J/mol/K):",[(round(a,2),round(b,4)) for a,b in ints])
for tag,comp,kind,hh,sh in (('vapour',yh,'v',-80870.,147.9),('liquid',xh,'l',-105000.,104.6)):
    s=sum(comp); comp=[a/s for a in comp]
    q=c.phase('PR',comps,comp,T,P,kind,kij)
    hig=hh-q['hres']; 
    sig=sh-q['sres']  # ideal gas mixture entropy at T,P
    sumHf=hig-sum(a*i[0] for a,i in zip(comp,ints))
    # sum x_i s_i(298.15, 101.3kPa pure ideal) implied
    sumS=sig-sum(a*i[1] for a,i in zip(comp,ints))+R*math.log(P/101.3e3)+R*sum(a*math.log(a) for a in comp)
    print(f"  {tag}: Hres={q['hres']:.1f} Sres={q['sres']:.3f} Z={q['Z']:.5f}  sum x Hf(298)={sumHf:.0f}  sum x s_ig(298.15,101.3kPa)={sumS:.3f}  comp={[round(a,4) for a in comp]}")

# ---- water: Soave alpha against the water-specific alpha of Peng and Robinson (1980) ----
orig = c.pure_ab


def pr80(eos, comp, T):
    """alpha^0.5 = 1.0085677 + 0.82154 (1 - Tr^0.5) for Tr^0.5 < 0.85 (constants to be verified against the paper)."""
    if comp != "water":
        return orig(eos, comp, T)
    d1, d2, Oa, Ob, mf = c.EOS[eos]
    Tc, Pc, w, _ = c.C[comp]
    ac = Oa * R * R * Tc * Tc / Pc
    b = Ob * R * Tc / Pc
    sq = math.sqrt(T / Tc)
    if sq >= 0.85:
        return orig(eos, comp, T)
    A, B = 1.0085677, 0.82154
    s = A + B * (1 - sq)
    return ac * s * s, -ac * B * s / math.sqrt(T * Tc), ac * B * (A + B) / (2 * T * math.sqrt(T * Tc)), b


for tag, f in (("Soave alpha", orig), ("PR 1980 water alpha", pr80)):
    c.pure_ab = f
    print(tag)
    for T in (298.15, 373.15, 473.15):
        P, l, v = c.psat("PR", "water", T)
        print(f"  T={T}: Psat={P:.1f} (IAPWS-95 {CP.PropsSI('P', 'T', T, 'Q', 0, 'Water'):.1f})  dHvap={v['hres'] - l['hres']:.0f}")
    q = c.phase("PR", ["water"], [1.0], 298.15, 101.3e3, "l")
    print(f"  liquid 25 C 101.3 kPa: Hres={q['hres']:.1f} Sres={q['sres']:.3f} -> HYSYS-implied ideal h={-286200 - q['hres']:.0f}, "
          f"ideal s(T,P)={53.70 - q['sres']:.3f}")
c.pure_ab = orig
