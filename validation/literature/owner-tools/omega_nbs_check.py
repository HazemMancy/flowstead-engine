import math, numpy as np
import CoolProp.CoolProp as CP
mm=101.325/760
def antoine(A,B,C):  # kPa(T K)
    return lambda T: 10**(A-B/(C+T-273.15))*mm
def wagner_fit(f,Tlo,Thi,Tc,pc):
    Ts=np.linspace(Tlo,Thi,40); tr=Ts/Tc; t=1-tr
    y=np.log(np.array([f(T) for T in Ts])/pc)*tr
    X=np.vstack([t,t**1.5,t**2.5,t**5]).T
    co=np.linalg.lstsq(X,y,rcond=None)[0]
    return lambda T:(pc*math.exp((co[0]*(1-T/Tc)+co[1]*(1-T/Tc)**1.5+co[2]*(1-T/Tc)**2.5+co[3]*(1-T/Tc)**5)/(T/Tc))), co
def omega(p7,pc): return -math.log10(p7/pc)-1
def lk(Tb,Tc,pc_kpa):
    th=Tb/Tc; Pa=pc_kpa/101.325
    return (-math.log(Pa)-5.92714+6.09648/th+1.28862*math.log(th)-0.169347*th**6)/(15.2518-15.6875/th-13.4721*math.log(th)+0.43577*th**6)
def chen(Tb,Tc,pc_kpa):
    th=Tb/Tc; Pa=pc_kpa/101.325
    return 0.3*(0.2803+0.4789*th)*math.log10(Pa)/((1-th)*(0.9803-0.5211*th))-1
def tb_of(f):
    lo,hi=200,700
    for _ in range(80):
        m=(lo+hi)/2
        if f(m)<101.325: lo=m
        else: hi=m
    return lo
print("== Method validation against reference EOS (CoolProp 8.0.0), Willingham 1945 Antoine")
val=[("Cyclohexane",6.84498,1203.526,222.863,19.9,81.6),("Benzene",6.89324,1203.835,219.924,14.5,80.9),("Toluene",6.95337,1343.943,219.377,35.4,111.5)]
for name,A,B,C,tlo,thi in val:
    Tc=CP.PropsSI('Tcrit',name); pc=CP.PropsSI('pcrit',name)/1e3
    ref=omega(CP.PropsSI('P','T',0.7*Tc,'Q',0,name)/1e3,pc)
    f=antoine(A,B,C); g,_=wagner_fit(f,tlo+273.15,thi+273.15,Tc,pc)
    Tb=tb_of(f)
    print(f"{name:12s} 0.7Tc={0.7*Tc-273.15:6.1f}C range to {thi}C | ref {ref:.4f} | Wagner-constrained {omega(g(0.7*Tc),pc):.4f} | Antoine extrap {omega(f(0.7*Tc),pc):.4f} | LK {lk(Tb,Tc,pc):.4f} | Chen {chen(Tb,Tc,pc):.4f}")
print("== Q12")
for name,A,B,C,tlo,thi,Tc,pcM,hy in [("methylcyclopentane",6.86283,1186.059,226.042,15.0,72.6,532.7,3.79,0.23894),("methylcyclohexane",6.82689,1272.864,221.630,25.6,101.8,572.1,3.48,0.23296)]:
    pc=pcM*1e3; f=antoine(A,B,C); g,co=wagner_fit(f,tlo+273.15,thi+273.15,Tc,pc); Tb=tb_of(f)
    print(f"{name:18s} 0.7Tc={0.7*Tc-273.15:6.1f}C | Wagner-constrained p={g(0.7*Tc):.3f} kPa omega {omega(g(0.7*Tc),pc):.4f} | Antoine extrap {omega(f(0.7*Tc),pc):.4f} | LK {lk(Tb,Tc,pc):.4f} | Chen {chen(Tb,Tc,pc):.4f} | Tb {Tb:.2f} K | HYSYS {hy}")
# butadiene eq 4 (Scott 1945), T = t+273.16
def bd(T):
    X=125000-T**2; lp=7.2363-(1165.21+1.5875e-4*X*(10**(0.766e-10*X**2)-1))/T
    if T<243.16: lp-=2e-14*(T-243.16)**6
    return 10**lp*mm
Tc,pc=425.0,4320.0
print(f"butadiene Scott 1945 eq.4: p(Tb check 268.74 K)={bd(268.74):.3f} kPa; p(0.7*425=297.5 K)={bd(297.5):.3f} kPa; omega {omega(bd(297.5),pc):.4f}; p at Tc from eq: {bd(425.0)/1e3:.3f} MPa; Tb {tb_of(bd):.2f} K; LK {lk(tb_of(bd),Tc,pc):.4f}; Chen {chen(tb_of(bd),Tc,pc):.4f}; HYSYS 0.19494")
