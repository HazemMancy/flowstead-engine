# R12: which water alpha reproduces HYSYS's dH/dT at 20 MPa? PR residual enthalpy, HYSYS constants
# (Tc 647.29901 K, Pc 22120 kPa, omega 0.34400001; HYSYS_REQUESTS R12). Ideal-gas Cp from IAPWS-95's ideal part
# (CoolProp 8.0.0) as a stand-in for HYSYS's polynomial: it only shifts all candidates equally.
import math, numpy as np, CoolProp.CoolProp as CP
R=8.314462618; Tc=647.29901; Pc=22120e3; w=0.34400001; P=20e6
HY={267.00:-265845.42,272.00:-265351.89,277.00:-264850.60,277.10:-264840.49,282.00:-264800.25,287.00:-264250.53}
ENG={267.00:-265621.10,272.00:-265073.23,277.00:-264509.93,277.10:-264925.37,282.00:-264316.21,287.00:-263669.76}
def s_ab(T): return 1.0085677+0.82154*(1-math.sqrt(T/Tc))
def s_m(T,m): return 1+m*(1-math.sqrt(T/Tc))
mstd=0.37464+1.54226*w-0.26992*w*w
def hres(T,s):  # PR residual molar enthalpy, J/mol, liquid root
    ac=0.45723553*R*R*Tc*Tc/Pc; b=0.07779607*R*Tc/Pc
    h=1e-3; a=ac*s(T)**2; da=ac*(s(T+h)**2-s(T-h)**2)/(2*h)
    A=a*P/(R*T)**2; B=b*P/(R*T)
    Z=min(r.real for r in np.roots([1,-(1-B),A-3*B*B-2*B,-(A*B-B*B-B**3)]) if abs(r.imag)<1e-9 and r.real>B)
    return R*T*(Z-1)+(T*da-a)/(2*math.sqrt(2)*b)*math.log((Z+(1+math.sqrt(2))*B)/(Z+(1-math.sqrt(2))*B))
AS=CP.AbstractState("HEOS","Water")
def cp0(T):
    AS.update(CP.DmolarT_INPUTS,1e-6,T); return AS.cp0molar()
print("slopes dH/dT, kJ/kgmole/K (HYSYS | engine expected | PR1980 A,B | general m(omega) | IAPWS-95 real water):")
for t1,t2 in ((267,272),(272,277),(282,287)):
    T1,T2=t1+273.15,t2+273.15
    ig=sum(cp0(T1+(T2-T1)*(i+.5)/50) for i in range(50))/50*(T2-T1)
    ab=(ig+hres(T2,s_ab)-hres(T1,s_ab))/(T2-T1)
    gm=(ig+hres(T2,lambda T:s_m(T,mstd))-hres(T1,lambda T:s_m(T,mstd)))/(T2-T1)
    iap=(CP.PropsSI('Hmolar','T',T2,'P',P,'Water')-CP.PropsSI('Hmolar','T',T1,'P',P,'Water'))/(T2-T1)
    print(f"  {t1}-{t2} C: {(HY[t2]-HY[t1])/(t2-t1):7.2f} | {(ENG[t2]-ENG[t1])/(t2-t1):7.2f} | {ab:7.2f} | {gm:7.2f} | {iap:7.2f}")
print("HYSYS step 277.00->277.10:", round(HY[277.10]-HY[277.00],2), " 277.10->282.00:", round(HY[282.00]-HY[277.10],2))
for t in HY: print(f"  {t:6.2f} C  HYSYS - engine expected = {HY[t]-ENG[t]:+9.2f} kJ/kgmole")
