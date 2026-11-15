import csv,math
S='/tmp/claude-0/-home-user/1f1ea72c-ed9a-52bb-b861-d417a0fc7f75/scratchpad'
R7={r['HYSYS name']:r for r in csv.DictReader(open(S+'/b2/batch2-R7-components.csv'))}
def load(f):
    return [(float(r[1]),float(r[2])) for r in list(csv.reader(open(f)))[3:] if r and r[0].startswith('Case') and r[2]!='-32767']
A=load(S+'/r11/R11-A.csv')
T=298.15; Rg=8.314462618
h=R7['n-Heptane']; Tc=float(h['Tc [C]'])+273.15; Pc=float(h['Pc [kPa]']); w=float(h['Acentricity']); ws=float(h['COSTALD omega_SRK']); Vs_=float(h['COSTALD V* [m3/kgmole]']); MW=float(h['MW']); Vc=float(h['Vc [m3/kgmole]'])
Tr=T/Tc; tau=1-Tr
VR0=1-1.52816*tau**(1/3)+1.43907*tau**(2/3)-0.81446*tau+0.190454*tau**(4/3)
VRd=(-0.296123+0.386914*Tr-0.0427258*Tr**2-0.0480645*Tr**3)/(Tr-1.00001)
Vsat=Vs_*VR0*(1-ws*VRd); rhos=MW/Vsat
# Ps: Lee-Kesler-ish not needed; use HYSYS Antoine? approximate with PR-free value 6.09 kPa (n-heptane 25C)
Ps=6.09
print(f'Tr={Tr:.5f} rho_sat COSTALD={rhos:.5f}')
# HYSYS extrapolated to Ps: fit quadratic in P on first 20 points
import numpy as np
P=np.array([p for p,_ in A]); r=np.array([x for _,x in A])
c=np.polyfit(P[:30],r[:30],2); print('HYSYS extrapolated to Ps:',np.polyval(c,Ps), ' at 0:',np.polyval(c,0))
# CP69
g=(1-0.89*math.sqrt(w))*math.exp(6.9547-76.2853*Tr+191.3060*Tr**2-203.5472*Tr**3+82.7631*Tr**4)
def cp(P,ww=w,vc=Vc):
    gg=(1-0.89*math.sqrt(ww))*math.exp(6.9547-76.2853*Tr+191.3060*Tr**2-203.5472*Tr**3+82.7631*Tr**4)
    beta=gg*vc/(Rg*Tc)   # 1/kPa with vc m3/kmol, R kJ/kmolK
    return rhos*(1+9*beta*(P-Ps))**(1/9)
# Thomson 1982
a,b,d,f,gg,hh,j,k=-9.070217,62.45326,-135.1102,4.79594,0.250047,1.14188,0.0861488,0.0344483
e=math.exp(f+gg*ws+hh*ws**2)
Bt=Pc*(-1+a*tau**(1/3)+b*tau**(2/3)+d*tau+e*tau**(4/3)); C=j+k*ws
def th(P): return rhos/(1-C*math.log((Bt+P)/(Bt+Ps)))
print('   P      HYSYS      CP69(w,Vc)  CP69(wsrk,V*)  Thomson82   satCOSTALD')
for p,x in A:
    if p in (100,1000,5000,10000,20000,30000,40000,50000) or p==A[-1][0]:
        print(f'{p:7.0f} {x:10.5f} {cp(p):11.5f} {cp(p,ws,Vs_):11.5f} {th(p):11.5f} {rhos:11.5f}')
