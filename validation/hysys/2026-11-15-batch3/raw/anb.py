import csv,math
S='/tmp/claude-0/-home-user/1f1ea72c-ed9a-52bb-b861-d417a0fc7f75/scratchpad'
R7={r['HYSYS name']:r for r in csv.DictReader(open(S+'/b2/batch2-R7-components.csv'))}
def load(f): return [(float(r[1]),float(r[2])) for r in list(csv.reader(open(f)))[3:] if r and r[0].startswith('Case') and r[2]!='-32767']
B=load(S+'/r11/R11-B.csv'); T=298.15; Rg=8.314462618
names=['n-Butane','n-Heptane','n-Decane']; x=[0.3,0.4,0.3]
c=[{'Tc':float(R7[n]['Tc [C]'])+273.15,'Pc':float(R7[n]['Pc [kPa]']),'w':float(R7[n]['Acentricity']),'ws':float(R7[n]['COSTALD omega_SRK']),'Vs':float(R7[n]['COSTALD V* [m3/kgmole]']),'Vc':float(R7[n]['Vc [m3/kgmole]']),'MW':float(R7[n]['MW'])} for n in names]
MW=sum(xi*ci['MW'] for xi,ci in zip(x,c))
# HT79 mixing rules
Vm=0.25*(sum(xi*ci['Vs'] for xi,ci in zip(x,c))+3*sum(xi*ci['Vs']**(2/3) for xi,ci in zip(x,c))*sum(xi*ci['Vs']**(1/3) for xi,ci in zip(x,c)))
Tcm=sum(x[i]*x[j]*math.sqrt(c[i]['Vs']*c[i]['Tc']*c[j]['Vs']*c[j]['Tc']) for i in range(3) for j in range(3))/Vm
wm=sum(xi*ci['ws'] for xi,ci in zip(x,c))
def vsat(Tc,Vs,ws):
    Tr=T/Tc; tau=1-Tr
    VR0=1-1.52816*tau**(1/3)+1.43907*tau**(2/3)-0.81446*tau+0.190454*tau**(4/3)
    VRd=(-0.296123+0.386914*Tr-0.0427258*Tr**2-0.0480645*Tr**3)/(Tr-1.00001)
    return Vs*VR0*(1-ws*VRd)
rhos=MW/vsat(Tcm,Vm,wm)
print(f'Tcm={Tcm:.3f} V*m={Vm:.5f} wm={wm:.5f} rho_sat={rhos:.5f}')
import numpy as np
P=np.array([p for p,_ in B]); r=np.array([v for _,v in B])
def cp(P,Tc,vc,w,Ps):
    Tr=T/Tc; g=(1-0.89*math.sqrt(w))*math.exp(6.9547-76.2853*Tr+191.3060*Tr**2-203.5472*Tr**3+82.7631*Tr**4)
    beta=g*vc/(Rg*Tc); return rhos*(1+9*beta*(P-Ps))**(1/9)
Kay=lambda k: sum(xi*ci[k] for xi,ci in zip(x,c))
rules={'COSTALD (Tcm,V*m,wsrk_m)':(Tcm,Vm,wm),'Kay (Tc,Vc,w)':(Kay('Tc'),Kay('Vc'),Kay('w')),'Kay (Tc,V*,wsrk)':(Kay('Tc'),Kay('Vs'),Kay('ws')),'COSTALD Tcm,V*m + Kay w':(Tcm,Vm,Kay('w'))}
for Ps in (60,75,90):
  for name,(tc,vc,w) in rules.items():
    d=[cp(p,tc,vc,w,Ps)-v for p,v in B]
    print(f'Ps={Ps:3d} {name:28s} at100 {d[0]:+.4f} at10MPa {d[P.tolist().index(10000)]:+.4f} at50MPa {d[-1]:+.4f}  maxabs {max(map(abs,d)):.4f}')
# slope-only comparison (removes rho_sat and Ps offset): rho(P)/rho(10 MPa)
print('HYSYS ratio 50MPa/10MPa', r[-1]/r[P.tolist().index(10000)])
for name,(tc,vc,w) in rules.items():
    print(name, cp(50000,tc,vc,w,75)/cp(10000,tc,vc,w,75))
