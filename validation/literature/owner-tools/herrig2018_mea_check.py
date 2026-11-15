import math
from scipy.optimize import brentq
R=8.3144598; Tc=671.4; rc=5.39e3  # mol/m3
P=[(0.343716570e-1,1.000,4),(0.280481500e1,0.530,1),(-0.353280220e1,1.146,1),(-0.260521060,0.950,2),(0.737280990e-1,0.350,3)]
E=[(-0.923286400,1.470,1,2),(-0.152436360,2.800,3,2),(0.448379380,0.900,2,1),(-0.175175650,3.000,2,2),(-0.129363620e-1,0.830,7,1)]
G=[(0.108237190e1,1.030,1,0.71,1.82,1.04,0.84),(-0.567555230,0.760,1,1.16,1.50,1.04,0.77),(-0.388084020,0.700,3,0.733,1.74,1.04,0.60),(-0.673884460e1,1.040,3,4.08,57.0,1.37,0.59)]
def ar(d,t):
    s=sum(n*d**dd*t**tt for n,tt,dd in P)+sum(n*d**dd*t**tt*math.exp(-d**l) for n,tt,dd,l in E)
    s+=sum(n*d**dd*t**tt*math.exp(-et*(d-ep)**2-be*(t-ga)**2) for n,tt,dd,et,be,ga,ep in G); return s
def ard(d,t,h=1e-6): return (ar(d+h,t)-ar(d-h,t))/(2*h)
def p(rho,T): d=rho/rc;t=Tc/T; return rho*R*T*(1+d*ard(d,t))
def lnphi_terms(rho,T):
    d=rho/rc;t=Tc/T; Z=1+d*ard(d,t); return ar(d,t)+Z-1-math.log(Z)
def sat(T):
    # bracket liquid/vapour roots of p=ps via Maxwell (equal fugacity)
    def roots(ps):
        # vapour root
        rv=brentq(lambda r:p(r,T)-ps,1e-9,ps/(R*T)*3) if True else None
        # liquid: scan downward from high density
        rl=None; r=20000.0
        while r>rc*1.0:
            if (p(r,T)-ps)*(p(r-50,T)-ps)<=0: rl=brentq(lambda x:p(x,T)-ps,r-50,r); break
            r-=50
        return rl,rv
    def f(lnps):
        ps=math.exp(lnps); rl,rv=roots(ps); return lnphi_terms(rl,T)-lnphi_terms(rv,T)
    # initial guess from crude correlation
    lo,hi=math.log(1e-4),math.log(8e6)
    # find bracket by scanning
    xs=[lo+(hi-lo)*i/200 for i in range(201)]; prev=None
    for x in xs:
        try: v=f(x)
        except Exception: prev=None; continue
        if prev and prev[1]*v<0: return math.exp(brentq(f,prev[0],x,xtol=1e-12))
        prev=(x,v)
    raise RuntimeError
print("pc from EOS at (Tc,rhoc) [MPa]:",p(rc,Tc)/1e6)
print("p_sat(283.7 K) [kPa]:",sat(283.7)/1e3, " printed 0.015907")
Tb=brentq(lambda T:sat(T)-101325,430,460,xtol=1e-6); print("Tnbp [K]:",Tb," printed 443.564")
ps7=sat(0.7*Tc); print("p(0.7Tc) [kPa]:",ps7/1e3," omega:",-math.log10(ps7/(p(rc,Tc)))-1," printed 0.573")
import csv,sys
M=61.0831e-3; worst=0; n=0
for r in csv.reader(open(sys.argv[1])):
    if not r[0][0].isdigit(): continue
    T=float(r[0]);pp=float(r[1])*1e6;re=float(r[4])
    rho=brentq(lambda x:p(x,T)-pp,10000,25000)*M
    worst=max(worst,abs(rho-re)); n+=1
print(f"Scholz MEA rho_EOS column: {n} rows, worst |EOS here - printed| = {worst:.4f} kg/m3")
