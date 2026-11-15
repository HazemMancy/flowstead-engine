import math
T1=[("methane",190.551,4.5992,-6.02242,1.26652,-0.5707,-1.366,"0.011"),
("ethane",305.33,4.8714,-6.47500,1.41071,-1.1440,-1.859,"0.099"),
("propane",369.85,4.247,-6.76368,1.55481,-1.5872,-2.024,"0.152"),
("butane",425.25,3.792,-7.01763,1.67770,-1.9739,-2.172,"0.199"),
("pentane",469.80,3.375,-7.30698,1.75845,-2.1629,-2.913,"0.251"),
("hexane",507.90,3.035,-7.53998,1.83759,-2.5438,-3.163,"0.299"),
("heptane",540.15,2.735,-7.77404,1.85614,-2.8298,-3.507,"0.350"),
("octane",568.95,2.490,-8.04937,2.03865,-3.3120,-3.648,"0.397"),
("nonane",594.90,2.290,-8.32886,2.25707,-3.8257,-3.732,"0.443"),
("decane",617.65,2.105,-8.60643,2.44659,-4.2925,-3.908,"0.490"),
("undecane",638.85,1.955,-8.85076,2.60205,-4.7305,-4.081,"0.533"),
("dodecane",658.65,1.83,-9.08593,2.77846,-5.1985,-4.173,"0.573"),
("tridecane",676,1.71,-9.32959,2.89925,-5.5550,-4.470,"0.618"),
("tetradecane",693,1.61,-9.54470,3.06637,-6.0070,-4.530,"0.654"),
("pentadecane",708,1.515,-9.80239,3.29217,-6.5317,-4.584,"0.696"),
("hexadecane",722,1.435,-10.03664,3.41426,-6.8627,-4.863,"0.737"),
("heptadecane",735,1.37,-10.23600,3.54177,-7.1898,-5.000,"0.77? (illegible 3rd digit)"),
("octadecane",746,1.30,-10.47230,3.69655,-7.5779,-5.109,"0.8?? (illegible)"),
("nonadecane",758,1.23,-10.68217,3.98054,-8.3030,-4.995,"0.8?4 (illegible)"),
("eicosane",769,1.16,-10.97958,4.25588,-8.9573,-5.043,"0.891")]
def lnpr(T,Tc,a,b,c,d):
    Tr=T/Tc; t=1-Tr; return (a*t+b*t**1.5+c*t**2.5+d*t**5)/Tr
iup={"tridecane":(675,1.68),"tetradecane":(693,1.57),"hexadecane":(723,1.40),"eicosane":(768,1.07)}
for n,Tc,Pc,a,b,c,d,w in T1:
    om=-math.log10(math.exp(lnpr(0.7*Tc,Tc,a,b,c,d)))-1
    # normal boiling point check
    lo,hi=0.3*Tc,Tc
    for _ in range(100):
        m=(lo+hi)/2
        if Pc*1e3*math.exp(lnpr(m,Tc,a,b,c,d))<101.325: lo=m
        else: hi=m
    s=f"{n:12s} printed {w:28s} calc {om:.4f}  Tb {lo:.2f} K"
    if n in iup:
        Tci,Pci=iup[n]; T=0.7*Tci; p=Pc*math.exp(lnpr(T,Tc,a,b,c,d))
        s+=f" | with IUPAC Tc,Pc: p(0.7Tc)={p*1e3:.4f} kPa omega={-math.log10(p/Pci)-1:.4f}"
    print(s)
print("--- cross-checks with IUPAC Tc,Pc and Tb from the A&W equation")
for n,Tc,Pc,a,b,c,d,w in T1:
    if n not in iup: continue
    Tci,Pci=iup[n]
    lo,hi=0.3*Tc,Tc
    for _ in range(100):
        m=(lo+hi)/2
        if Pc*1e3*math.exp(lnpr(m,Tc,a,b,c,d))<101.325: lo=m
        else: hi=m
    th=lo/Tci; Pa=Pci*1e3/101.325
    lk=(-math.log(Pa)-5.92714+6.09648/th+1.28862*math.log(th)-0.169347*th**6)/(15.2518-15.6875/th-13.4721*math.log(th)+0.43577*th**6)
    ch=0.3*(0.2803+0.4789*th)*math.log10(Pa)/((1-th)*(0.9803-0.5211*th))-1
    ed=3/7*th/(1-th)*math.log10(Pa)-1
    print(f"{n:12s} Tb {lo:.2f} theta {th:.4f} LK {lk:.4f} Chen {ch:.4f} Edmister {ed:.4f}")
