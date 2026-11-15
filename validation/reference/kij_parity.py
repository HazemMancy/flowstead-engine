#!/usr/bin/env python3
"""k_ij source plan: parity of candidate open k_ij sources against HYSYS R9 (DECISIONS D63, VALIDATION 8.7).

Not part of the engine; nothing here enters the database. HYSYS values are the parity test only (D25).

  python3 -I validation/reference/kij_parity.py [PPR78_TABLE]

PPR78_TABLE (optional): path to thermo 0.6.1's thermo/group_contribution/ppr78.py (MIT, C. Bell). It is read as
text for its group-interaction table (A_kl, B_kl in MPa); no code from it is run and no digit of it is stored here.
That table names no primary source, so its PPR78 results are UNVERIFIED (DATA_SOURCES 5.2, D48).
Chueh-Prausnitz: k_ij = 1 - [2 (Vci Vcj)^(1/6) / (Vci^(1/3) + Vcj^(1/3))]^n, evaluated with HYSYS's Vc (from the
R9 export) and with the engine database's Vc (data/components.csv).
"""
import csv, math, os, re, sys
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.chdir(ROOT)
B2 = "validation/hysys/2026-11-15-batch2/raw/"
ARGS = (B2 + "R9-kij-matrix.csv", B2 + "R9-hysys-export.txt", sys.argv[1] if len(sys.argv) > 1 else None)
R9, EXP, PPR = ARGS
rows = list(csv.reader(open(R9))); names = rows[0][1:]
K = {(r[0], n): float(v) for r in rows[1:] for n, v in zip(names, r[1:]) if v}
# HYSYS constants from the export
const = {}
lines = open(EXP).read().splitlines()
for l in lines[8:24]:
    f = l.split(','); const[f[0]] = {'tc': float(f[5]) + 273.15}
for l in lines[27:43]:
    f = l.split(','); const[f[0]].update(pc=float(f[1]) * 1e3, vc=float(f[2]), w=float(f[3]))
# PPR78 tables, read as data
tab = {'original': {}, 'extended': {}}
pat = re.compile(r'^(E?)PPR78_INTERACTIONS\[\(E?PPR78_GROUPS\["([^"]+)"\], E?PPR78_GROUPS\["([^"]+)"\]\)\] = \(([-0-9.eE+]+), ([-0-9.eE+]+)\)')
for l in (open(PPR, encoding='utf-8') if PPR else []):
    m = pat.match(l)
    if m:
        t = tab['extended' if m.group(1) else 'original']
        t[(m.group(2), m.group(3))] = (float(m.group(4)), float(m.group(5)))
def AB(t, k, l):
    if k == l: return (0.0, 0.0)
    return t.get((k, l)) or t.get((l, k))
G = {'Nitrogen': {'N2': 1}, 'CO2': {'CO2': 1}, 'H2S': {'H2S': 1}, 'H2O': {'H2O': 1}, 'Methane': {'CH4': 1},
     'Ethane': {'C2H6': 1}, 'Propane': {'CH3': 2, 'CH2': 1}, 'i-Butane': {'CH3': 3, 'CH': 1},
     'n-Butane': {'CH3': 2, 'CH2': 2}, 'i-Pentane': {'CH3': 3, 'CH': 1, 'CH2': 1}}
for n in range(5, 11):
    nm = {5: 'n-Pentane', 6: 'n-Hexane', 7: 'n-Heptane', 8: 'n-Octane', 9: 'n-Nonane', 10: 'n-Decane'}[n]
    G[nm] = {'CH3': 2, 'CH2': n - 2}
RG = 8.314462618
def pr78(c, T):
    w = c['w']; m = 0.37464 + 1.54226*w - 0.26992*w*w if w <= 0.491 else 0.379642 + 1.48503*w - 0.164423*w*w + 0.016666*w**3
    a = 0.4572355289 * RG**2 * c['tc']**2 / c['pc'] * (1 + m*(1 - math.sqrt(T/c['tc'])))**2
    b = 0.0777960739 * RG * c['tc'] / c['pc']; return a, b
def ppr78(i, j, T, ver):
    t = tab[ver]; gi, gj = G[i], G[j]
    si, sj = sum(gi.values()), sum(gj.values()); ai = {g: v/si for g, v in gi.items()}; aj = {g: v/sj for g, v in gj.items()}
    gs = set(ai) | set(aj); s = 0.0
    for k in gs:
        for l in gs:
            p = AB(t, k, l)
            if p is None: return None
            # no table given: treated as missing
            A, B = p
            if A != 0.0:
                s += (ai.get(k, 0)-aj.get(k, 0))*(ai.get(l, 0)-aj.get(l, 0))*A*(298.15/T)**(B/A-1)
    s *= -0.5e6
    (a1, b1), (a2, b2) = pr78(const[i], T), pr78(const[j], T)
    return (s - (math.sqrt(a1)/b1 - math.sqrt(a2)/b2)**2) / (2*math.sqrt(a1*a2)/(b1*b2))
def cp(i, j, n):
    v1, v2 = const[i]['vc'], const[j]['vc']
    return 1 - (2*(v1*v2)**(1/6)/(v1**(1/3)+v2**(1/3)))**n
hc = names[4:]
print("== Chueh-Prausnitz exponent n that reproduces each hydrocarbon R9 value (HYSYS Vc) ==")
ns = []
for a in range(len(hc)):
    for b in range(a+1, len(hc)):
        i, j = hc[a], hc[b]; k = K[(i, j)]
        x = 2*(const[i]['vc']*const[j]['vc'])**(1/6)/(const[i]['vc']**(1/3)+const[j]['vc']**(1/3))
        n = math.log(1-k)/math.log(x); ns.append((n, i, j))
print(f"  {len(ns)} pairs; n from {min(ns)[0]:.4f} ({min(ns)[1]}-{min(ns)[2]}) to {max(ns)[0]:.4f} ({max(ns)[1]}-{max(ns)[2]})")
nbar = sorted(n for n, _, _ in ns)[len(ns)//2]
worst = max(abs(cp(i, j, nbar)-K[(i, j)]) for _, i, j in ns)
print(f"  median n {nbar:.4f}; with n = median, worst |dk| {worst:.2e}")
for n0 in (1.0, 1.2, 3.0, 6.0):
    d = [cp(i, j, n0)-K[(i, j)] for _, i, j in ns]
    print(f"  n = {n0}: worst |dk| {max(map(abs, d)):.4f}, mean |dk| {sum(map(abs, d))/len(d):.4f}")
for ver in (('original', 'extended') if PPR else ()):
    print(f"== PPR78 {ver} (thermo 0.6.1 table, unverified) against R9, HYSYS Tc/Pc/omega ==")
    for T in (233.15, 298.15, 373.15):
        out = []; miss = []
        for a in range(len(names)):
            for b in range(a+1, len(names)):
                i, j = names[a], names[b]; k = ppr78(i, j, T, ver)
                if k is None: miss.append(f"{i}-{j}"); continue
                out.append((k-K[(i, j)], i, j, k))
        d = [abs(x[0]) for x in out]
        cls = {}
        for x in out:
            c = 'H2O' if 'H2O' in x[1:3] else ('gas' if set(x[1:3]) & {'Nitrogen','CO2','H2S'} else 'HC')
            cls.setdefault(c, []).append(abs(x[0]))
        s = "; ".join(f"{c} {len(v)} pairs mean {sum(v)/len(v):.4f} worst {max(v):.4f}" for c, v in sorted(cls.items()))
        print(f"  T {T} K: {len(out)} pairs, {len(miss)} missing groups; {s}")
        if T == 298.15:
            for x in sorted(out, key=lambda x: -abs(x[0]))[:8]:
                print(f"     {x[1]}-{x[2]}: PPR78 {x[3]:+.4f}  R9 {K[(x[1], x[2])]:+.4f}")
            if miss: print("     missing:", miss[:6], '...' if len(miss) > 6 else '')

sys.path.insert(0, 'validation/reference'); import cubic_reference as c
K9 = K
rows = {r['name']: r for r in csv.DictReader(open('data/components.csv'))}
dbn = {'Methane': 'Methane', 'Ethane': 'Ethane', 'Propane': 'Propane', 'n-Butane': 'N-butane', 'n-Hexane': 'N-hexane', 'n-Decane': 'N-decane',
       'Nitrogen': 'Nitrogen', 'CO2': 'Carbon dioxide'}
def vdb(n): return float(rows[dbn[n]]['vc_m3_per_mol'])
for n in const: c.C[n] = (const[n]['tc'], const[n]['pc'], const[n]['w'], 0.0)
def cpk(i, j): v1, v2 = vdb(i), vdb(j); return 1 - 2*(v1*v2)**(1/6)/(v1**(1/3)+v2**(1/3))
def mat(comps, f): return [[0.0 if a == b else f(comps[a], comps[b]) for b in range(len(comps))] for a in range(len(comps))]
cases = [("V024 C1/C2/C3, 233.15 K, 3 MPa (HYSYS beta 0.9458)", ['Methane', 'Ethane', 'Propane'], [0.8, 0.15, 0.05], 233.15, 3.0e6),
         ("rich gas C1..C10, 300 K, 5 MPa", ['Methane', 'Ethane', 'Propane', 'n-Butane', 'n-Hexane', 'n-Decane'], [0.70, 0.08, 0.05, 0.03, 0.04, 0.10], 300.0, 5.0e6),
         ("rich gas, 250 K, 8 MPa", ['Methane', 'Ethane', 'Propane', 'n-Butane', 'n-Hexane', 'n-Decane'], [0.70, 0.08, 0.05, 0.03, 0.04, 0.10], 250.0, 8.0e6)]

dbn.update({'i-Butane': 'Isobutane', 'i-Pentane': 'Isopentane', 'n-Pentane': 'N-pentane', 'n-Heptane': 'N-heptane',
            'n-Octane': 'N-octane', 'n-Nonane': 'N-nonane'})
print("== Chueh-Prausnitz n = 1 with the engine database's Vc against R9, 66 hydrocarbon pairs ==")
d = sorted(((cpk(i, j) - K9[(i, j)], i, j) for a, i in enumerate(hc) for j in hc[a+1:]), key=lambda x: -abs(x[0]))
print(f"  mean |dk| {sum(abs(x[0]) for x in d)/len(d):.5f}; worst " + ", ".join(f"{i}-{j} {x:+.5f}" for x, i, j in d[:3]))
for title, comps, z, T, P in cases:
    print('== flash', title, '(reference script, PR, HYSYS Tc/Pc/omega) ==')
    sets = [("R9 (HYSYS)", lambda i, j: K9[(i, j)]), ("Chueh-Prausnitz n=1, database Vc", cpk),
            ("all zero", lambda i, j: 0.0)]
    if PPR: sets.insert(2, ("PPR78 original (unverified table), k(T)", lambda i, j: ppr78(i, j, T, 'original')))
    ref = None
    for name, f in sets:
        b, x, y, fl, fv = c.flash_pt('PR', comps, z, T, P, mat(comps, f))
        if ref is None: ref = (b, y)
        print(f"  {name:42s} beta {b:.6f}  d beta {b-ref[0]:+.2e}  y_heaviest {y[-1]:.3e} ({y[-1]/ref[1][-1]-1:+.2%})")
