#!/usr/bin/env python3
"""Build data/components.csv from open-licence sources, and check it against HYSYS and NIST.

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root:

    pip install -r data/tools/requirements.txt
    python3 -I data/tools/build_components.py

Inputs:  data/tools/component_list.csv (identity only: name, CAS, the names each source uses)
Outputs: data/components.csv           one row per component, keyed by CAS; every value with _source and _licence
         data/components.sources.json  version or date of every source used in this run
         data/components_check.md      cross-source agreement (DQ-1), physics checks (DQ-2), grades (DQ-3), and
                                       every value that differs from the HYSYS batch-1 readout or a NIST spot
                                       value by more than the stated tolerance

Verification (DECISIONS D37): every independent open source that has a value is compared with the one the table
uses, the physics checks of data/tools/dq_checks.py are applied to every compound, and each value gets a grade
(verified / single source / estimated) in its _grade column. HYSYS is not a witness for a grade: it is compared for
parity only.

Sources, in priority order (owner's instruction, 2026-11-13; docs/DATA_SOURCES.md section 8):
  1. NASA Glenn thermodynamic database (thermo.inp from github.com/nasa/cea): ideal-gas Cp, H, S, heat of
     formation, formula, molar mass when no fluid source has it.
  2. IAPWS-95 for water (critical point, molar mass), evaluated with CoolProp.
  3. CoolProp (MIT) for its fluids: molar mass, critical constants, acentric factor, normal boiling point.
  4. Wikidata (CC0) for what 1 to 3 do not have.
NIST WebBook: spot checks only (a few pages, cited in the report), never a source of the CSV.
No value is typed by hand; a value no allowed source has is left empty with the reason in its _source column.
"""
import csv
import datetime
import json
import math
import os
import re
import ssl
import subprocess
import sys
import time
import urllib.parse
import urllib.request

ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
TOOLS = os.path.join(ROOT, "data", "tools")
sys.path.insert(0, TOOLS)  # the script runs with -I, which leaves its own directory off the path
import dq_checks as dq  # noqa: E402
CACHE = os.path.join(TOOLS, ".cache")
R_NASA = None  # the gas constant the NASA coefficients were made with: derived from thermo.inp itself (nasa_gas_constant)
T298 = 298.15
USER_AGENT = "flowstead-engine-data-build/1.0 (component data check)"

NASA_REPO = "https://github.com/nasa/cea"
NASA_LIC = "US Government work (NASA TP-2002-211556), public domain in the US; distributed in nasa/cea under Apache-2.0"
COOLPROP_LIC = "MIT"
IAPWS_LIC = "IAPWS release, free to use with citation; evaluated with CoolProp (MIT)"
WIKIDATA_LIC = "CC0 1.0"

# Tolerances of the check report, with their reasons.
TOL = {
    "mw": ("rel", 1e-4, "0.01 %: different editions of the standard atomic weights"),
    "tc": ("abs", 0.1, "0.1 K"),
    "pc": ("rel", 2e-3, "0.2 %"),
    "vc": ("rel", 2e-2, "2 %: critical volumes are poorly known"),
    "omega": ("abs", 2e-3, "0.002"),
    "tb": ("abs", 0.1, "0.1 K"),
    "hf": ("abs", 100.0, "0.1 kJ/mol"),
    "s": ("abs", 0.05, "0.05 J/(mol K)"),
    "cp": ("rel", 2e-3, "0.2 %"),
}

# Tolerances of the cross-source comparison (DQ-1), with their reasons. NIST spot values use TOL above.
XTOL = {
    "mw": ("rel", 1e-4, "0.01 %: different editions of the standard atomic weights"),
    "tb": ("abs", 0.5, "0.5 K: Wikidata statements are rounded, often converted from whole degrees"),
    "cp": ("rel", 1e-2, "1 %: two independent evaluations of the ideal-gas heat capacity"),
}
CP_CROSS_T = (300.0, 500.0, 800.0)

# Disagreements the owner has ruled on (DECISIONS D58): still listed, still not graded verified, not to be
# resolved further. (compound, quantity) -> ruling.
ACCEPTED = {
    ("Isobutene", "cp"): "accepted, non-blocking (D58): 1.07 % against a 1 % limit; the limit is not widened",
    ("Methane", "hf"): "accepted (D58): NASA kept as the literature value (Gurvich/TRC lineage, D35); JANAF differs",
    ("Methane", "s"): "accepted (D58): same lineage as the heat of formation",
}


def ssl_context():
    for var in ("SSL_CERT_FILE", "REQUESTS_CA_BUNDLE", "CURL_CA_BUNDLE"):
        if os.environ.get(var) and os.path.exists(os.environ[var]):
            return ssl.create_default_context(cafile=os.environ[var])
    return ssl.create_default_context()


def http_get(url, timeout=60):
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=timeout, context=ssl_context()) as r:
        return r.read().decode("utf-8", errors="replace")


def fmt(x):
    return "" if x is None else repr(float(x))


# ---------------------------------------------------------------- NASA Glenn (thermo.inp)

def fetch_nasa():
    """Sparse, shallow clone of nasa/cea (data/ only) into the cache; returns (path to thermo.inp, version info)."""
    repo = os.path.join(CACHE, "nasa-cea")
    if not os.path.isdir(os.path.join(repo, ".git")):
        os.makedirs(CACHE, exist_ok=True)
        subprocess.run(["git", "clone", "-q", "--depth", "1", "--filter=blob:none", "--sparse", NASA_REPO, repo], check=True)
        subprocess.run(["git", "-C", repo, "sparse-checkout", "set", "data"], check=True)
    else:
        subprocess.run(["git", "-C", repo, "pull", "-q", "--ff-only"], check=True)
    rev = subprocess.run(["git", "-C", repo, "rev-parse", "HEAD"], capture_output=True, text=True, check=True).stdout.strip()
    date = subprocess.run(["git", "-C", repo, "log", "-1", "--format=%cI"], capture_output=True, text=True, check=True).stdout.strip()
    return os.path.join(repo, "data", "thermo.inp"), {"repository": NASA_REPO, "path": "data/thermo.inp", "commit": rev, "commit_date": date,
                                                      "reference": "McBride, Zehe, Gordon, NASA TP-2002-211556 (2002)", "licence": NASA_LIC}


def ffloat(s):
    return float(s.replace("D", "E").replace("d", "e"))


def parse_thermo_inp(path):
    """Gas-phase records of thermo.inp (NASA 9-coefficient format, NASA TP-2002-211556 appendix A)."""
    with open(path, encoding="ascii", errors="replace") as f:
        lines = [ln.rstrip("\r\n") for ln in f]
    start = next(i for i, ln in enumerate(lines) if ln.strip().lower() == "thermo") + 2
    species = {}
    i = start
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("END") or not ln.strip() or ln.startswith("!"):
            i += 1
            continue
        # The name is the first token (the file uses 18 columns, TP-2002-211556 allows 24; names have no spaces).
        name = ln.split()[0]
        comment = ln[len(name):].strip()
        h = lines[i + 1]
        try:
            nint = int(h[0:2])
        except ValueError:
            i += 1
            continue
        refcode = h[3:9].strip()
        elements = []
        for k in range(5):
            el = h[10 + 8 * k:12 + 8 * k].strip()
            n = float(h[12 + 8 * k:18 + 8 * k] or 0)
            if el and n:
                elements.append((el.capitalize() if len(el) == 2 else el, n))
        phase = int(h[50:52])
        mw = float(h[52:65])
        hf = float(h[65:80])
        ranges = []
        j = i + 2
        for _ in range(nint):
            t = lines[j]
            tmin, tmax = float(t[0:11]), float(t[11:22])
            ncoef = int(t[22:23])
            exps = [float(t[23 + 5 * k:28 + 5 * k]) for k in range(8)]
            c1, c2 = lines[j + 1], lines[j + 2]
            a = [ffloat(c1[16 * k:16 * k + 16]) for k in range(5)] + [ffloat(c2[0:16]), ffloat(c2[16:32])]
            b = [ffloat(c2[48:64]), ffloat(c2[64:80])]
            ranges.append({"tmin": tmin, "tmax": tmax, "ncoef": ncoef, "exponents": exps[:7], "a": a, "b": b})
            j += 3
        if name not in species and phase == 0:
            species[name] = {"comment": comment, "refcode": refcode, "elements": elements, "mw": mw, "hf": hf, "ranges": ranges}
        i = j if nint else i + 2
    return species


STD_EXP = [-2.0, -1.0, 0.0, 1.0, 2.0, 3.0, 4.0]


def nasa_range(sp, T):
    """The range containing T; outside all ranges, the nearest one and the distance outside it."""
    for r in sp["ranges"]:
        if r["tmin"] <= T <= r["tmax"]:
            return r, 0.0
    r = min(sp["ranges"], key=lambda r: min(abs(T - r["tmin"]), abs(T - r["tmax"])))
    return r, min(abs(T - r["tmin"]), abs(T - r["tmax"]))


def nasa_cp(sp, T):
    r, _ = nasa_range(sp, T)
    return R_NASA * sum(ai * T ** e for ai, e in zip(r["a"], r["exponents"]))


def nasa_s(sp, T):
    """Absolute ideal-gas entropy at T and 1 bar (NASA TP-2002-211556 eq. 4), standard exponents only."""
    r, out = nasa_range(sp, T)
    a, b = r["a"], r["b"]
    s = (-a[0] / (2 * T * T) - a[1] / T + a[2] * math.log(T) + a[3] * T + a[4] * T * T / 2
         + a[5] * T ** 3 / 3 + a[6] * T ** 4 / 4 + b[1])
    return R_NASA * s, out


def nasa_h(sp, T):
    r, out = nasa_range(sp, T)
    a, b = r["a"], r["b"]
    h = (-a[0] / (T * T) + a[1] * math.log(T) / T + a[2] + a[3] * T / 2 + a[4] * T * T / 3
         + a[5] * T ** 3 / 4 + a[6] * T ** 4 / 5 + b[0] / T)
    return R_NASA * T * h, out


def nasa_gas_constant(species):
    """The coefficients are dimensionless (cp/R, H/RT, S/R); the record headers give the heat of formation in J/mol.
    R = Hf / (H/RT at 298.15 K x 298.15 K) for every gas with a non-zero heat of formation and standard exponents
    whose first range starts at or below 300 K; the median is used and the spread reported. Nothing typed in."""
    global R_NASA
    R_NASA = 1.0
    vals = []
    for sp in species.values():
        if sp["ranges"] and abs(sp["hf"]) > 1e4 and all(r["exponents"] == STD_EXP and r["ncoef"] == 7 for r in sp["ranges"]) \
                and sp["ranges"][0]["tmin"] <= 300.0:
            h, _ = nasa_h(sp, T298)
            if h:
                vals.append(sp["hf"] / h)
    vals.sort()
    R_NASA = vals[len(vals) // 2]
    inner = vals[len(vals) // 10: len(vals) - len(vals) // 10]
    return {"value": R_NASA, "records": len(vals), "central_80_percent_range": [inner[0], inner[-1]]}


def formula_of(sp):
    order = sorted(sp["elements"], key=lambda e: (e[0] != "C", e[0] != "H", e[0]))  # Hill order
    return "".join(el + ("" if n == 1 else str(int(n)) if n == int(n) else str(n)) for el, n in order)


# ---------------------------------------------------------------- CoolProp / IAPWS-95

# Owner's ruling of 2026-11-15 (DECISIONS D58): for these CoolProp fluids the acentric factor CoolProp stores is
# not used; the table takes the definition (Pitzer), -log10(Psat(0.7 Tc) / Pc) - 1, with the vapour pressure of
# the same reference equation. Fluid -> why.
OMEGA_FROM_DEFINITION = {
    "PropyleneGlycol": "CoolProp 8.0.0 stores 0.32684 for this fluid, R134a's acentric factor; Lee-Kesler from its Tb, "
                       "Tc, Pc gives 0.7152",
}


def coolprop_values(fluid):
    import CoolProp.CoolProp as CP
    out = {"mw": CP.PropsSI("M", fluid) * 1e3, "tc": CP.PropsSI("Tcrit", fluid), "pc": CP.PropsSI("pcrit", fluid),
           "vc": 1.0 / CP.PropsSI("rhomolar_critical", fluid), "omega": CP.PropsSI("acentric", fluid),
           "cas": CP.get_fluid_param_string(fluid, "CAS"), "eos": CP.get_BibTeXKey(fluid, "EOS"),
           "formula": CP.get_fluid_param_string(fluid, "formula")}
    ptrip = CP.PropsSI("ptriple", fluid)
    out["tm"] = CP.PropsSI("Ttriple", fluid)
    if ptrip >= 101325.0:
        out["tb"] = None
        out["tb_reason"] = f"none: no normal boiling point, the triple-point pressure {ptrip / 1e3:.1f} kPa is above 101.325 kPa (sublimes)"
    else:
        out["tb"] = CP.PropsSI("T", "P", 101325.0, "Q", 0, fluid)
    if fluid in OMEGA_FROM_DEFINITION:
        stored = out["omega"]
        out["omega"] = -math.log10(CP.PropsSI("P", "T", 0.7 * out["tc"], "Q", 0, fluid) / out["pc"]) - 1.0
        out["omega_note"] = (f"acentric factor from its definition with the vapour pressure of EOS {out['eos']} at 0.7 Tc "
                             f"(D58; {OMEGA_FROM_DEFINITION[fluid]}; stored value {stored:.5f} not used)")
    return out


def coolprop_cp0(fluid):
    """CoolProp's ideal-gas Helmholtz terms as cp0/R = c0 + sum c T^e + sum v (u/T)^2 e^(u/T)/(e^(u/T)-1)^2 (form "sum").
    Conversion of each term (alpha0 in tau = Tr/T): a ln(tau) -> cv0/R += a; n ln(1 - exp(-t tau)) -> Planck-Einstein
    with u = t Tr; n tau^t -> cv0/R += -n t (t - 1) Tr^t T^-t; CP0PolyT -> cp0/R terms as given. cp0/R = cv0/R + 1.
    The result is checked against CoolProp's cp0 at 12 temperatures; returns (dict, max relative error) or None."""
    import CoolProp.CoolProp as CP
    j = json.loads(CP.get_fluid_param_string(fluid, "JSON"))
    e = (j[0] if isinstance(j, list) else j)["EOS"][0]
    tr = float(e["STATES"]["reducing"]["T"])
    c0, power, planck = 1.0, [], []
    for term in e["alpha0"]:
        kind = term["type"]
        if kind in ("IdealGasHelmholtzLead", "IdealGasHelmholtzEnthalpyEntropyOffset"):
            continue
        if kind == "IdealGasHelmholtzLogTau":
            c0 += float(term["a"])
        elif kind == "IdealGasHelmholtzPlanckEinstein":
            planck += [(float(n), float(t) * tr) for n, t in zip(term["n"], term["t"])]
        elif kind == "IdealGasHelmholtzPlanckEinsteinFunctionT":
            planck += [(float(n), float(v)) for n, v in zip(term["n"], term["v"])]
        elif kind == "IdealGasHelmholtzPower":
            for n, t in zip(term["n"], term["t"]):
                n, t = float(n), float(t)
                if t in (0.0, 1.0):
                    continue  # no heat-capacity contribution
                power.append((-n * t * (t - 1.0) * tr ** t, -t))
        elif kind == "IdealGasHelmholtzCP0PolyT":
            power += [(float(c), float(t)) for c, t in zip(term["c"], term["t"])]  # cp0/R terms (checked below)
        else:
            return None, f"CoolProp term {kind} not converted"
    rgas = float(e["gas_constant"])
    tmin, tmax = CP.PropsSI("Tmin", fluid), CP.PropsSI("Tmax", fluid)
    def cp(T):
        v = c0 + sum(c * T ** x for c, x in power)
        for n, u in planck:
            x = u / T
            v += n * x * x * math.exp(x) / (math.exp(x) - 1.0) ** 2
        return rgas * v
    worst = 0.0
    for k in range(12):
        T = tmin + (tmax - tmin) * k / 11
        ref = CP.PropsSI("CP0MOLAR", "T", T, "Dmolar", 1e-10, fluid)
        worst = max(worst, abs(cp(T) / ref - 1.0))
    return {"form": "sum", "r": rgas, "c0": c0, "power": power, "planck": planck, "tmin": tmin, "tmax": tmax}, worst


# ---------------------------------------------------------------- Wikidata (CC0)

WIKIDATA_LABELS = {"tc": "critical temperature", "pc": "critical pressure", "tb": "boiling point"}


def wikidata_batch(cas_list, label):
    """All statements of one property (found by its English label, so no property id is typed in) for a list of
    CAS numbers, normalised to SI by Wikidata. Returns cas -> (sorted distinct values, first item URI)."""
    values = " ".join(f'"{c}"' for c in cas_list)
    q = f"""SELECT ?cas ?item ?v WHERE {{
  VALUES ?cas {{ {values} }}
  ?prop rdfs:label "{label}"@en ; wikibase:claim ?claim ; wikibase:statementValueNormalized ?norm .
  ?item wdt:P231 ?cas ; ?claim ?st . ?st ?norm ?node . ?node wikibase:quantityAmount ?v .
}}"""
    url = "https://query.wikidata.org/sparql?" + urllib.parse.urlencode({"query": q, "format": "json"})
    data = json.loads(http_get(url, timeout=120))
    out = {}
    for b in data["results"]["bindings"]:
        vals, item = out.setdefault(b["cas"]["value"], (set(), b["item"]["value"]))
        vals.add(float(b["v"]["value"]))
    time.sleep(1.0)
    return {cas: (sorted(vals), item) for cas, (vals, item) in out.items()}


# Temperature units of Wikidata statements, by the unit item's English label: (factor, offset) to kelvin. Both
# conversions are exact definitions. Wikidata's own normalisation covers multiplicative units only, so a boiling
# point stated in degrees Celsius or Fahrenheit has no normalised value and is converted here.
TEMPERATURE_UNITS = {"kelvin": (1.0, 0.0), "degree Celsius": (1.0, 273.15), "degree Fahrenheit": (1.0 / 1.8, 273.15 - 32.0 / 1.8)}


def wikidata_boiling_points(cas_list):
    """Every 'boiling point' statement of the items with these CAS numbers, in kelvin, whatever unit it was stated
    in. Witnesses only (DQ-1): statements may be at other pressures, so the caller takes the nearest.
    Returns cas -> (sorted distinct values in K, first item URI)."""
    values = " ".join(f'"{c}"' for c in cas_list)
    q = f"""SELECT ?cas ?item ?v ?unit WHERE {{
  VALUES ?cas {{ {values} }}
  ?prop rdfs:label "boiling point"@en ; wikibase:claim ?claim ; wikibase:statementValue ?psv .
  ?item wdt:P231 ?cas ; ?claim ?st . ?st ?psv ?node .
  ?node wikibase:quantityAmount ?v ; wikibase:quantityUnit ?u . ?u rdfs:label ?unit . FILTER(LANG(?unit) = "en")
}}"""
    url = "https://query.wikidata.org/sparql?" + urllib.parse.urlencode({"query": q, "format": "json"})
    data = json.loads(http_get(url, timeout=120))
    out = {}
    for b in data["results"]["bindings"]:
        conv = TEMPERATURE_UNITS.get(b["unit"]["value"])
        if conv is None:
            continue
        vals, item = out.setdefault(b["cas"]["value"], (set(), b["item"]["value"]))
        vals.add(round(float(b["v"]["value"]) * conv[0] + conv[1], 6))
    time.sleep(1.0)
    return {cas: (sorted(vals), item) for cas, (vals, item) in out.items()}


def wikidata_identity(cas_list):
    """The items that carry each CAS number (found through the property labelled 'CAS Registry Number'), with their
    English labels and aliases: cas -> [(item URI, label, [aliases])]."""
    values = " ".join(f'"{c}"' for c in cas_list)
    q = f"""SELECT ?cas ?item ?label ?alt WHERE {{
  VALUES ?cas {{ {values} }}
  ?prop rdfs:label "CAS Registry Number"@en ; wikibase:directClaim ?direct .
  ?item ?direct ?cas ; rdfs:label ?label . FILTER(LANG(?label) = "en")
  OPTIONAL {{ ?item skos:altLabel ?alt . FILTER(LANG(?alt) = "en") }}
}}"""
    url = "https://query.wikidata.org/sparql?" + urllib.parse.urlencode({"query": q, "format": "json"})
    data = json.loads(http_get(url, timeout=120))
    items = {}
    for b in data["results"]["bindings"]:
        e = items.setdefault((b["cas"]["value"], b["item"]["value"]), [b["label"]["value"], set()])
        if "alt" in b:
            e[1].add(b["alt"]["value"])
    out = {}
    for (cas, item), (label, alts) in sorted(items.items()):
        out.setdefault(cas, []).append((item, label, sorted(alts)))
    time.sleep(1.0)
    return out


def name_key(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def identity_matches(name, aliases, entries):
    """True when the compound's name or one of its aliases is the label or an alias of a Wikidata item with its CAS
    number (letters and digits only, case ignored; 'N-butane' also as 'butane')."""
    ours = {name_key(x) for x in [name] + aliases if x}
    if name.lower().startswith("n-"):
        ours.add(name_key(name[2:]))
    theirs = {name_key(x) for _, label, alts in entries for x in [label] + alts}
    return bool(ours & theirs)


# ---------------------------------------------------------------- NIST WebBook spot checks

def nist_rows(cas, mask):
    os.makedirs(os.path.join(CACHE, "nist"), exist_ok=True)
    cid = "C" + cas.replace("-", "")
    url = f"https://webbook.nist.gov/cgi/cbook.cgi?ID={cid}&Mask={mask}&Units=SI"
    path = os.path.join(CACHE, "nist", f"{cid}-{mask}.html")
    if not os.path.exists(path):
        text = http_get(url)
        with open(path, "w", encoding="utf-8") as f:
            f.write(text)
        time.sleep(1.0)
    with open(path, encoding="utf-8") as f:
        s = f.read()
    rows = []
    import html as h
    for r in re.findall(r"<tr[^>]*>(.*?)</tr>", s, flags=re.S):
        cells = [re.sub(r"\s+", " ", h.unescape(re.sub(r"<[^>]+>", "", c))).strip()
                 for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", r, flags=re.S)]
        if len(cells) >= 5:
            rows.append(cells)
    return url, rows


def nist_value(cells):
    m = re.match(r"^\s*(-?[\d.]+)\s*(?:±\s*([\d.]+))?", cells[1])
    if not m:
        return None, None
    return float(m.group(1)), float(m.group(2)) if m.group(2) else 0.0


def nist_spot(cas):
    """Preferred NIST values: AVG rows for Tc, Pc, Tboil; Chase 1998 (JANAF) review rows for gas-phase
    formation enthalpy and 1-bar entropy. Returns key -> (value SI, uncertainty SI, url, reference)."""
    out = {}
    url4, rows = nist_rows(cas, 4)
    conv = {"K": 1.0, "bar": 1e5, "l/mol": 1e-3}
    for key, qty in (("tb", "Tboil"), ("tc", "Tc"), ("pc", "Pc")):
        for c in rows:
            if c[0] == qty and c[3] == "AVG" and c[2] in conv:
                v, u = nist_value(c)
                if v is not None:
                    out[key] = (v * conv[c[2]], u * conv[c[2]], url4, f"NIST WebBook phase-change data, {qty}: {c[5]}")
                break
    vcs = [(nist_value(c), c) for c in rows if c[0] == "Vc" and c[2] == "l/mol"]
    if vcs:
        out["vc_all"] = [(v * 1e-3, c[4], url4) for (v, _), c in vcs if v is not None]
    url1, rows1 = nist_rows(cas, 1)
    for key, qty, f in (("hf", "ΔfH°gas", 1e3), ("s", "S°gas,1 bar", 1.0)):
        for c in rows1:
            if c[0] == qty and "Chase" in c[4]:
                v, u = nist_value(c)
                if v is not None:
                    out[key] = (v * f, u * f, url1, f"NIST WebBook gas-phase thermochemistry, {qty}: {c[4]} ({c[3]})")
                break
    return out


# ---------------------------------------------------------------- HYSYS batch-1 readout

def hysys_values():
    path = os.path.join(ROOT, "validation", "hysys", "2026-11-13-batch1", "points.csv")
    rows = list(csv.DictReader(open(path, encoding="utf-8")))
    want = {"Molecular weight": ("mw", 1.0, 0.0), "Critical temperature": ("tc", 1.0, 273.15),
            "Critical pressure": ("pc", 1e3, 0.0), "Critical volume": ("vc", 1e-3, 0.0), "Acentricity": ("omega", 1.0, 0.0),
            "Normal boiling point": ("tb", 1.0, 273.15), "Heat of formation (25 C)": ("hf", 1.0, 0.0)}
    out = {}
    for r in rows:
        if r["Request"] in ("R1", "R6") and r["Property"] in want and r["File"] == "batch1-filled.csv":
            key, f, off = want[r["Property"]]
            try:
                out.setdefault(r["Component"], {})[key] = (float(r["HYSYS value"]) * f + off, f"batch1-filled.csv row {r['Row']}")
            except ValueError:
                pass
    cp = {}
    for r in rows:
        if r["Request"] == "R3" and r["Property"] == "Molar Heat Capacity" and r["File"].endswith("sweep.csv"):
            cp.setdefault(r["Component"].lower(), []).append((float(r["T [C]"]) + 273.15, float(r["HYSYS value"]), r["File"]))
    return out, cp


# ---------------------------------------------------------------- build

def atomic_weights(nasa):
    """Atomic weights (kg/kmol) as the NASA file itself uses them: the header molecular weight of each monatomic
    gas named by its element symbol. Nothing typed in; the edition is whatever thermo.inp was built with."""
    out = {}
    for name, sp in nasa.items():
        if len(sp["elements"]) == 1 and sp["elements"][0][1] == 1 and sp["elements"][0][0] == name:
            out[name] = sp["mw"]
    return out


VALUE_COLS = [("mw", "mw_kg_per_kmol"), ("tc", "tc_K"), ("pc", "pc_Pa"), ("vc", "vc_m3_per_mol"), ("omega", "omega"), ("tb", "tb_K"),
              ("tm", "tm_K"), ("hf", "hf_ig_298_J_per_mol"), ("s", "s_ig_298_1bar_J_per_mol_K"), ("cp", "cp_coefficients")]
UNITS = {"mw": "kg/kmol", "tc": "K", "pc": "Pa", "vc": "m3/mol", "omega": "-", "tb": "K", "tm": "K", "hf": "J/mol", "s": "J/(mol K)", "cp": "J/(mol K)"}
PROPERTY_NAMES = {"mw": "Molar mass", "tc": "Critical temperature", "pc": "Critical pressure", "vc": "Critical volume",
                  "omega": "Acentric factor", "tb": "Normal boiling point", "tm": "Triple point", "hf": "Ideal-gas heat of formation, 298.15 K",
                  "s": "Ideal-gas entropy, 298.15 K, 1 bar", "cp": "Ideal-gas heat capacity"}
# Which physics checks involve which value (a failed check withholds 'verified' from each of them).
CHECK_TOUCHES = {"molar_mass": ("mw",), "omega_definition": ("omega",), "omega": ("omega", "tb", "tc", "pc"), "zc": ("tc", "pc", "vc"), "h298": ("hf", "cp"),
                 "cp_shape": ("cp",)}
CHECK_ORDER = ["molar_mass", "omega_definition", "omega", "zc", "h298", "cp_shape"]


def main():
    started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    comps = list(csv.DictReader(open(os.path.join(TOOLS, "component_list.csv"), encoding="utf-8")))
    thermo_path, nasa_info = fetch_nasa()
    nasa = parse_thermo_inp(thermo_path)
    nasa_info["gas_constant_implied"] = nasa_gas_constant(nasa)
    weights = atomic_weights(nasa)
    nasa_info["atomic_weights_from_monatomic_gases"] = dict(sorted(weights.items()))
    import CoolProp
    import CoolProp.CoolProp as CP
    manifest = {"run": started, "script": "data/tools/build_components.py",
                "sources": {"nasa": nasa_info,
                            "coolprop": {"package": "CoolProp", "version": CoolProp.__version__, "licence": COOLPROP_LIC},
                            "iapws": {"release": "IAPWS R6-95(2018)", "evaluated_with": f"CoolProp {CoolProp.__version__}", "licence": IAPWS_LIC},
                            "wikidata": {"endpoint": "https://query.wikidata.org/sparql", "licence": WIKIDATA_LIC, "status": "not used yet"},
                            "nist_spot": {"site": "https://webbook.nist.gov", "use": "spot checks only", "pages": []}}}
    # Self-check of the NASA reader: H(298.15) from the coefficients must equal the header's heat of formation.
    selfcheck = []

    cols = ["name", "formula", "cas", "mw_kg_per_kmol", "tc_K", "pc_Pa", "vc_m3_per_mol", "omega", "tb_K", "tm_K",
            "hf_ig_298_J_per_mol", "s_ig_298_1bar_J_per_mol_K", "cp_form", "cp_range_K", "cp_gas_constant_J_per_mol_K", "cp_coefficients"]
    graded = {col for _, col in VALUE_COLS}
    header = ["name"] + [x for c in cols[1:] for x in ((c, c + "_source", c + "_licence") + ((c + "_grade",) if c in graded else ()))]
    out_rows, picked = [], {}

    # Wikidata, a few queries for the whole list. The values the table takes from Wikidata are the normalised ones,
    # as before; every boiling-point statement is fetched as well (DQ-1), as a witness for CoolProp's.
    wikidata_error, wd_all, wd_tb, wd_identity = None, {}, {}, {}
    all_cas = [c["cas"] for c in comps]
    try:
        for key, label in WIKIDATA_LABELS.items():
            wd_all[key] = wikidata_batch(all_cas, label)
        wd_tb = wikidata_boiling_points(all_cas)
        wd_identity = wikidata_identity(all_cas)
        manifest["sources"]["wikidata"]["status"] = "used"
    except Exception as e:  # network refusal is reported, not hidden
        wikidata_error = f"{type(e).__name__}: {e}"

    for c in comps:
        name, cas = c["name"], c["cas"]
        row = {"name": name}
        sp = nasa.get(c["nasa_species"]) if c["nasa_species"] else None
        cpv = coolprop_values(c["coolprop_fluid"]) if c["coolprop_fluid"] else None
        if cpv and cpv["cas"] != cas:
            sys.exit(f"{name}: CAS in component_list.csv ({cas}) differs from CoolProp's ({cpv['cas']})")
        is_water = c["coolprop_fluid"] == "Water"
        nasa_src = f"NASA Glenn thermo.inp ({nasa_info['commit'][:7]}), species {c['nasa_species']}: {sp['comment']}" if sp else ""

        def put(col, value, source, licence):
            row[col] = fmt(value) if isinstance(value, float) else (value if value is not None else "")
            row[col + "_source"] = source
            row[col + "_licence"] = licence if value is not None else ""

        put("cas", cas, f"data/tools/component_list.csv (identity key; {c['cas_origin']})", "n/a")
        if sp:
            put("formula", formula_of(sp), nasa_src, NASA_LIC)
        elif cpv:
            put("formula", re.sub(r"_\{(\d+)\}", lambda m: "" if m.group(1) == "1" else m.group(1), cpv["formula"]),
                f"CoolProp {CoolProp.__version__}, fluid {c['coolprop_fluid']}", COOLPROP_LIC)
        else:
            put("formula", None, "none: not in NASA thermo.inp or CoolProp", "")
        # Fluid properties: IAPWS (water) > CoolProp > Wikidata.
        wd = {}
        if not cpv:
            for key in WIKIDATA_LABELS:
                if cas in wd_all.get(key, {}):
                    vals, item = wd_all[key][cas]
                    wd[key] = (vals[len(vals) // 2], item, len(vals))
        for col, key in (("mw_kg_per_kmol", "mw"), ("tc_K", "tc"), ("pc_Pa", "pc"), ("vc_m3_per_mol", "vc"), ("omega", "omega"), ("tb_K", "tb"), ("tm_K", "tm")):
            if cpv and cpv.get(key) is not None:
                if is_water:
                    put(col, float(cpv[key]), f"IAPWS R6-95(2018) (Wagner and Pruss 2002), via CoolProp {CoolProp.__version__}", IAPWS_LIC)
                else:
                    src = f"CoolProp {CoolProp.__version__}, fluid {c['coolprop_fluid']} (EOS {cpv['eos']})"
                    if key == "omega" and "omega_note" in cpv:
                        src += f"; {cpv['omega_note']}"
                    put(col, float(cpv[key]), src, COOLPROP_LIC)
            elif cpv and key == "tb":
                put(col, None, cpv["tb_reason"], "")
            elif key == "mw" and sp:
                put(col, sp["mw"], nasa_src + " (header molecular weight)", NASA_LIC)
            elif key in wd:
                v, item, n = wd[key]
                put(col, v, f"Wikidata {item}, '{WIKIDATA_LABELS[key]}' (median of {n} statements, normalised to SI)", WIKIDATA_LIC)
            else:
                if key in ("vc", "omega", "tm"):
                    why = "none: not in CoolProp; Wikidata is not used for this property; needs an open-access paper"
                elif wikidata_error:
                    why = f"not fetched: Wikidata not reachable ({wikidata_error.split(':')[0]})"
                else:
                    why = "none: not in CoolProp or Wikidata"
                put(col, None, why, "")
        # Ideal gas: NASA.
        if sp and all(r["exponents"] == STD_EXP and r["ncoef"] == 7 for r in sp["ranges"]):
            put("hf_ig_298_J_per_mol", sp["hf"], nasa_src + " (header heat of formation at 298.15 K)", NASA_LIC)
            s, out = nasa_s(sp, T298)
            note = "" if out == 0 else f"; evaluated {out:.2f} K outside the fitted range"
            put("s_ig_298_1bar_J_per_mol_K", s, nasa_src + " (entropy from coefficients at 298.15 K, 1 bar" + note + ")", NASA_LIC)
            put("cp_form", "nasa9", nasa_src, NASA_LIC)
            put("cp_range_K", ";".join(f"{r['tmin']:g}-{r['tmax']:g}" for r in sp["ranges"]), nasa_src, NASA_LIC)
            put("cp_gas_constant_J_per_mol_K", R_NASA, nasa_src + " (gas constant implied by the file, see components.sources.json)", NASA_LIC)
            put("cp_coefficients", json.dumps([{"tmin": r["tmin"], "tmax": r["tmax"], "a": r["a"], "b": r["b"]} for r in sp["ranges"]]), nasa_src, NASA_LIC)
            h298, _ = nasa_h(sp, T298)
            selfcheck.append((name, h298, sp["hf"]))
        else:
            for col in ("hf_ig_298_J_per_mol", "s_ig_298_1bar_J_per_mol_K"):
                put(col, None, "none: not in NASA thermo.inp", "")
            conv, err = coolprop_cp0(c["coolprop_fluid"]) if c["coolprop_fluid"] else (None, "not in NASA thermo.inp or CoolProp")
            if conv and err <= 1e-9:
                src = f"CoolProp {CoolProp.__version__}, fluid {c['coolprop_fluid']}: ideal-gas part of EOS {cpv['eos']}, converted (max deviation from CoolProp cp0 {err:.1e})"
                lic = IAPWS_LIC if is_water else COOLPROP_LIC
                put("cp_form", "sum", src, lic)
                put("cp_range_K", f"{conv['tmin']:g}-{conv['tmax']:g}", src + "; range of the equation of state", lic)
                put("cp_gas_constant_J_per_mol_K", conv["r"], src, lic)
                put("cp_coefficients", json.dumps({"c0": conv["c0"], "power": conv["power"], "planck": conv["planck"]}), src, lic)
            else:
                why = err if isinstance(err, str) else f"conversion check failed ({err:.1e})"
                for col in ("cp_form", "cp_range_K", "cp_gas_constant_J_per_mol_K", "cp_coefficients"):
                    put(col, None, f"none: {why}", "")
        out_rows.append(row)
        picked[name] = (c, row, sp, cpv)

    # ------------------------------------------------------------ checks against HYSYS (parity) and NIST (spot)
    hys, hys_cp = hysys_values()
    colkey = {k: col for k, col in VALUE_COLS if k != "cp"}
    flags, checked = [], {"HYSYS": 0, "NIST": 0}
    # DQ-1: witnesses[name][key] = [(witness, our value, witness value, difference, limit, agrees, where)]
    witnesses = {name: {} for name in picked}

    def exceeds(key, ours, ref, unc=0.0, table=TOL):
        kind, tol, _ = table[key]
        lim = max(tol * abs(ref) if kind == "rel" else tol, unc)
        return abs(ours - ref) > lim, lim

    def witness(name, key, who, ours, ref, lim, bad, where):
        witnesses[name].setdefault(key, []).append((who, ours, ref, ours - ref, lim, not bad, where))

    for name, (c, row, sp, cpv) in picked.items():
        hv = hys.get(c["hysys_name"], {}) if c["hysys_name"] else {}
        for key, (ref, where) in sorted(hv.items()):
            if not row.get(colkey[key]):
                continue
            ours = float(row[colkey[key]])
            checked["HYSYS"] += 1
            bad, lim = exceeds(key, ours, ref)
            if bad:
                flags.append(("HYSYS V15 batch 1", name, key, ours, ref, ours - ref, lim, row[colkey[key] + "_source"], where))
        cps = (hys_cp.get(c["hysys_name"].lower()) or hys_cp.get(name.lower())) if c["hysys_name"] else None
        if cps and sp:
            worst = max(cps, key=lambda p: abs(nasa_cp(sp, p[0]) / p[1] - 1))
            checked["HYSYS"] += len(cps)
            ours = nasa_cp(sp, worst[0])
            bad, lim = exceeds("cp", ours, worst[1])
            if bad:
                flags.append(("HYSYS V15 batch 1", name, f"cp at {worst[0] - 273.15:g} C (worst of {len(cps)} points, 1 kPa)", ours, worst[1],
                              ours - worst[1], lim, "NASA cp_coefficients", worst[2]))
        if c["nist_spot"] == "yes":
            spot = nist_spot(c["cas"])
            for key in ("tc", "pc", "tb", "hf", "s"):
                if key not in spot or not row.get(colkey[key]):
                    continue
                ref, unc, url, citation = spot[key]
                manifest["sources"]["nist_spot"]["pages"].append(url) if url not in manifest["sources"]["nist_spot"]["pages"] else None
                ours = float(row[colkey[key]])
                checked["NIST"] += 1
                bad, lim = exceeds(key, ours, ref, unc)
                witness(name, key, "NIST WebBook", ours, ref, lim, bad, f"{citation}; {url}")
                if bad:
                    flags.append(("NIST spot", name, key, ours, ref, ours - ref, lim, row[colkey[key] + "_source"], f"{citation}; {url}"))
            if "vc_all" in spot and row.get("vc_m3_per_mol"):
                # The closest of several listed measurements: reported, but not a witness for a grade.
                ours = float(row["vc_m3_per_mol"])
                best = min(spot["vc_all"], key=lambda t: abs(t[0] - ours))
                checked["NIST"] += 1
                bad, lim = exceeds("vc", ours, best[0])
                if bad:
                    flags.append(("NIST spot", name, "vc (closest listed)", ours, best[0], ours - best[0], lim, row["vc_m3_per_mol_source"], f"NIST WebBook Vc: {best[1]}; {best[2]}"))

        # ---------------------------------------------------- DQ-1: the other open sources
        if sp and cpv:  # molar mass: the table has CoolProp's (or IAPWS's); NASA's header is the witness
            ours = float(row["mw_kg_per_kmol"])
            bad, lim = exceeds("mw", ours, sp["mw"], table=XTOL)
            witness(name, "mw", "NASA Glenn header", ours, sp["mw"], lim, bad, f"thermo.inp species {c['nasa_species']}")
        if cpv and row.get("tb_K") and c["cas"] in wd_tb:
            ours = float(row["tb_K"])
            vals, item = wd_tb[c["cas"]]
            ref = min(vals, key=lambda v: abs(v - ours))
            bad, lim = exceeds("tb", ours, ref, table=XTOL)
            witness(name, "tb", "Wikidata", ours, ref, lim, bad, f"{item}, 'boiling point', nearest of {len(vals)} statement value(s)")
        if sp and cpv and row.get("cp_form") == "nasa9":
            tlo, thi = CP.PropsSI("Tmin", c["coolprop_fluid"]), CP.PropsSI("Tmax", c["coolprop_fluid"])
            pts = []
            for T in CP_CROSS_T:
                if tlo <= T <= thi and sp["ranges"][0]["tmin"] <= T <= sp["ranges"][-1]["tmax"]:
                    pts.append((T, nasa_cp(sp, T), CP.PropsSI("CP0MOLAR", "T", T, "Dmolar", 1e-10, c["coolprop_fluid"])))
            if pts:
                T, ours, ref = max(pts, key=lambda p: abs(p[1] / p[2] - 1.0))
                bad, lim = exceeds("cp", ours, ref, table=XTOL)
                witness(name, "cp", "CoolProp ideal-gas part", ours, ref, lim, bad,
                        f"EOS {cpv['eos']}, worst of {', '.join(f'{p[0]:g}' for p in pts)} K (at {T:g} K)")

    # ------------------------------------------------------------ DQ-2: physics checks; DQ-3: grades
    physics = {}
    for name, (c, row, sp, cpv) in picked.items():
        v = {k: (float(row[col]) if row.get(col) else None) for k, col in VALUE_COLS if k != "cp"}
        form = row.get("cp_form") or None
        coeffs = json.loads(row["cp_coefficients"]) if row.get("cp_coefficients") else None
        rgas = float(row["cp_gas_constant_J_per_mol_K"]) if row.get("cp_gas_constant_J_per_mol_K") else None
        span = [float(x) for x in re.split(r"[-;]", row["cp_range_K"])] if row.get("cp_range_K") else None
        # The vapour pressure at 0.7 Tc from the same equation of state the acentric factor is quoted for.
        psat07 = None
        if cpv and v["tc"] and 0.7 * v["tc"] > CP.PropsSI("Ttriple", c["coolprop_fluid"]):
            try:
                psat07 = CP.PropsSI("P", "T", 0.7 * v["tc"], "Q", 0, c["coolprop_fluid"])
            except ValueError:
                psat07 = None
        physics[name] = {
            "molar_mass": dq.check_molar_mass(v["mw"], row.get("formula"), weights),
            "omega_definition": dq.check_omega_definition(v["omega"], psat07, v["pc"]),
            "omega": dq.check_omega(v["omega"], v["tb"], v["tc"], v["pc"]),
            "zc": dq.check_zc(v["tc"], v["pc"], v["vc"]),
            "h298": dq.check_h298(form, rgas, coeffs, v["hf"]) if form else None,
            "cp_shape": dq.check_cp_shape(form, rgas, coeffs, span[0], span[-1]) if form else None,
        }
        for key, col in VALUE_COLS:
            ws = witnesses[name].get(key, [])
            touching = [physics[name][chk] for chk, keys in CHECK_TOUCHES.items() if key in keys]
            row[col + "_grade"] = dq.grade(bool(row.get(col)), sum(1 for w in ws if w[5]), sum(1 for w in ws if not w[5]), touching)

    with open(os.path.join(ROOT, "data", "components.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=header, lineterminator="\n")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)

    # Compounds the automatic checks flag (a disagreeing source or a failed physics check): they join the HYSYS
    # parity panel (D37 item 4); data/tools/hysys_panel.py reads this list.
    dq_flags = []
    for name, d in witnesses.items():
        for key, _ in VALUE_COLS:
            for w in d.get(key, []):
                if not w[5]:
                    dq_flags.append({"compound": name, "quantity": key, "why": f"disagrees with {w[0]} by {w[3]:+.4g} {UNITS[key]}",
                                     "ruling": ACCEPTED.get((name, key), "open")})
    for name, d in physics.items():
        for chk in CHECK_ORDER:
            if d[chk] is not None and not d[chk].ok:
                dq_flags.append({"compound": name, "quantity": chk, "why": f"fails: {d[chk].detail}"})
    manifest["dq_flags"] = dq_flags
    manifest["nasa_reader_selfcheck"] = [{"name": n, "h298_from_coefficients": h, "hf_header": hf, "difference": h - hf} for n, h, hf in selfcheck]
    if wikidata_error:
        manifest["sources"]["wikidata"]["status"] = f"not reachable in this run: {wikidata_error}"
    with open(os.path.join(ROOT, "data", "components.sources.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)
        f.write("\n")

    # ------------------------------------------------------------ report
    units = UNITS
    n_wit = sum(len(ws) for d in witnesses.values() for ws in d.values())
    n_dis = sum(1 for d in witnesses.values() for ws in d.values() for w in ws if not w[5])
    n_chk = sum(1 for d in physics.values() for c in d.values() if c is not None)
    n_fail = sum(1 for d in physics.values() for c in d.values() if c is not None and not c.ok)
    lines = ["# Component data check", "",
             "Generated by `data/tools/build_components.py`; do not edit. Four parts (DECISIONS D37):",
             "1. cross-source agreement: every independent open source that has a value, against the value in",
             "   `data/components.csv` (task DQ-1);",
             "2. physics consistency checks on every compound (`data/tools/dq_checks.py`, task DQ-2);",
             "3. the grade of every value (task DQ-3);",
             "4. parity with the owner's HYSYS V15 batch-1 readout (`validation/hysys/2026-11-13-batch1/points.csv`) and the",
             "   NIST WebBook spot values (six compounds, cited per line): every value outside the tolerance.", "",
             f"Run: {started}. NASA thermo.inp commit {nasa_info['commit'][:7]} ({nasa_info['commit_date']}); CoolProp {CoolProp.__version__}.",
             f"Gas constant implied by the NASA coefficients (median of {nasa_info['gas_constant_implied']['records']} records): "
             f"{nasa_info['gas_constant_implied']['value']:.9f} J/(mol K).",
             f"Wikidata: {manifest['sources']['wikidata']['status']}.", "",
             f"Summary: {n_wit} cross-source comparisons, {n_dis} disagree; {n_chk} physics checks, {n_fail} fail; "
             f"{checked['HYSYS']} values against HYSYS and {checked['NIST']} against NIST, {len(flags)} outside tolerance.", "",
             "## 1. Cross-source agreement", "",
             "Which pairs exist. Molar mass: CoolProp (or IAPWS-95) against the NASA Glenn record header. Normal boiling point:",
             "CoolProp against Wikidata's `boiling point` statements (the nearest one: several statements may be at other",
             "pressures) and the NIST average. Ideal-gas heat capacity: NASA Glenn against the ideal-gas part of the reference",
             "equation in CoolProp at 300, 500 and 800 K (those inside both ranges; the worst is listed). Tc, Pc, heat of",
             "formation, entropy: NIST WebBook, for the six spot compounds only. Wikidata has no critical constants",
             "(DECISIONS D51), and nothing open was found for the acentric factor or the critical volume, so those have no",
             "second source. HYSYS is not a witness (D37 item 4); it is in part 4.", "",
             "| Quantity | Second source | Tolerance |", "|---|---|---|"]
    for k, who in (("mw", "NASA Glenn header"), ("tb", "Wikidata"), ("cp", "CoolProp ideal-gas part")):
        lines.append(f"| {k} | {who} | {XTOL[k][2]} |")
    lines += ["| tc, pc, tb, hf, s | NIST WebBook | as in part 4, or NIST's stated uncertainty if larger |", "",
              "| Quantity | Compounds with a value | With a second source | Agree | Disagree |", "|---|---|---|---|---|"]
    for key, col in VALUE_COLS:
        have = [n for n, (_, row, _, _) in picked.items() if row.get(col)]
        with_w = [n for n in have if witnesses[n].get(key)]
        agree = sum(1 for n in with_w if all(w[5] for w in witnesses[n][key]))
        lines.append(f"| {PROPERTY_NAMES[key]} | {len(have)} | {len(with_w)} | {agree} | {len(with_w) - agree} |")

    def wrow(name, key, w):
        who, ours, ref, d, lim, ok, where = w
        return f"| {name} | {key} | {who} | {ours:.8g} | {ref:.8g} | {d:+.3g} {units[key]} | {lim:.3g} | {where} |"

    lines += ["", "### Disagreements", "",
              "To be resolved from the primary literature (D37 item 1), unless the owner has ruled (last column). A value with a",
              "disagreeing source is not graded verified.", "",
              "| Component | Quantity | Second source | Ours | Second source's value | Difference | Tolerance | Where | Ruling |",
              "|---|---|---|---|---|---|---|---|---|"]
    for name, d in witnesses.items():
        for key, _ in VALUE_COLS:
            lines += [wrow(name, key, w) + f" {ACCEPTED.get((name, key), 'open')} |" for w in d.get(key, []) if not w[5]]
    for key, _ in VALUE_COLS:
        rows_k = [(name, w) for name, d in witnesses.items() for w in d.get(key, []) if w[5]]
        if not rows_k:
            continue
        lines += ["", f"### Agreements: {PROPERTY_NAMES[key].lower()}", "",
                  "| Component | Quantity | Second source | Ours | Second source's value | Difference | Tolerance | Where |", "|---|---|---|---|---|---|---|---|"]
        lines += [wrow(name, key, w) for name, w in rows_k]

    check_names = {"molar_mass": f"Molar mass equals the formula's mass with the NASA file's atomic weights, within {dq.TOL_MW_FORMULA:.2%}",
                   "omega_definition": f"Acentric factor within {dq.TOL_OMEGA_DEFINITION} of its definition, -log10(Psat(0.7 Tc) / Pc) - 1, with the "
                                       "vapour pressure of the same equation of state (CoolProp fluids)",
                   "omega": f"Acentric factor within {dq.TOL_OMEGA_LK} of the Lee-Kesler (1975) estimate from Tb, Tc, Pc",
                   "zc": f"Zc = Pc Vc / (R Tc) between {dq.ZC_RANGE[0]} and {dq.ZC_RANGE[1]}",
                   "h298": f"H(298.15 K) from the Cp coefficients equals the heat of formation, within {dq.TOL_H298:g} J/mol (NASA form)",
                   "cp_shape": f"Cp positive, continuous at range joins ({dq.TOL_CP_JOIN:.1%}), not falling by more than "
                               f"{dq.TOL_CP_DECREASE:.1%}, up to {dq.CP_SCAN_T_MAX:g} K"}
    lines += ["", "## 2. Physics checks", "",
              "A wrong digit or unit fails these whatever the source. Each has a failing fixture in",
              "`data/tools/test_dq_checks.py`. Atomic weights used (kg/kmol, from the monatomic gases of thermo.inp): "
              + ", ".join(f"{el} {w:g}" for el, w in sorted(weights.items()) if any(el in (dq.parse_formula(r.get("formula", "")) or {}) for r in out_rows)) + ".", "",
              "| Check | Applied to | Pass | Fail |", "|---|---|---|---|"]
    for chk in CHECK_ORDER:
        res = [d[chk] for d in physics.values() if d[chk] is not None]
        lines.append(f"| {check_names[chk]} | {len(res)} | {sum(1 for c in res if c.ok)} | {sum(1 for c in res if not c.ok)} |")
    lines += ["", "### Failures", "",
              "A failure flags the compound: its values in the check are not graded verified, and it joins the HYSYS parity",
              "panel (D37 item 4, `docs/HYSYS_REQUESTS.md` R10).", "",
              "| Component | Check | Result |", "|---|---|---|"]
    for name, d in physics.items():
        for chk in CHECK_ORDER:
            if d[chk] is not None and not d[chk].ok:
                lines.append(f"| {name} | {d[chk].name} | {d[chk].detail} |")
    lines += ["", "### All results", "",
              "\"-\": not applicable (an input is missing). Numbers: molar mass, relative difference from the formula; acentric",
              "factor, difference from its definition and from the Lee-Kesler estimate; Zc; H(298.15 K) minus the heat of",
              "formation, J/mol.", "",
              "| Component | Molar mass | Acentric factor: definition | Acentric factor: Lee-Kesler | Zc | H298 | Cp shape |", "|---|---|---|---|---|---|---|"]
    for name, d in physics.items():
        def cell(chk, f):
            c = d[chk]
            if c is None:
                return "-"
            if chk == "cp_shape":
                return "pass" if c.ok else "**FAIL**"
            return f.format(c.value) + ("" if c.ok else " **FAIL**")
        lines.append(f"| {name} | {cell('molar_mass', '{:+.1e}')} | {cell('omega_definition', '{:+.4f}')} | {cell('omega', '{:+.4f}')} | {cell('zc', '{:.4f}')} | {cell('h298', '{:+.3f}')} | {cell('cp_shape', '')} |")

    lines += ["", "## 3. Grades", "",
              "*verified*: at least one independent open source agrees within tolerance, none disagrees, and every physics",
              "check that involves the value passes. *single source*: everything else that has a value (no second source, a",
              "second source that disagrees, or a failed check; the last two are listed above). *estimated*: from a",
              "correlation, method named in the source (none in this table yet). Carried as `<column>_grade` in",
              "`data/components.csv`, `grade` in `data/compounds/*.toml`, and `Sourced::grade` in the engine.", "",
              "| Quantity | verified | single source | estimated | no value |", "|---|---|---|---|---|"]
    for key, col in VALUE_COLS:
        g = [r[col + "_grade"] for r in out_rows]
        lines.append(f"| {PROPERTY_NAMES[key]} | {g.count('verified')} | {g.count('single source')} | {g.count('estimated')} | {g.count('')} |")
    lines += ["", "| Component | " + " | ".join(k for k, _ in VALUE_COLS) + " |", "|---|" + "---|" * len(VALUE_COLS)]
    short = {"verified": "verified", "single source": "single", "estimated": "estimated", "": "-"}
    for r in out_rows:
        lines.append(f"| {r['name']} | " + " | ".join(short[r[col + "_grade"]] for _, col in VALUE_COLS) + " |")

    lines += ["", "## 4. HYSYS parity and NIST spot values", "", "### Tolerances", "", "| Quantity | Tolerance |", "|---|---|"]
    for k, (_, _, why) in TOL.items():
        lines.append(f"| {k} | {why} |")
    lines += ["", "For NIST values the tolerance is the larger of the above and NIST's stated uncertainty. HYSYS entropies are",
              "not compared: HYSYS's entropy datum is not the third-law basis (VALIDATION 8.5). HYSYS Cp is the 1 kPa sweep",
              "(ideal gas within 0.01 %).", "",
              f"Values compared: {checked['HYSYS']} against HYSYS, {checked['NIST']} against NIST. Exceeding the tolerance: {len(flags)}.", "",
              "### Values outside tolerance", "",
              "| Reference | Component | Quantity | Ours | Reference value | Difference | Tolerance | Our source | Reference location |",
              "|---|---|---|---|---|---|---|---|---|"]
    for ref, name, key, ours, refv, d, lim, src, where in flags:
        k = key.split()[0]
        u = units.get(k, "J/(mol K)" if k == "cp" else "")
        lines.append(f"| {ref} | {name} | {key} | {ours:.6g} | {refv:.6g} | {d:+.4g} {u} | {lim:.3g} | {src.split(' (')[0]} | {where} |")
    lines += ["", "## NASA reader self-check", "", "H(298.15 K) from the coefficients against the heat of formation in each record header:", "",
              "| Component | From coefficients, J/mol | Header, J/mol | Difference |", "|---|---|---|---|"]
    for n, hh, hf in selfcheck:
        lines.append(f"| {n} | {hh:.3f} | {hf:.3f} | {hh - hf:+.3f} |")

    lines += ["", "## CAS numbers against Wikidata", "",
              "The identity keys of `data/tools/component_list.csv`: the Wikidata item(s) that carry each CAS number, and whether",
              "the compound's name or an alias is that item's English label or alias. \"no\" needs a look by a person; it is not",
              "necessarily an error (a different naming convention).", "",
              "| Component | CAS | Origin of the CAS number | Wikidata item: label | Name matches |", "|---|---|---|---|---|"]
    id_no = 0
    for c in comps:
        entries = wd_identity.get(c["cas"], [])
        if wikidata_error:
            what, ok = "not fetched", "-"
        elif not entries:
            what, ok = "no item has this CAS number", "no"
        else:
            what = "; ".join(f"{item.rsplit('/', 1)[-1]}: {label}" for item, label, _ in entries)
            ok = "yes" if identity_matches(c["name"], [a for a in c["aliases"].split(";") if a], entries) else "no"
        id_no += ok == "no"
        lines.append(f"| {c['name']} | {c['cas']} | {c['cas_origin'].split(';')[0]} | {what} | {ok} |")

    missing = [(r["name"], c) for r in out_rows for c in cols[1:] if not r.get(c)]
    lines += ["", "## Empty cells", "", "| Component | Column | Reason |", "|---|---|---|"]
    for n, col in missing:
        r = next(x for x in out_rows if x["name"] == n)
        lines.append(f"| {n} | {col} | {r[col + '_source']} |")
    with open(os.path.join(ROOT, "data", "components_check.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"{len(out_rows)} components; {n_wit} cross-source comparisons, {n_dis} disagree; {n_chk} physics checks, {n_fail} fail; "
          f"{checked['HYSYS']} HYSYS and {checked['NIST']} NIST comparisons, {len(flags)} outside tolerance; "
          f"{len(missing)} empty cells; {id_no} CAS numbers without a matching Wikidata name; Wikidata: {manifest['sources']['wikidata']['status']}")


if __name__ == "__main__":
    main()
