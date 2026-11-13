#!/usr/bin/env python3
"""Build data/components.csv from open-licence sources, and check it against HYSYS and NIST.

Copyright (c) 2026 Hazem ElMancy. All rights reserved. Proprietary.

Run from the repository root:

    pip install -r data/tools/requirements.txt
    python3 -I data/tools/build_components.py

Inputs:  data/tools/component_list.csv (identity only: name, CAS, the names each source uses)
Outputs: data/components.csv           one row per component, keyed by CAS; every value with _source and _licence
         data/components.sources.json  version or date of every source used in this run
         data/components_check.md      every value that differs from the HYSYS batch-1 readout or a NIST spot
                                       value by more than the stated tolerance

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

def coolprop_values(fluid):
    import CoolProp.CoolProp as CP
    out = {"mw": CP.PropsSI("M", fluid) * 1e3, "tc": CP.PropsSI("Tcrit", fluid), "pc": CP.PropsSI("pcrit", fluid),
           "vc": 1.0 / CP.PropsSI("rhomolar_critical", fluid), "omega": CP.PropsSI("acentric", fluid),
           "cas": CP.get_fluid_param_string(fluid, "CAS"), "eos": CP.get_BibTeXKey(fluid, "EOS"),
           "formula": CP.get_fluid_param_string(fluid, "formula")}
    ptrip = CP.PropsSI("ptriple", fluid)
    if ptrip >= 101325.0:
        out["tb"] = None
        out["tb_reason"] = f"none: no normal boiling point, the triple-point pressure {ptrip / 1e3:.1f} kPa is above 101.325 kPa (sublimes)"
    else:
        out["tb"] = CP.PropsSI("T", "P", 101325.0, "Q", 0, fluid)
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


def wikidata_values(cas):
    """Critical temperature, critical pressure and boiling point by CAS number, normalised to SI by Wikidata.
    Properties are found by their English labels, so no property id is typed in."""
    out = {}
    for key, label in WIKIDATA_LABELS.items():
        q = f"""SELECT ?item ?v WHERE {{
  ?prop rdfs:label "{label}"@en ; wikibase:claim ?claim ; wikibase:statementValueNormalized ?norm .
  ?item wdt:P231 "{cas}" ; ?claim ?st . ?st ?norm ?node . ?node wikibase:quantityAmount ?v .
}}"""
        url = "https://query.wikidata.org/sparql?" + urllib.parse.urlencode({"query": q, "format": "json"})
        data = json.loads(http_get(url))
        vals = sorted({float(b["v"]["value"]) for b in data["results"]["bindings"]})
        if vals:
            out[key] = (vals[len(vals) // 2], data["results"]["bindings"][0]["item"]["value"], len(vals))
        time.sleep(1.0)
    return out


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

def main():
    started = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    comps = list(csv.DictReader(open(os.path.join(TOOLS, "component_list.csv"), encoding="utf-8")))
    thermo_path, nasa_info = fetch_nasa()
    nasa = parse_thermo_inp(thermo_path)
    nasa_info["gas_constant_implied"] = nasa_gas_constant(nasa)
    import CoolProp
    manifest = {"run": started, "script": "data/tools/build_components.py",
                "sources": {"nasa": nasa_info,
                            "coolprop": {"package": "CoolProp", "version": CoolProp.__version__, "licence": COOLPROP_LIC},
                            "iapws": {"release": "IAPWS R6-95(2018)", "evaluated_with": f"CoolProp {CoolProp.__version__}", "licence": IAPWS_LIC},
                            "wikidata": {"endpoint": "https://query.wikidata.org/sparql", "licence": WIKIDATA_LIC, "status": "not used yet"},
                            "nist_spot": {"site": "https://webbook.nist.gov", "use": "spot checks only", "pages": []}}}
    # Self-check of the NASA reader: H(298.15) from the coefficients must equal the header's heat of formation.
    selfcheck = []

    cols = ["name", "formula", "cas", "mw_kg_per_kmol", "tc_K", "pc_Pa", "vc_m3_per_mol", "omega", "tb_K",
            "hf_ig_298_J_per_mol", "s_ig_298_1bar_J_per_mol_K", "cp_form", "cp_range_K", "cp_gas_constant_J_per_mol_K", "cp_coefficients"]
    header = ["name"] + [x for c in cols[1:] for x in (c, c + "_source", c + "_licence")]
    out_rows, picked = [], {}
    wikidata_error = None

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
            try:
                wd = wikidata_values(cas)
                manifest["sources"]["wikidata"]["status"] = "used"
            except Exception as e:  # network refusal is reported, not hidden
                wikidata_error = f"{type(e).__name__}: {e}"
        for col, key in (("mw_kg_per_kmol", "mw"), ("tc_K", "tc"), ("pc_Pa", "pc"), ("vc_m3_per_mol", "vc"), ("omega", "omega"), ("tb_K", "tb")):
            if cpv and cpv.get(key) is not None:
                if is_water:
                    put(col, float(cpv[key]), f"IAPWS R6-95(2018) (Wagner and Pruss 2002), via CoolProp {CoolProp.__version__}", IAPWS_LIC)
                else:
                    put(col, float(cpv[key]), f"CoolProp {CoolProp.__version__}, fluid {c['coolprop_fluid']} (EOS {cpv['eos']})", COOLPROP_LIC)
            elif cpv and key == "tb":
                put(col, None, cpv["tb_reason"], "")
            elif key == "mw" and sp:
                put(col, sp["mw"], nasa_src + " (header molecular weight)", NASA_LIC)
            elif key in wd:
                v, item, n = wd[key]
                put(col, v, f"Wikidata {item}, '{WIKIDATA_LABELS[key]}' (median of {n} statements, normalised to SI)", WIKIDATA_LIC)
            else:
                if key in ("vc", "omega"):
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
        picked[name] = (c, row, sp)

    with open(os.path.join(ROOT, "data", "components.csv"), "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=header, lineterminator="\n")
        w.writeheader()
        for r in out_rows:
            w.writerow(r)

    # ------------------------------------------------------------ checks
    hys, hys_cp = hysys_values()
    colkey = {"mw": "mw_kg_per_kmol", "tc": "tc_K", "pc": "pc_Pa", "vc": "vc_m3_per_mol", "omega": "omega", "tb": "tb_K",
              "hf": "hf_ig_298_J_per_mol", "s": "s_ig_298_1bar_J_per_mol_K"}
    flags, checked = [], {"HYSYS": 0, "NIST": 0}

    def exceeds(key, ours, ref, unc=0.0):
        kind, tol, _ = TOL[key]
        lim = max(tol * abs(ref) if kind == "rel" else tol, unc)
        return abs(ours - ref) > lim, lim

    for name, (c, row, sp) in picked.items():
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
                if bad:
                    flags.append(("NIST spot", name, key, ours, ref, ours - ref, lim, row[colkey[key] + "_source"], f"{citation}; {url}"))
            if "vc_all" in spot and row.get("vc_m3_per_mol"):
                ours = float(row["vc_m3_per_mol"])
                best = min(spot["vc_all"], key=lambda t: abs(t[0] - ours))
                checked["NIST"] += 1
                bad, lim = exceeds("vc", ours, best[0])
                if bad:
                    flags.append(("NIST spot", name, "vc (closest listed)", ours, best[0], ours - best[0], lim, row["vc_m3_per_mol_source"], f"NIST WebBook Vc: {best[1]}; {best[2]}"))

    manifest["nasa_reader_selfcheck"] = [{"name": n, "h298_from_coefficients": h, "hf_header": hf, "difference": h - hf} for n, h, hf in selfcheck]
    if wikidata_error:
        manifest["sources"]["wikidata"]["status"] = f"not reachable in this run: {wikidata_error}"
    with open(os.path.join(ROOT, "data", "components.sources.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)
        f.write("\n")

    units = {"mw": "kg/kmol", "tc": "K", "pc": "Pa", "vc": "m3/mol", "omega": "-", "tb": "K", "hf": "J/mol", "s": "J/(mol K)"}
    lines = ["# Component data check", "",
             "Generated by `data/tools/build_components.py`; do not edit. Compares `data/components.csv` with the owner's",
             "HYSYS V15 batch-1 readout (`validation/hysys/2026-11-13-batch1/points.csv`) and with NIST WebBook spot values",
             "(six compounds, cited per line). Listed: every value that differs by more than the tolerance.", "",
             f"Run: {started}. NASA thermo.inp commit {nasa_info['commit'][:7]} ({nasa_info['commit_date']}); CoolProp {CoolProp.__version__}.",
             f"Gas constant implied by the NASA coefficients (median of {nasa_info['gas_constant_implied']['records']} records): "
             f"{nasa_info['gas_constant_implied']['value']:.9f} J/(mol K).",
             f"Wikidata: {manifest['sources']['wikidata']['status']}.", "",
             "## Tolerances", "", "| Quantity | Tolerance |", "|---|---|"]
    for k, (_, _, why) in TOL.items():
        lines.append(f"| {k} | {why} |")
    lines += ["", "For NIST values the tolerance is the larger of the above and NIST's stated uncertainty. HYSYS entropies are",
              "not compared: HYSYS's entropy datum is not the third-law basis (VALIDATION 8.5). HYSYS Cp is the 1 kPa sweep",
              "(ideal gas within 0.01 %).", "",
              f"Values compared: {checked['HYSYS']} against HYSYS, {checked['NIST']} against NIST. Exceeding the tolerance: {len(flags)}.", "",
              "## Values outside tolerance", "",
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
    missing = [(r["name"], c) for r in out_rows for c in cols[1:] if not r.get(c)]
    lines += ["", "## Empty cells", "", "| Component | Column | Reason |", "|---|---|---|"]
    for n, col in missing:
        r = next(x for x in out_rows if x["name"] == n)
        lines.append(f"| {n} | {col} | {r[col + '_source']} |")
    with open(os.path.join(ROOT, "data", "components_check.md"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print(f"{len(out_rows)} components; {checked['HYSYS']} HYSYS and {checked['NIST']} NIST comparisons; {len(flags)} outside tolerance; "
          f"{len(missing)} empty cells; Wikidata: {manifest['sources']['wikidata']['status']}")


if __name__ == "__main__":
    main()
