#!/usr/bin/env python3
"""Physics consistency checks and grades for the component data (DECISIONS D37 items 2 and 3; tasks DQ-2, DQ-3).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Pure functions, standard library only: no network, no CoolProp. data/tools/build_components.py applies them to
every compound; data/tools/test_dq_checks.py holds, for each check, a fixture that passes and one that fails
(run in CI: python3 -m unittest discover -s data/tools).

A check returns None when its inputs are missing (not applicable), otherwise a Check with ok, the number it
looked at, and one line of detail. A wrong digit or a wrong unit must fail whatever the source of the value.
"""
import math
import re
from collections import namedtuple

Check = namedtuple("Check", "name ok value detail")

# Molar gas constant, J/(mol K): exact in the 2019 SI; the same number as fs-numerics `consts::R`.
R_GAS = 8.314462618
# Standard atmosphere, Pa (exact by definition): the pressure of the normal boiling point.
ATM = 101325.0
T298 = 298.15

# Limits, each with its reason (also printed in data/components_check.md).
TOL_MW_FORMULA = 5e-4      # 0.05 %: editions of the standard atomic weights differ by less
TOL_OMEGA_DEFINITION = 0.005  # stored values are rounded, or come from an ancillary equation (largest seen 0.003)
TOL_OMEGA_LK = 0.03        # the band the hypothetical-component test uses for the same correlation (STATUS M1-10)
ZC_RANGE = (0.20, 0.31)    # methanol and water sit near 0.22 to 0.23, hydrogen and helium near 0.30
TOL_H298 = 10.0            # J/mol: the NASA fits reproduce their own header to 0.001 J/mol inside the range
TOL_CP_JOIN = 1e-3         # 0.1 %: two fitted ranges meet at a shared temperature
TOL_CP_DECREASE = 2e-3     # 0.2 %: allowance for a fit's ripple
CP_SCAN_T_MAX = 1500.0     # K: the engine's use; above it some ideal-gas Cp fall for physical reasons
CP_SCAN_POINTS = 400

GRADES = ("verified", "single source", "estimated")


# ---------------------------------------------------------------- molar mass from the formula

def parse_formula(formula):
    """'C2H6O' -> {'C': 2, 'H': 6, 'O': 1}. Element symbols with optional counts only; None if anything else."""
    if not formula or not re.fullmatch(r"(?:[A-Z][a-z]?\d*(?:\.\d+)?)+", formula):
        return None
    out = {}
    for el, n in re.findall(r"([A-Z][a-z]?)(\d*(?:\.\d+)?)", formula):
        out[el] = out.get(el, 0.0) + (float(n) if n else 1.0)
    return out


def formula_mass(formula, weights):
    """Molar mass in kg/kmol from the formula and a table of atomic weights; None if an element is not in it."""
    atoms = parse_formula(formula)
    if atoms is None or any(el not in weights for el in atoms):
        return None
    return sum(n * weights[el] for el, n in atoms.items())


def check_molar_mass(mw, formula, weights, tol=TOL_MW_FORMULA):
    """The molar mass (kg/kmol) equals the formula's mass with the given atomic weights, within tol (relative)."""
    if mw is None:
        return None
    m = formula_mass(formula, weights)
    if m is None:
        return None
    d = mw / m - 1.0
    return Check("molar mass against the formula", abs(d) <= tol, d,
                 f"{mw:.6g} against {m:.6g} kg/kmol from {formula} ({d:+.3%}, limit {tol:.2%})")


# ---------------------------------------------------------------- acentric factor against Lee-Kesler

def lee_kesler_omega(tb, tc, pc):
    """Lee and Kesler, AIChE J. 21 (1975) 510-527, Eqs. 17 and 19: the acentric factor from the normal boiling
    point, Tc and Pc (K, K, Pa). The constants are those of `lk75_omega` in crates/components/src/hypo.rs, checked
    against the paper (data/LITERATURE_CONSTANTS.md, DECISIONS D53); the test file asserts they are the same."""
    tbr = tb / tc
    t6 = tbr ** 6
    num = -math.log(pc / ATM) - 5.92714 + 6.09648 / tbr + 1.28862 * math.log(tbr) - 0.169347 * t6
    den = 15.2518 - 15.6875 / tbr - 13.4721 * math.log(tbr) + 0.43577 * t6
    return num / den


def check_omega_definition(omega, psat_07, pc, tol=TOL_OMEGA_DEFINITION):
    """The acentric factor equals its definition (Pitzer): omega = -log10(Psat(T = 0.7 Tc) / Pc) - 1, with the vapour
    pressure of the same source. Catches an acentric factor that belongs to another fluid."""
    if None in (omega, psat_07, pc) or not (0.0 < psat_07 < pc):
        return None
    w = -math.log10(psat_07 / pc) - 1.0
    d = omega - w
    return Check("acentric factor against its definition", abs(d) <= tol, d,
                 f"{omega:.5f} against {w:.5f} from the vapour pressure at 0.7 Tc ({d:+.5f}, limit {tol})")


def check_omega(omega, tb, tc, pc, tol=TOL_OMEGA_LK):
    """The acentric factor agrees with the Lee-Kesler estimate from Tb, Tc, Pc. Ties the four numbers together:
    a wrong Tb, Tc, Pc (or its unit) or omega moves the estimate by far more than the limit."""
    if None in (omega, tb, tc, pc) or not (0.0 < tb < tc and pc > 0.0):
        return None
    est = lee_kesler_omega(tb, tc, pc)
    d = omega - est
    return Check("acentric factor against Lee-Kesler (Tb, Tc, Pc)", abs(d) <= tol, d,
                 f"{omega:.4f} against {est:.4f} ({d:+.4f}, limit {tol})")


# ---------------------------------------------------------------- critical compressibility

def check_zc(tc, pc, vc, lo=ZC_RANGE[0], hi=ZC_RANGE[1]):
    """Zc = Pc Vc / (R Tc) lies in the range real fluids have (K, Pa, m3/mol)."""
    if None in (tc, pc, vc) or tc <= 0.0:
        return None
    zc = pc * vc / (R_GAS * tc)
    return Check("critical compressibility", lo <= zc <= hi, zc, f"Zc = {zc:.4f} (range {lo} to {hi})")


# ---------------------------------------------------------------- ideal-gas heat capacity

def _nasa_range(ranges, T):
    for r in ranges:
        if r["tmin"] <= T <= r["tmax"]:
            return r
    return min(ranges, key=lambda r: min(abs(T - r["tmin"]), abs(T - r["tmax"])))


def _nasa_cp_r(r, T):
    return sum(a * T ** e for a, e in zip(r["a"], (-2, -1, 0, 1, 2, 3, 4)))


def cp_eval(form, rgas, coeffs, T):
    """Cp in J/(mol K) of the two forms of data/components.csv: 'nasa9' (list of ranges with a[7], b[2]) and
    'sum' ({c0, power [[c, e]], planck [[v, u]]})."""
    if form == "nasa9":
        return rgas * _nasa_cp_r(_nasa_range(coeffs, T), T)
    if form == "sum":
        v = coeffs["c0"] + sum(c * T ** e for c, e in coeffs["power"])
        for n, u in coeffs["planck"]:
            x = u / T
            v += n * x * x * math.exp(x) / (math.exp(x) - 1.0) ** 2
        return rgas * v
    raise ValueError(f"unknown cp form {form}")


def nasa_h(rgas, ranges, T):
    """Enthalpy in J/mol on the NASA basis (heat of formation at 298.15 K included), NASA TP-2002-211556 Eq. 2."""
    r = _nasa_range(ranges, T)
    a, b = r["a"], r["b"]
    h = (-a[0] / (T * T) + a[1] * math.log(T) / T + a[2] + a[3] * T / 2 + a[4] * T * T / 3
         + a[5] * T ** 3 / 4 + a[6] * T ** 4 / 5 + b[0] / T)
    return rgas * T * h


def check_h298(form, rgas, coeffs, hf, tol=TOL_H298):
    """H(298.15 K) from the Cp coefficients equals the heat of formation (nasa9 only: the other form has no
    enthalpy constant)."""
    if form != "nasa9" or hf is None or not coeffs:
        return None
    h = nasa_h(rgas, coeffs, T298)
    d = h - hf
    return Check("H(298.15 K) from the coefficients against the heat of formation", abs(d) <= tol, d,
                 f"{h:.3f} against {hf:.3f} J/mol ({d:+.3f}, limit {tol:g})")


def check_cp_shape(form, rgas, coeffs, tmin, tmax, t_scan_max=CP_SCAN_T_MAX):
    """Cp is positive, continuous where two ranges join, and does not fall with temperature by more than the
    ripple allowance, from tmin to min(tmax, t_scan_max). A mistyped coefficient or exponent breaks one of them."""
    if form not in ("nasa9", "sum") or not coeffs or not (0.0 < tmin < tmax):
        return None
    name = "Cp positive, continuous, not decreasing"
    hi = min(tmax, t_scan_max)
    if hi <= tmin:
        hi = tmax
    if form == "nasa9":
        for lo_r, hi_r in zip(coeffs, coeffs[1:]):
            T = hi_r["tmin"]
            if T > hi:
                continue
            c1, c2 = rgas * _nasa_cp_r(lo_r, T), rgas * _nasa_cp_r(hi_r, T)
            if abs(c1 - c2) > TOL_CP_JOIN * max(abs(c1), abs(c2)):
                return Check(name, False, c2 - c1, f"jump at the {T:g} K join: {c1:.4f} to {c2:.4f} J/(mol K)")
    peak, t_peak = -math.inf, tmin
    for k in range(CP_SCAN_POINTS + 1):
        T = tmin + (hi - tmin) * k / CP_SCAN_POINTS
        try:
            cp = cp_eval(form, rgas, coeffs, T)
        except (OverflowError, ZeroDivisionError):
            return Check(name, False, math.nan, f"cannot be evaluated at {T:.1f} K")
        if not (cp > 0.0) or not math.isfinite(cp):
            return Check(name, False, cp, f"Cp = {cp:.4g} J/(mol K) at {T:.1f} K")
        if cp < peak * (1.0 - TOL_CP_DECREASE):
            return Check(name, False, cp / peak - 1.0,
                         f"falls from {peak:.4f} at {t_peak:.1f} K to {cp:.4f} J/(mol K) at {T:.1f} K ({cp / peak - 1.0:+.2%})")
        if cp > peak:
            peak, t_peak = cp, T
    return Check(name, True, peak, f"{tmin:g} to {hi:g} K, largest {peak:.3f} J/(mol K)")


# ---------------------------------------------------------------- grades (D37 item 3)

def grade(has_value, witnesses_agree, witnesses_disagree, checks, estimated=False):
    """The grade of one value.
      ''              no value
      'estimated'     from a correlation (the method is named in the value's source)
      'verified'      at least one independent open source agrees within tolerance, none disagrees, and every
                      physics check that involves the value passes
      'single source' everything else: no second source, or a second source that disagrees, or a failed check
                      (those two cases are also listed as flags in the check report; a flagged value is never
                      'verified')
    checks: the Check results that involve the value (None entries are ignored)."""
    if not has_value:
        return ""
    if estimated:
        return "estimated"
    failed = any(c is not None and not c.ok for c in checks)
    if witnesses_agree > 0 and witnesses_disagree == 0 and not failed:
        return "verified"
    return "single source"
