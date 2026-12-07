#!/usr/bin/env python3
"""Fixtures for data/tools/dq_checks.py (task DQ-2: "each check has a fixture that fails it").

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).

Run from the repository root (standard library only):

    python3 -m unittest discover -s data/tools -p "test_*.py"

The passing fixtures are rows of the committed data/components.csv, so no property value is typed in here. Each
failing fixture is the same row with one mistake of the kind the check exists to catch: a wrong unit, a wrong
digit, a swapped value.
"""
import copy
import csv
import inspect
import json
import os
import re
import sys
import unittest

TOOLS = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(TOOLS, "..", ".."))
sys.path.insert(0, TOOLS)
import dq_checks as dq  # noqa: E402


def load_rows():
    with open(os.path.join(ROOT, "data", "components.csv"), encoding="utf-8") as f:
        return {r["name"]: r for r in csv.DictReader(f)}


ROWS = load_rows()


def num(row, col):
    return float(row[col]) if row[col] else None


def fluid(name):
    r = ROWS[name]
    return {"mw": num(r, "mw_kg_per_kmol"), "tc": num(r, "tc_K"), "pc": num(r, "pc_Pa"), "vc": num(r, "vc_m3_per_mol"),
            "omega": num(r, "omega"), "tb": num(r, "tb_K"), "hf": num(r, "hf_ig_298_J_per_mol"), "formula": r["formula"],
            "cp_form": r["cp_form"], "cp_r": num(r, "cp_gas_constant_J_per_mol_K"),
            "cp": json.loads(r["cp_coefficients"]) if r["cp_coefficients"] else None,
            "cp_tmin": float(re.split(r"[-;]", r["cp_range_K"])[0]) if r["cp_range_K"] else None,
            "cp_tmax": float(re.split(r"[-;]", r["cp_range_K"])[-1]) if r["cp_range_K"] else None}


# Atomic weights for the formula test, taken from the committed table itself: methane and hydrogen give C and H.
H_WEIGHT = fluid("Hydrogen")["mw"] / 2.0
WEIGHTS = {"H": H_WEIGHT, "C": fluid("Methane")["mw"] - 4.0 * H_WEIGHT}

PARAFFINS = ["Ethane", "Propane", "N-butane", "N-hexane", "N-decane"]


class Formula(unittest.TestCase):
    def test_parse(self):
        self.assertEqual(dq.parse_formula("C2H6O"), {"C": 2.0, "H": 6.0, "O": 1.0})
        self.assertEqual(dq.parse_formula("He"), {"He": 1.0})
        self.assertIsNone(dq.parse_formula("C_{2}H_{6}"))
        self.assertIsNone(dq.parse_formula(""))

    def test_missing_element_is_not_applicable(self):
        self.assertIsNone(dq.check_molar_mass(44.0, "CO2", WEIGHTS))


class MolarMass(unittest.TestCase):
    def test_pass(self):
        for name in PARAFFINS:
            f = fluid(name)
            c = dq.check_molar_mass(f["mw"], f["formula"], WEIGHTS)
            self.assertTrue(c.ok, f"{name}: {c.detail}")

    def test_fail_wrong_unit(self):
        f = fluid("Propane")
        self.assertFalse(dq.check_molar_mass(f["mw"] * 1e-3, f["formula"], WEIGHTS).ok)  # kg/mol in a kg/kmol column

    def test_fail_wrong_formula(self):
        f = fluid("Propane")
        self.assertFalse(dq.check_molar_mass(f["mw"], "C3H6", WEIGHTS).ok)  # propylene's formula

    def test_fail_wrong_digit(self):
        f = fluid("N-decane")
        self.assertFalse(dq.check_molar_mass(f["mw"] + 1.0, f["formula"], WEIGHTS).ok)


class Omega(unittest.TestCase):
    def test_constants_are_those_of_the_engine(self):
        """The Lee-Kesler constants here are the ones in crates/components/src/hypo.rs (checked against the paper,
        DECISIONS D53); neither copy may drift."""
        with open(os.path.join(ROOT, "crates", "components", "src", "hypo.rs"), encoding="utf-8") as f:
            rust = f.read()
        body = rust[rust.index("fn lk_omega"):]
        body = body[:body.index("LK75)")]
        floats = lambda s: sorted(set(re.findall(r"\d+\.\d+", s.replace("_", ""))))  # noqa: E731
        rust_consts = [x for x in floats(body) if x not in ("0.8",)]
        py_body = inspect.getsource(dq.lee_kesler_omega).split('"""')[2]
        self.assertEqual(floats(py_body), rust_consts)
        self.assertEqual(len(rust_consts), 8)

    def test_pass(self):
        for name in PARAFFINS + ["Benzene", "Nitrogen", "Carbon dioxide" if fluid("Carbon dioxide")["tb"] else "Ethylene"]:
            f = fluid(name)
            c = dq.check_omega(f["omega"], f["tb"], f["tc"], f["pc"])
            self.assertTrue(c.ok, f"{name}: {c.detail}")

    def test_fail_pc_in_kpa(self):
        f = fluid("Propane")
        self.assertFalse(dq.check_omega(f["omega"], f["tb"], f["tc"], f["pc"] / 1e3).ok)

    def test_fail_tb_in_celsius(self):
        f = fluid("N-hexane")
        self.assertFalse(dq.check_omega(f["omega"], f["tb"] - 273.15, f["tc"], f["pc"]).ok)

    def test_fail_omega_of_another_compound(self):
        f = fluid("Propane")
        self.assertFalse(dq.check_omega(fluid("N-hexane")["omega"], f["tb"], f["tc"], f["pc"]).ok)

    def test_fail_tc_wrong_digit(self):
        f = fluid("N-butane")
        self.assertFalse(dq.check_omega(f["omega"], f["tb"], f["tc"] + 20.0, f["pc"]).ok)

    def test_not_applicable_without_tb(self):
        f = fluid("Propane")
        self.assertIsNone(dq.check_omega(f["omega"], None, f["tc"], f["pc"]))


class OmegaDefinition(unittest.TestCase):
    """The vapour pressure at 0.7 Tc is not in the table, so the fixture builds it from the definition."""

    @staticmethod
    def psat(omega, pc):
        return pc * 10.0 ** (-(1.0 + omega))

    def test_pass(self):
        f = fluid("Propane")
        self.assertTrue(dq.check_omega_definition(f["omega"], self.psat(f["omega"], f["pc"]), f["pc"]).ok)
        self.assertTrue(dq.check_omega_definition(f["omega"] + 0.003, self.psat(f["omega"], f["pc"]), f["pc"]).ok)  # rounding

    def test_fail_omega_of_another_fluid(self):
        """The case found in CoolProp 8.0.0 (DECISIONS D57, D58): it stores R134a's acentric factor for propylene
        glycol. The table now holds the definition value; the fixture puts R134a's back and both checks refuse it."""
        pg, r134a = fluid("Propylene glycol"), fluid("R134a")
        self.assertIn("D58", ROWS["Propylene glycol"]["omega_source"])
        self.assertAlmostEqual(pg["omega"], 0.7196, places=4)
        self.assertTrue(dq.check_omega(pg["omega"], pg["tb"], pg["tc"], pg["pc"]).ok)
        c = dq.check_omega(r134a["omega"], pg["tb"], pg["tc"], pg["pc"])
        self.assertFalse(c.ok, c.detail)
        self.assertFalse(dq.check_omega_definition(r134a["omega"], self.psat(pg["omega"], pg["pc"]), pg["pc"]).ok)

    def test_fail_pc_in_kpa(self):
        f = fluid("Propane")
        self.assertIsNone(dq.check_omega_definition(f["omega"], self.psat(f["omega"], f["pc"]), f["pc"] / 1e3))  # Psat above "Pc"
        self.assertFalse(dq.check_omega_definition(f["omega"], self.psat(f["omega"], f["pc"]), f["pc"] * 1e3).ok)

    def test_not_applicable_without_vapour_pressure(self):
        self.assertIsNone(dq.check_omega_definition(0.1, None, 4e6))


class Zc(unittest.TestCase):
    def test_pass(self):
        for name in PARAFFINS + ["Water", "Hydrogen", "Methanol"]:
            f = fluid(name)
            c = dq.check_zc(f["tc"], f["pc"], f["vc"])
            self.assertTrue(c.ok, f"{name}: {c.detail}")

    def test_fail_vc_per_kmol(self):
        f = fluid("Propane")
        self.assertFalse(dq.check_zc(f["tc"], f["pc"], f["vc"] * 1e3).ok)  # m3/kmol in a m3/mol column

    def test_fail_pc_in_bar(self):
        f = fluid("Propane")
        self.assertFalse(dq.check_zc(f["tc"], f["pc"] / 1e5, f["vc"]).ok)

    def test_fail_vc_of_another_compound(self):
        f = fluid("Methane")
        self.assertFalse(dq.check_zc(f["tc"], f["pc"], fluid("N-hexane")["vc"]).ok)


class H298(unittest.TestCase):
    def test_pass(self):
        for name in ["Methane", "Propane", "Water", "Carbon dioxide"]:
            f = fluid(name)
            self.assertEqual(f["cp_form"], "nasa9")
            c = dq.check_h298(f["cp_form"], f["cp_r"], f["cp"], f["hf"])
            self.assertTrue(c.ok, f"{name}: {c.detail}")

    def test_fail_heat_of_formation_in_kj(self):
        f = fluid("Methane")
        self.assertFalse(dq.check_h298(f["cp_form"], f["cp_r"], f["cp"], f["hf"] / 1e3).ok)

    def test_fail_heat_of_formation_of_another_compound(self):
        f = fluid("Methane")
        self.assertFalse(dq.check_h298(f["cp_form"], f["cp_r"], f["cp"], fluid("Ethane")["hf"]).ok)

    def test_fail_integration_constant(self):
        f = fluid("Propane")
        bad = copy.deepcopy(f["cp"])
        bad[0]["b"][0] *= 1.001
        self.assertFalse(dq.check_h298(f["cp_form"], f["cp_r"], bad, f["hf"]).ok)

    def test_not_applicable_to_the_sum_form(self):
        f = fluid("Neopentane")
        self.assertEqual(f["cp_form"], "sum")
        self.assertIsNone(dq.check_h298(f["cp_form"], f["cp_r"], f["cp"], -1.0))


class CpShape(unittest.TestCase):
    def shape(self, f, coeffs=None):
        return dq.check_cp_shape(f["cp_form"], f["cp_r"], coeffs if coeffs is not None else f["cp"], f["cp_tmin"], f["cp_tmax"])

    def test_pass(self):
        for name in ["Methane", "Propane", "Water", "Nitrogen", "Neopentane", "N-decane"]:
            c = self.shape(fluid(name))
            self.assertTrue(c.ok, f"{name}: {c.detail}")

    def test_fail_negative(self):
        f = fluid("Methane")
        bad = copy.deepcopy(f["cp"])
        bad[0]["a"][2] = -bad[0]["a"][2]  # sign of the constant term
        self.assertFalse(self.shape(f, bad).ok)

    def test_fail_jump_at_a_join(self):
        f = fluid("Propane")
        bad = copy.deepcopy(f["cp"])
        bad[1]["a"][2] *= 1.05
        c = self.shape(f, bad)
        self.assertFalse(c.ok)
        self.assertIn("join", c.detail)

    def test_fail_decreasing(self):
        f = fluid("Propane")
        bad = copy.deepcopy(f["cp"])
        bad[0]["a"][3] = -abs(bad[0]["a"][3]) * 3.0  # the linear term pulls Cp down
        self.assertFalse(self.shape(f, bad).ok)

    def test_fail_sum_form_wrong_exponent(self):
        f = fluid("Neopentane")
        bad = copy.deepcopy(f["cp"])
        self.assertTrue(bad["planck"], "fixture needs a Planck-Einstein term")
        bad["planck"][0][0] = -10.0 * abs(bad["planck"][0][0])
        self.assertFalse(self.shape(f, bad).ok)


class Grade(unittest.TestCase):
    OK = dq.Check("x", True, 0.0, "")
    BAD = dq.Check("x", False, 1.0, "")

    def test_grades(self):
        self.assertEqual(dq.grade(False, 1, 0, []), "")
        self.assertEqual(dq.grade(True, 1, 0, [self.OK, None]), "verified")
        self.assertEqual(dq.grade(True, 0, 0, [self.OK]), "single source")
        self.assertEqual(dq.grade(True, 1, 1, [self.OK]), "single source")   # a second source disagrees
        self.assertEqual(dq.grade(True, 2, 0, [self.BAD]), "single source")  # a failed check: never verified
        self.assertEqual(dq.grade(True, 2, 0, [self.OK], estimated=True), "estimated")
        for g in ("verified", "single source", "estimated"):
            self.assertIn(g, dq.GRADES)


class CommittedTable(unittest.TestCase):
    """The grades of the committed table are consistent with its own values."""

    def test_grade_columns(self):
        cols = [c for c in next(iter(ROWS.values())) if c.endswith("_grade")]
        self.assertEqual(len(cols), 10)  # tm_K added (D101)
        for name, r in ROWS.items():
            for c in cols:
                base = c[: -len("_grade")]
                if r[base]:
                    self.assertIn(r[c], dq.GRADES, f"{name} {c}")
                else:
                    self.assertEqual(r[c], "", f"{name} {c}")


if __name__ == "__main__":
    unittest.main()
