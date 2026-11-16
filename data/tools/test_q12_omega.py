"""Checks of data/tools/q12_omega.py against the papers' own printed values (owner's digest, 2026-11-15)."""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import q12_omega as q  # noqa: E402


class Q12Omega(unittest.TestCase):
    def test_mdea_equation_reproduces_its_table(self):
        # VonNiederhausern 2006: the ends of the fitted range against the measured points (98.69, 3968 kPa).
        self.assertAlmostEqual(q.mdea_p(519.7) / 1e3, 98.69, delta=0.2)
        self.assertAlmostEqual(q.mdea_p(738.4) / 1e3, 3968.0, delta=5.0)

    def test_cs2_equation(self):
        # Seshadri 1968 eq. 1: about 1 atm at the normal boiling point (about 319.4 K); 78.56 atm at Tc, within the
        # paper's stated 0.9 % of its Pc of 78.0 atm.
        self.assertAlmostEqual(q.cs2_p(319.4) / q.ATM, 1.009, delta=0.002)
        self.assertLess(abs(q.cs2_p(552.16) / (78.0 * q.ATM) - 1.0), 0.009)

    def test_sulfolane_equation_is_one_at_tc(self):
        self.assertAlmostEqual(q.sulfolane_p(q.SULFOLANE_TC), q.SULFOLANE_PC, delta=1e-6 * q.SULFOLANE_PC)

    def test_omegas(self):
        # The owner's session values; Steele 1997 prints 0.5234 for sulfolane.
        want = {"Methyl diethanolamine": 0.6284, "Sulfolane": 0.5234, "Carbon disulfide": 0.1173}
        for name, _, _, tc, pc, p_of, _, _ in q.COMPOUNDS:
            self.assertAlmostEqual(q.omega(p_of, tc, pc), want[name], delta=6e-5, msg=name)


    def test_ambrose_walton_transcription(self):
        # Every legible printed omega of Table 1 (17 rows; the owner counted 16) from its own row's equation, Tc and pc (the paper's rounding, 3 decimals).
        import csv
        with open(os.path.join(q.ROOT, "data", "literature", "ambrose-walton-1989-table1.csv"), encoding="utf-8") as fh:
            rows = list(csv.DictReader(fh))
        legible = 0
        for r in rows:
            printed = r["omega printed"]
            if "?" in printed:
                continue
            tc, pc = float(r["Tc [K] (A&W)"]), float(r["pc [MPa] (A&W)"]) * 1e6
            p = q.wagner(tc, pc, float(r["a"]), float(r["b"]), float(r["c"]), float(r["d"]))
            self.assertAlmostEqual(q.omega(p, tc, pc), float(printed), delta=5.1e-4, msg=r["alkane"])
            legible += 1
        self.assertEqual(legible, 17)

    def test_normal_boiling_points_replace_wikidata(self):
        # D81 ruling 3: the shipped Tb of n-C13, n-C14, n-C16 is the Ambrose-Walton equation at 101.325 kPa; it
        # equals the owner's transcribed "Tb from eq." column to its printed 0.01 K, and the override file holds it.
        import csv
        aw = q.ambrose_walton()
        printed = {r["alkane"]: float(r["Tb from eq. [K]"]) for r in csv.DictReader(open(os.path.join(
            q.ROOT, "data", "literature", "ambrose-walton-1989-table1.csv"), encoding="utf-8"))}
        shipped = {r["name"]: float(r["value"]) for r in csv.DictReader(open(os.path.join(
            q.ROOT, "data", "literature", "critical-overrides.csv"), encoding="utf-8")) if r["column"] == "tb_K"}
        for key, name in (("tridecane", "N-tridecane"), ("tetradecane", "N-tetradecane"), ("hexadecane", "N-hexadecane")):
            tb = q.normal_boiling_point(q.wagner(*aw[key]), 300.0, aw[key][0] - 1.0)
            self.assertAlmostEqual(tb, printed[key], delta=0.006)
            self.assertAlmostEqual(shipped[name], tb, delta=1e-9)

    def test_normal_boiling_points_from_the_papers(self):
        # D84 (owner's ruling 4): each value is its paper's own equation at 101.325 kPa, as shipped.
        import csv
        shipped = {r["name"]: float(r["value"]) for r in csv.DictReader(open(os.path.join(
            q.ROOT, "data", "literature", "critical-overrides.csv"), encoding="utf-8")) if r["column"] == "tb_K"}
        aw = q.ambrose_walton()
        cases = {
            "N-eicosane": (q.wagner(*aw["eicosane"]), 400.0, aw["eicosane"][0] - 1.0),
            "1,3-butadiene": (q.butadiene_p, 200.0, 300.0),
            "Methylcyclopentane": (q.antoine(*q.WILLINGHAM["Methylcyclopentane"][:3]), 300.0, 400.0),
            "Methylcyclohexane": (q.antoine(*q.WILLINGHAM["Methylcyclohexane"][:3]), 300.0, 420.0),
        }
        for name, (p, lo, hi) in cases.items():
            tb = q.normal_boiling_point(p, lo, hi)
            self.assertAlmostEqual(p(tb), 101325.0, delta=1e-6)
            self.assertAlmostEqual(shipped[name], tb, delta=1e-9, msg=name)
        # Willingham's Antoine Tb: within their measured range, and 71.81 C / 100.93 C.
        self.assertAlmostEqual(shipped["Methylcyclopentane"] - 273.15, 71.81, delta=0.01)
        self.assertAlmostEqual(shipped["Methylcyclohexane"] - 273.15, 100.93, delta=0.01)

    def test_butadiene_equation(self):
        # Scott et al. 1945 Eq. 4: 1 atm at the paper's normal boiling point; about the IUPAC pc at its Tc.
        self.assertAlmostEqual(q.butadiene_p(268.74) / 1e3, 101.30, delta=0.01)
        self.assertAlmostEqual(q.butadiene_p(425.0) / 1e6, 4.311, delta=0.001)

    def test_willingham_method_against_reference_eos(self):
        # The constrained Wagner fit on the same paper's cyclohexane, benzene and toluene, with the database's Tc and
        # pc (CoolProp's reference equations), against the database's omega: within 0.001.
        import re
        for name in ["Cyclohexane", "Benzene", "Toluene"]:
            with open(os.path.join(q.ROOT, "data", "compounds", name.lower() + ".toml"), encoding="utf-8") as fh:
                text = fh.read()
            val = lambda k: float(re.search(rf"\[{k}\]\nvalue = ([-0-9.e]+)", text).group(1))
            tc, pc, w = val("tc"), val("pc"), val("omega")
            ours = q.omega(q.willingham_p(name, tc, pc), tc, pc)
            self.assertAlmostEqual(ours, w, delta=1e-3, msg=f"{name}: {ours} against {w}")

    def test_v2_omegas(self):
        # The owner's session values (digest v2, Q12 addenda 3 and 4).
        want = {"N-tridecane": 0.6183, "N-tetradecane": 0.6435, "N-hexadecane": 0.7180, "N-eicosane": 0.8651,
                "1,3-butadiene": 0.1961, "Methylcyclopentane": 0.2313, "Methylcyclohexane": 0.2371}
        for name, _, _, tc, pc, p_of, _ in q.v2_compounds():
            self.assertAlmostEqual(q.omega(p_of, tc, pc), want[name], delta=6e-5, msg=name)


if __name__ == "__main__":
    unittest.main()
