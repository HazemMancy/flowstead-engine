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


if __name__ == "__main__":
    unittest.main()
