"""MEA's ideal-gas Cp from Herrig (2018): the c0 misprint of Table D.1 (owner's ruling, D88).

Copyright (c) 2026 Hazem ElMancy. Licensed under the Apache License, Version 2.0 (see LICENSE).
"""
import os
import sys
import unittest

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import herrig_mea as h  # noqa: E402


class HerrigMea(unittest.TestCase):
    def test_cp0_at_298(self):
        # cp0 / R = 4.0 + the two Planck-Einstein terms, R = 8.3144598 (Table 5.6): 83.81 J/(mol K).
        self.assertAlmostEqual(h.cp0(298.15), 83.81, delta=0.01)

    def test_reference_state_gives_table_d1(self):
        # h = 0, s = 0 for the saturated liquid at the normal boiling point (pp. 18 and 103): with c0 = 4.0 (a ln tau
        # coefficient of 3.0) the recomputed a1, a2 equal Table D.1's to 1e-6; the printed c0 = 3.0 misses by 0.6.
        a1, a2, rho = h.reference_constants(4.0)
        self.assertAlmostEqual(a1, h.TABLE_A1, delta=1e-6)
        self.assertAlmostEqual(a2, h.TABLE_A2, delta=1e-6)
        self.assertAlmostEqual(rho / 1e3, 14.499, delta=0.001)  # Table 5.6, mol/dm3
        b1, b2, _ = h.reference_constants(3.0)
        self.assertGreater(abs(b1 - h.TABLE_A1), 0.5)
        self.assertGreater(abs(b2 - h.TABLE_A2), 0.5)


if __name__ == "__main__":
    unittest.main()
