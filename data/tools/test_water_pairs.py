import importlib.util, os, unittest

_p = os.path.join(os.path.dirname(__file__), "..", "..", "validation", "literature", "water-pairs", "check_water_pairs.py")
_s = importlib.util.spec_from_file_location("check_water_pairs", _p)
_m = importlib.util.module_from_spec(_s)
_s.loader.exec_module(_m)


class WaterPairData(unittest.TestCase):
    def test_transcriptions(self):
        self.assertEqual(_m.check(), [])


if __name__ == "__main__":
    unittest.main()
