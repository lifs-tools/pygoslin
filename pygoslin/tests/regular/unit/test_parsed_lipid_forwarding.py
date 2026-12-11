import copy
import pickle
import sys
import unittest

from pygoslin.parser.Parser import RegularParser
from pygoslin.parser.Parser import ShorthandParser
from pygoslin.domain.LipidAdduct import LipidAdduct
from pygoslin.domain.LipidLevel import LipidLevel
from pygoslin.parser.RegularParser.ParsedLipid import _FORWARDED

# names that are NOT in the known-differences list (same string in both parsers)
NAMES = ["PC 16:0/18:1", "PE O-18:0/20:4", "Cer 18:1;O2/16:0", "TG 16:0_18:1_18:2",
         "SM 36:1;O2", "ST 27:1;O", "CL 18:1/18:1/18:1/18:1"]


class TestForwarding(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.ours = RegularParser()
        cls.ref = ShorthandParser()

    def test_same_as_pygoslin(self):
        for name in NAMES:
            p, r = self.ours.parse(name, raise_error=False), self.ref.parse(name)
            with self.subTest(name=name):
                self.assertAlmostEqual(p.get_mass(), r.get_mass(), places=6)
                self.assertEqual(p.get_sum_formula(), r.get_sum_formula())
                self.assertEqual(p.get_elements(), r.get_elements())
                self.assertEqual(p.get_extended_class(), r.get_extended_class())
                self.assertEqual(p.get_lipid_fragment_string(), r.get_lipid_fragment_string())
                self.assertEqual(p.lipid.info.level, r.lipid.info.level)
                for level in (LipidLevel.CATEGORY, LipidLevel.CLASS, LipidLevel.SPECIES):
                    self.assertEqual(p.get_lipid_string(level), r.get_lipid_string(level))

    def test_all_forwarded_names_reachable(self):
        p = self.ours.parse("PC 16:0/18:1", raise_error=False)
        for name in _FORWARDED:
            with self.subTest(name=name):
                self.assertTrue(hasattr(p, name))

    def test_unknown_name_does_not_translate(self):
        p = self.ours.parse("PC 16:0/18:1", raise_error=False)
        self.assertFalse(hasattr(p, "nonsense"))
        self.assertFalse(p._adduct_built)          # no pygoslin object was built

    def test_own_string_does_not_translate(self):
        p = self.ours.parse("PC 16:0/18:1", raise_error=False)
        p.get_lipid_string()
        self.assertFalse(p._adduct_built)

    def test_copy_and_pickle(self):
        p = self.ours.parse("PC 16:0/18:1", raise_error=False)
        mass = self.ref.parse("PC 16:0/18:1").get_mass()
        for clone in (copy.copy(p), copy.deepcopy(p), pickle.loads(pickle.dumps(p))):
            with self.subTest(kind=type(clone).__name__):
                self.assertEqual(clone.get_lipid_string(), "PC 16:0/18:1")
                self.assertAlmostEqual(clone.get_mass(), mass, places=6)

    def test_sort_fatty_acyl_chains_runs(self):
        p = self.ours.parse("PC 18:1_16:0", raise_error=False)
        mass = p.get_mass()
        p.sort_fatty_acyl_chains()                 # mutates the pygoslin object
        self.assertAlmostEqual(p.get_mass(), mass, places=6)


if __name__ == "__main__":
    unittest.main()