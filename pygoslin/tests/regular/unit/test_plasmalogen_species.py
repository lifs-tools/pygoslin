import sys
import unittest
from pygoslin.parser.Parser import RegularParser
from pygoslin.parser.Parser import ShorthandParser


class TestPlasmalogenSpeciesLevel(unittest.TestCase):
    """At species level pygoslin writes a plasmalogen P-n:m as O-n:(m+1).
    Lyso classes (one fatty-acyl position) and written chains (_ or /) keep P-."""

    @classmethod
    def setUpClass(cls):
        cls.ours, cls.ref = RegularParser(), ShorthandParser()

    def check(self, name, expected):
        ours = self.ours.parse(name)
        ref = self.ref.parse(name)
        self.assertEqual(ours.get_lipid_string(), expected)
        self.assertAlmostEqual(ours.get_mass(), ref.get_mass(), places=6)
        self.assertEqual(ours.get_sum_formula(), ref.get_sum_formula())
        # the pygoslin object behind the string is unchanged (e.g. still 'PE-P', not 'PE-O')
        self.assertEqual(ours.get_extended_class(), ref.get_extended_class())
        return ref

    def test_species_level_becomes_o(self):
        cases = [("PE P-36:1", "PE O-36:2"),
                 ("DG P-34:1", "DG O-34:2"),
                 ("CL P-72:4", "CL O-72:5"),
                 ("PC P-34:1;O", "PC O-34:2;O")]
        for name, expected in cases:
            with self.subTest(name=name):
                ref = self.check(name, expected)
                self.assertEqual(expected, ref.get_lipid_string())

    def test_lyso_and_written_chains_keep_p(self):
        for name in ["LPE P-18:0", "LPA P-16:0", "PC P-16:0/18:1"]:
            with self.subTest(name=name):
                ref = self.check(name, name)
                self.assertEqual(name, ref.get_lipid_string())

    def test_molecular_species_keeps_p(self):
        # our own string; pygoslin writes this one as PC P-16:0/18:1
        self.check("PC P-16:0_18:1", "PC P-16:0_18:1")


if __name__ == '__main__':
    unittest.main()
