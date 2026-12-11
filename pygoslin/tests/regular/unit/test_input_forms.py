import sys
import csv
import re
import unittest
from pygoslin.parser.Parser import RegularParser
from pygoslin.tests.regular.paths import DATASETS_DIR
from pygoslin.domain.LipidFaBondType import LipidFaBondType

# Expected masses are pygoslin's for the same names.


class TestAnnotations(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    def test_trailing_letter_removed(self):
        result = self.parser.parse("SM(d18:1/22:0) (b)", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "SM 18:1;O2/22:0")
        self.assertEqual(result.annotations, ["(b)"])
        self.assertAlmostEqual(result.get_mass(), 786.6615, places=4)

    def test_annotation_does_not_rescue_bracket_without_lcb_prefix(self):
        # stripped, 'SM(40:2)' is still rejected (no m/d/t), so pygoslin handles the name
        self.assertIsNone(self.parser.parse("SM(40:2) (b)", raise_error=False))
        self.assertIsNone(self.parser.parse("SM(35:2) (a)", raise_error=False))

    def test_sn_bracket_removed(self):
        result = self.parser.parse("LPC(16:0) [sn1]", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "LPC 16:0")
        self.assertEqual(result.annotations, ["[sn1]"])

    def test_lipid_maps_brackets_kept(self):
        result = self.parser.parse("SM(d18:1/22:0)", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "SM 18:1;O2/22:0")
        self.assertEqual(result.annotations, [])

    def test_uppercase_letter_not_removed(self):
        # only a single lowercase letter counts as an annotation
        self.assertIsNone(self.parser.parse("PC 34:1 (A)", raise_error=False))


class TestEtherChains(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    def test_plasmanyl(self):
        result = self.parser.parse("PC O-16:0/18:1", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "PC O-16:0/18:1")
        self.assertEqual(result.lipid.fa_list[0].lipid_FA_bond_type, LipidFaBondType.ETHER_PLASMANYL)
        self.assertAlmostEqual(result.get_mass(), 745.5985, places=4)

    def test_plasmenyl(self):
        result = self.parser.parse("PC P-16:0/18:1", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "PC P-16:0/18:1")
        self.assertEqual(result.lipid.fa_list[0].lipid_FA_bond_type, LipidFaBondType.ETHER_PLASMENYL)
        self.assertAlmostEqual(result.get_mass(), 743.5829, places=4)


class TestDialectInput(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    def test_lipid_maps_cer(self):
        result = self.parser.parse("Cer(d18:1/16:0)", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "Cer 18:1;O2/16:0")
        self.assertEqual(result.dialect, "LipidMaps")
        self.assertAlmostEqual(result.get_mass(), 537.5121, places=4)

    def test_lipid_maps_pc(self):
        result = self.parser.parse("PC(16:0/18:1)", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "PC 16:0/18:1")
        self.assertEqual(result.dialect, "LipidMaps")

    def test_goslin_cer(self):
        result = self.parser.parse("Cer d18:1/16:0", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "Cer 18:1;O2/16:0")
        self.assertEqual(result.dialect, "Goslin")

    def test_lipid_maps_sp_bracket_needs_lcb_prefix(self):
        # LIPID MAPS sphingolipids in brackets need m/d/t; without it the regular parser
        # rejects the name and leaves it to pygoslin (SM(32:0) is listed in pygoslin's
        # lipidnames-invalid-01.txt, but its LipidMapsParser accepts it)
        for name in ["SM(40:2)", "SM(32:0)", "Cer(36:1)", "HexCer(42:2)"]:
            with self.subTest(name=name):
                self.assertIsNone(self.parser.parse(name, raise_error=False))
        result = self.parser.parse("SM(d18:1/22:0)")
        self.assertEqual(result.get_lipid_string(), "SM 18:1;O2/22:0")
        self.assertEqual(result.dialect, "LipidMaps")

    @unittest.skipUnless((DATASETS_DIR / "tri-dialect-bench.csv").exists(), "tri-dialect-bench.csv not included")
    def test_sm_32_0_labelled_lipid_maps_in_tri_dialect(self):
        with open(DATASETS_DIR / "tri-dialect-bench.csv", encoding="utf-8") as f:
            sources = {row["input"]: row["source"] for row in csv.DictReader(f)}
        self.assertEqual(sources["SM(32:0)"], "LipidMaps")
    @unittest.skipUnless((DATASETS_DIR / "tri-dialect-bench.csv").exists(), "tri-dialect-bench.csv not included")
    def test_no_sum_formulas_in_tri_dialect(self):
        # shorthand-test.csv has a sum-formula column; those cells are not lipid names
        with open(DATASETS_DIR / "tri-dialect-bench.csv", encoding="utf-8") as f:
            formulas = [row["input"] for row in csv.DictReader(f)
                        if re.match(r"^C\d+H\d+(?:[A-Z][a-z]?\d*)*$", row["input"])]
        self.assertEqual(formulas, [])


class TestSpaces(unittest.TestCase):
    # one space directly after the head group, as in the text scanner; none in the chain part

    def setUp(self):
        self.parser = RegularParser()

    def test_one_space_after_headgroup(self):
        self.assertEqual(self.parser.parse("PC 16:0/18:1", raise_error=False).get_lipid_string(), "PC 16:0/18:1")

    def test_no_space_after_headgroup(self):
        self.assertEqual(self.parser.parse("PC16:0/18:1", raise_error=False).get_lipid_string(), "PC 16:0/18:1")

    def test_headgroup_with_space_and_chain(self):
        self.assertEqual(self.parser.parse("ST 27:1;O", raise_error=False).get_lipid_string(), "ST 27:1;O")

    def test_two_spaces_after_headgroup(self):
        # from pygoslin's lipidnames-invalid.txt
        self.assertIsNone(self.parser.parse("DG  16:0-16:1", raise_error=False))
        self.assertIsNone(self.parser.parse("PC  16:0/18:1", raise_error=False))

    def test_space_around_separator(self):
        self.assertIsNone(self.parser.parse("PC 16:0 / 18:1", raise_error=False))
        self.assertIsNone(self.parser.parse("DG 16:0 -16:1", raise_error=False))

    def test_space_inside_number(self):
        self.assertIsNone(self.parser.parse("PC 1 6:0/18:1", raise_error=False))


if __name__ == '__main__':
    unittest.main()
