import sys
import os
import unittest
from pygoslin.parser.Parser import RegularParser


class TestGlycerolipidHandlers(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    """MG"""
    def test_mg_multiple_chains_fails(self):
        result = self.parser.parse("MG 16:0/18:1/0:0", raise_error=False)
        self.assertIsNone(result)  

    def test_mg_single_chain(self):
        result = self.parser.parse("MG 16:0/0:0/0:0", raise_error=False)
        self.assertIsNotNone(result)  
       
    def test_mg_molecular_with_placeholders(self):
        # pygoslin ShorthandParser accepts this -> MG 16:0
        result = self.parser.parse("MG 16:0_0:0_0:0", raise_error=False)
        self.assertIsNotNone(result)  

    """DG"""
    def test_dg_two_chains(self):
        result = self.parser.parse("DG 16:0/0:0/18:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_dg_single_chain_fail(self):
        result = self.parser.parse("DG 16:0/0:0/0:0", raise_error=False)
        self.assertIsNone(result)

    def test_dg_three_chains_fails(self):
        result = self.parser.parse("DG 16:0/14:0/18:0", raise_error=False)
        self.assertIsNone(result)

    def test_dg_two_chains_mol_pos(self):
        result = self.parser.parse("DG 16:0_18:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_dg_single_chains_mol_pos_fail(self):
        result = self.parser.parse("DG 16:0_0:0", raise_error=False)
        self.assertIsNone(result)

    def test_dg_molecular_with_placeholder(self):
        result = self.parser.parse("DG 16:0_0:0_18:1", raise_error=False)
        self.assertIsNotNone(result)
        self.assertEqual(result.dialect, "LipidMaps")


    """TG"""
    def test_tg_single_chain_fail(self):
        result = self.parser.parse("TG 16:0/0:0/0:0", raise_error=False)
        self.assertIsNone(result)

    def test_tg_three_chains(self):
        result = self.parser.parse("TG 16:0/14:0/18:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_tg_two_chains_mol_pos_fail(self):
        result = self.parser.parse("TG 16:0_18:0", raise_error=False)
        self.assertIsNone(result)

    def test_tg_three_chains_mol_pos(self):        
        result = self.parser.parse("TG 16:0_14:0_18:1", raise_error=False)
        self.assertIsNotNone(result)

    def test_tg_species_level(self):        
        result = self.parser.parse("TG 16:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_tg_three_chains_mol_pos_fail(self):        
        result = self.parser.parse("TG 16:0_0:0_18:1", raise_error=False)
        self.assertIsNone(result)

    def test_triacylglycerol_three_chains(self):
        result = self.parser.parse("TG 16:0/18:1/20:4", raise_error=False)
        output = result.get_lipid_string()
        self.assertIn("16:0", output)
        self.assertIn("18:1", output)
        self.assertIn("20:4", output)


if __name__ == '__main__':
    unittest.main()