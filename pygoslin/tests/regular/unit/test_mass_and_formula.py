import sys
import os
import unittest
from pygoslin.parser.Parser import RegularParser


class TestMassAndFormula(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    def test_mass_pc_18_0_18_0(self):
        result = self.parser.parse("PC 18:0/18:0", raise_error=False)
        mass = result.get_mass()
        expected_mass = 789.624756
        self.assertAlmostEqual(mass, expected_mass, places=2)

    def test_mass_mipc_20_0_18_0_o(self):
        result = self.parser.parse("MIPC 20:0/18:0;O", raise_error=False)
        mass = result.get_mass()
        expected_mass = 1015.657238          
        self.assertAlmostEqual(mass, expected_mass, places=2)

    def test_mass_mipc_20_0_18_0_no_oxygen(self):    
        result = self.parser.parse("MIPC 20:0/18:0", raise_error=False)
        mass = result.get_mass()
        self.assertAlmostEqual(mass, 999.662324, places=2)

    def test_mass_differs_with_oxygen(self):
        result_without = self.parser.parse("MIPC 20:0/18:0", raise_error=False)
        result_with = self.parser.parse("MIPC 20:0/18:0;O", raise_error=False)      
        mass_without = result_without.get_mass()
        mass_with = result_with.get_mass()
        self.assertNotEqual(mass_without, mass_with)


    def test_formula_mipc_20_0_18_0_o(self):
        result = self.parser.parse("MIPC 20:0/18:0;O", raise_error=False) 
        lipid_string = result.get_sum_formula()
        expected_lipid_string = "C50H98NO17P"
        self.assertEqual(lipid_string, expected_lipid_string)


if __name__ == '__main__':
    unittest.main()