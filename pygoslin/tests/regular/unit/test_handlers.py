import sys
import os
import unittest
from pygoslin.parser.Parser import RegularParser


class TestHandlers(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    def test_sn_position_vs_molecular_species(self):
        """sn-position (/) and molecular species (_) should produce different outputs"""
        sn_pos = self.parser.parse("PC 16:0/18:1;O", raise_error=False)
        mol_species = self.parser.parse("PC 16:0_18:1;O", raise_error=False)
        sn_output = sn_pos.get_lipid_string()
        mol_output = mol_species.get_lipid_string()    
        self.assertNotEqual(sn_output, mol_output) 

    def test_delimiter_sn_position_notation(self):
        """sn-position (/) should be valid for all applicable classes"""
        pc = self.parser.parse("PC 16:0/18:1;O", raise_error=False)
        dg = self.parser.parse("DG 16:0/0:0/18:1;O", raise_error=False)
        self.assertIsNotNone(pc)
        self.assertIsNotNone(dg)

    def test_delimiter_molecular_species_notation(self):
        """Molecular species (_) should be valid for all applicable classes"""
        pc = self.parser.parse("PC 16:0_18:1;O", raise_error=False)
        cl = self.parser.parse("CL 18:1_18:1_18:1_18:1", raise_error=False)
        dg = self.parser.parse("DG 16:0_18:1;O", raise_error=False)
        self.assertIsNotNone(pc)
        self.assertIsNotNone(cl)
        self.assertIsNotNone(dg)


    def test_minimum_carbon_constraint_across_types(self):
        """All chains must have at least 2 carbons, regardless of lipid type"""
        pc_fail = self.parser.parse("PC 16:0/1:0", raise_error=False)
        mg_fail = self.parser.parse("MG 1:0", raise_error=False)
        tg_fail = self.parser.parse("TG 16:0/18:1/1:0", raise_error=False)
        self.assertIsNone(pc_fail)
        self.assertIsNone(mg_fail)
        self.assertIsNone(tg_fail)

    def test_invalid_headgroup_all_handlers(self):
        """Invalid headgroups should fail"""
        result = self.parser.parse("INVALIDHEADGROUP 16:0/18:1", raise_error=False)
        self.assertIsNone(result)

    def test_output_preserves_oxygen_notation(self):
        """Output should preserve oxygen notation from input"""
        pc = self.parser.parse("PC 16:0/18:1;O2", raise_error=False)
        output = pc.get_lipid_string()
        self.assertIn("O", output)




if __name__ == '__main__':
    unittest.main()