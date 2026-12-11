import sys
import os
import unittest
from pygoslin.parser.Parser import RegularParser


class TestPhospholipidHandlers(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    # ===== SNPosition vs Molecular Species =====
    def test_sn_position_vs_molecular_species(self):
        """sn-position (/) and molecular species (_) should produce different outputs"""
        sn_pos = self.parser.parse("PC 16:0/18:1;O", raise_error=False)
        mol_species = self.parser.parse("PC 16:0_18:1;O", raise_error=False)
        sn_output = sn_pos.get_lipid_string()
        mol_output = mol_species.get_lipid_string()
        self.assertNotEqual(sn_output, mol_output)

    # ===== LYSO FORMS (1 chain, no delimiter variants) =====
    # LPC
    def test_lpc_valid_single_chain(self):
        """LPC with 1 chain (species level) should pass"""
        result = self.parser.parse("LPC 16:0;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_lpc_invalid_two_real_chains(self):
        """LPC with 2 real chains should fail (lyso can't have delimiter with 2nd real chain)"""
        result = self.parser.parse("LPC 16:0/18:1;O", raise_error=False)
        self.assertIsNone(result)

    def test_lpc_valid_sn_with_zero_chain(self):
        """LPC sn-position: 1 real chain + 0:0 placeholder is allowed"""
        result = self.parser.parse("LPC 16:0/0:0", raise_error=False)
        self.assertIsNotNone(result)


    # LPS
    def test_lps_valid_single_chain(self):
        """LPS with 1 chain (species level) should pass"""
        result = self.parser.parse("LPS 16:0;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_lps_invalid_two_real_chains(self):
        """LPS with 2 real chains should fail"""
        result = self.parser.parse("LPS 16:0/18:1;O", raise_error=False)
        self.assertIsNone(result)

    # BPA: same lipid as BMP, not a lyso form; pygoslin has no BPA class and rejects it
    def test_bpa_single_chain_rejected(self):
        """BPA is not a known head group, so it is rejected like in pygoslin"""
        result = self.parser.parse("BPA 16:0;O", raise_error=False)
        self.assertIsNone(result)

    def test_bpa_invalid_two_real_chains(self):
        """BPA with 2 real chains should fail"""
        result = self.parser.parse("BPA 16:0/18:1;O", raise_error=False)
        self.assertIsNone(result)

    # ===== STANDARD FORMS (1 chain species level, 2 chains with delimiter) =====
    # PC
    def test_pc_valid_species_level(self):
        """PC at species level (1 chain, no delimiter) should pass"""
        result = self.parser.parse("PC 16:0;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_pc_valid_two_chains_sn_pos(self):
        """PC with 2 chains (sn-position /) should pass"""
        result = self.parser.parse("PC 16:0/18:1;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_pc_valid_two_chains_mol_species(self):
        """PC with 2 chains (molecular species _) should pass"""
        result = self.parser.parse("PC 16:0_18:1;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_pc_invalid_three_chains(self):
        """PC with 3 chains should fail"""
        result = self.parser.parse("PC 16:0/18:1/20:4;O", raise_error=False)
        self.assertIsNone(result)

    # PE
    def test_pe_valid_species_level(self):
        """PE at species level (1 chain) should pass"""
        result = self.parser.parse("PE 16:0;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_pe_valid_two_chains_sn_pos(self):
        """PE with 2 chains (sn-position) should pass"""
        result = self.parser.parse("PE 16:0/18:1;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_pe_valid_two_chains_mol_species(self):
        """PE with 2 chains (molecular species) should pass"""
        result = self.parser.parse("PE 16:0_18:1;O", raise_error=False)
        self.assertIsNotNone(result)


    # BMP
    def test_bmp_valid_two_chains(self):
        """BMP with 2 chains should pass"""
        result = self.parser.parse("BMP 16:0/0:0/18:1/0:0", raise_error=False)
        self.assertIsNotNone(result)

    # ===== LCL (1 chain species level, 3 chains with delimiter) =====
    def test_lcl_valid_species_level(self):
        """LCL at species level (1 chain) should pass"""
        result = self.parser.parse("LCL 18:1;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_lcl_invalid_three_chains(self):
        """LCL with 3 chains should not pass because in sn pos 1 pos is empty"""
        result = self.parser.parse("LCL 18:1/18:1/18:1", raise_error=False)
        self.assertIsNone(result)

    def test_lcl_valid_three_chains(self):
        """LCL with 3 chains should pass"""
        result = self.parser.parse("LCL 18:1/18:1/0:0/18:1", raise_error=False)
        self.assertIsNotNone(result)

    def test_lcl_invalid_two_chains(self):
        """LCL with 2 chains should fail"""
        result = self.parser.parse("LCL 18:1/18:1", raise_error=False)
        self.assertIsNone(result)

    def test_lcl_invalid_four_chains(self):
        """LCL with 4 chains should fail"""
        result = self.parser.parse("LCL 18:1/18:1/18:1/18:1", raise_error=False)
        self.assertIsNone(result)

    # ===== CL (1 chain species level, 4 chains with delimiter) =====
    def test_cl_valid_species_level(self):
        """CL at species level (1 chain) should pass"""
        result = self.parser.parse("CL 18:1;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_cl_valid_four_chains_mol_species(self):
        """CL with 4 chains (molecular species) should pass"""
        result = self.parser.parse("CL 18:1_18:1_18:1_18:1", raise_error=False)
        self.assertIsNotNone(result)

    def test_cl_invalid_three_chains(self):
        """CL with 3 chains should fail"""
        result = self.parser.parse("CL 18:1/18:1/18:1", raise_error=False)
        self.assertIsNone(result)


class TestPhosphoinositolPhosphates(unittest.TestCase):
    # PIP, PIP2, PIP3: two chains like PI; seven valid phosphate positions, output in Shorthand2020 spelling

    def setUp(self):
        self.parser = RegularParser()

    def string(self, name):
        result = self.parser.parse(name, raise_error=False)
        return result.get_lipid_string() if result else None

    def test_without_position(self):
        self.assertEqual(self.string("PIP 16:0/18:1"), "PIP 16:0/18:1")
        self.assertEqual(self.string("PIP2 16:0_18:1"), "PIP2 16:0_18:1")
        self.assertEqual(self.string("PIP3 34:1"), "PIP3 34:1")

    def test_pip1_is_pip(self):
        self.assertEqual(self.string("PIP1 16:0/18:1"), "PIP 16:0/18:1")

    def test_longest_match_takes_position(self):
        # PIP2(3',5') has to win over PIP2, PIP and PI
        result = self.parser.parse("PIP2(3',5') 16:0/18:1", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "PIP2(3',5') 16:0/18:1")
        self.assertEqual(result.headgroup, "PIP2(3',5')")

    def test_all_seven_positions(self):
        for hg in ("PIP(3')", "PIP(4')", "PIP(5')", "PIP2(3',4')", "PIP2(3',5')",
                   "PIP2(4',5')", "PIP3(3',4',5')"):
            with self.subTest(hg=hg):
                self.assertEqual(self.string(f"{hg} 16:0/18:1"), f"{hg} 16:0/18:1")

    def test_prime_input_normalised(self):
        self.assertEqual(self.string("PIP2(3′,5′) 16:0/18:1"), "PIP2(3',5') 16:0/18:1")

    def test_goslin_square_brackets(self):
        result = self.parser.parse("PIP2[3',5'] 16:0-18:1", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "PIP2(3',5') 16:0_18:1")
        self.assertEqual(result.dialect, "Goslin")

    def test_lipid_maps_keeps_position(self):
        result = self.parser.parse("PIP[3'](16:0/18:1)", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "PIP(3') 16:0/18:1")
        self.assertEqual(result.dialect, "LipidMaps")

    def test_invalid_positions_fail(self):
        for name in ("PIP(3',4') 16:0/18:1", "PIP2(3') 16:0/18:1", "PIP2(5',3') 16:0/18:1",
                     "PIP(3) 16:0/18:1", "PIP[6'](16:0/18:1)", "PIP2[5',3'](16:0/18:1)"):
            with self.subTest(name=name):
                self.assertIsNone(self.parser.parse(name, raise_error=False))

    def test_ether_as_for_pi(self):
        self.assertEqual(self.string("PIP O-16:0/18:1"), "PIP O-16:0/18:1")
        self.assertEqual(self.string("PIP2-P 16:0/18:1"), "PIP2 P-16:0/18:1")
        self.assertEqual(self.string("PIP(3') O-16:0/18:1"), "PIP(3') O-16:0/18:1")

    def test_no_lyso_and_two_chains_at_most(self):
        self.assertIsNone(self.parser.parse("LPIP 16:0", raise_error=False))
        self.assertIsNone(self.parser.parse("PIP 16:0/18:1/20:4", raise_error=False))

    def test_mass_matches_pygoslin(self):
        # pygoslin ShorthandParser: 996.4741
        self.assertAlmostEqual(self.parser.parse("PIP2(3',5') 16:0/18:1", raise_error=False).get_mass(), 996.4741, places=4)



if __name__ == '__main__':
    unittest.main()