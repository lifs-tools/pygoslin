import sys
import unittest
from pygoslin.parser.Parser import RegularParser
from pygoslin.domain.LipidFaBondType import LipidFaBondType


class TestSphingolipidHandlers(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()


    def test_spb_parsing(self):
        """SPB with single chain"""
        result = self.parser.parse("SPB 18:1;O2", raise_error=False)
        self.assertIsNotNone(result)

    def test_cer_parsing(self):
        """Cer with LCB + FA"""
        result = self.parser.parse("Cer 18:1;O2/16:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_sm_parsing(self):
        """SM with LCB + FA"""
        result = self.parser.parse("SM 18:1;O2/16:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_hexcer_parsing(self):
        """HexCer with LCB + FA"""
        result = self.parser.parse("HexCer 18:1;O2/16:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_gm3_parsing(self):
        """GM3 with LCB + FA"""
        result = self.parser.parse("GM3 18:1;O2/16:0", raise_error=False)
        self.assertIsNotNone(result)


    def test_cer_output_preserves_chains(self):
        """Output should contain both chains"""
        result = self.parser.parse("Cer 18:1;O2/16:0", raise_error=False)
        output = result.get_lipid_string()
        self.assertIn("18:1", output)
        self.assertIn("16:0", output)

    def test_cer_output_preserves_oxygen(self):
        """Output should preserve oxygen notation"""
        result = self.parser.parse("Cer 18:1;O2/16:0;O", raise_error=False)
        output = result.get_lipid_string()
        self.assertIn("O", output)

    def test_sm_output_preserves_headgroup(self):
        """Output should contain correct headgroup"""
        result = self.parser.parse("SM 18:1;O2/18:0", raise_error=False)
        output = result.get_lipid_string()
        self.assertIn("SM", output)

    # LCB vs FA Registration 

    def test_cer_lcb_exception_registered(self):
        """Cer first chain should have LCB_EXCEPTION bond type"""
        result = self.parser.parse("Cer 18:1;O2/16:0", raise_error=False)
        self.assertIsNotNone(result)
        if result and result.lipid and len(result.lipid.fa_list) > 0:
            lcb = result.lipid.fa_list[0]
            self.assertEqual(lcb.lipid_FA_bond_type, LipidFaBondType.LCB_EXCEPTION)
            self.assertEqual(lcb.name, "LCB")

    def test_cer_fa_ester_registered(self):
        """Cer second chain should be regular ESTER fatty acid"""
        result = self.parser.parse("Cer 18:1;O2/16:0", raise_error=False)
        self.assertIsNotNone(result)
        if result and result.lipid and len(result.lipid.fa_list) > 1:
            fa = result.lipid.fa_list[1]
            self.assertEqual(fa.lipid_FA_bond_type, LipidFaBondType.ESTER)
            self.assertTrue(fa.name.startswith("FA"))

    def test_sm_lcb_regular_registered(self):
        """SM first chain should have LCB_REGULAR bond type"""
        result = self.parser.parse("SM 18:1;O2/18:0", raise_error=False)
        self.assertIsNotNone(result)
        if result and result.lipid and len(result.lipid.fa_list) > 0:
            lcb = result.lipid.fa_list[0]
            self.assertEqual(lcb.lipid_FA_bond_type, LipidFaBondType.LCB_REGULAR)
            self.assertEqual(lcb.name, "LCB")


class TestLongChainBaseOneChain(unittest.TestCase):
    # a long-chain base is only the base; with an N-acyl chain it is a ceramide

    def setUp(self):
        self.parser = RegularParser()

    def test_spb_one_chain(self):
        self.assertEqual(self.parser.parse("SPB 17:1;O2", raise_error=False).get_lipid_string(), "SPB 17:1;O2")

    def test_lcb_goslin_one_chain(self):
        self.assertEqual(self.parser.parse("LCB 17:1;2", raise_error=False).get_lipid_string(), "SPB 17:1;O2")

    def test_lcb_two_chains_fails(self):
        # from pygoslin's lipidnames-invalid.txt
        self.assertIsNone(self.parser.parse("LCB 17:1;2/6:0", raise_error=False))

    def test_spb_two_chains_fails(self):
        self.assertIsNone(self.parser.parse("SPB 17:1;O2/6:0", raise_error=False))

    def test_spbp_lcbp_two_chains_fail(self):
        self.assertIsNone(self.parser.parse("SPBP 18:1;O2/16:0", raise_error=False))
        self.assertIsNone(self.parser.parse("LCBP 18:1;2/16:0", raise_error=False))

    def test_other_base_names_two_chains_fail(self):
        for name in ("SPH", "Sph", "So", "Sa", "SPA", "S1P", "SIP", "SPH-P", "Sa1P"):
            with self.subTest(name=name):
                self.assertIsNone(self.parser.parse(f"{name} 18:1;O2/16:0", raise_error=False))

    def test_placeholder_is_not_a_chain(self):
        # pygoslin's ShorthandParser accepts this as SPB 18:1;O2
        self.assertIsNotNone(self.parser.parse("SPB 18:1;O2/0:0", raise_error=False))



if __name__ == '__main__':
    unittest.main()
