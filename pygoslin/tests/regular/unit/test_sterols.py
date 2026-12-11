import sys
import os
import unittest
from pygoslin.parser.Parser import RegularParser


class TestSterols(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    def test_valid_st(self):
        result = self.parser.parse("ST 28:2;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_valid_se(self):
        result = self.parser.parse("SE 28:2/23:1", raise_error=False)
        self.assertIsNotNone(result)

    def test_invalid_st(self):
        result = self.parser.parse("ST 28:2/12:1;O", raise_error=False)
        self.assertIsNone(result)

    def test_invalid_se_hg(self):
        result = self.parser.parse("SE 24:2/12:1", raise_error=False)
        self.assertIsNone(result)

    def test_invalid_se_extra_oxygen(self):
        result = self.parser.parse("SE 28:2;O/23:1", raise_error=False)
        self.assertIsNone(result)

    def test_st_output_matches_input(self):
        input_str = "ST 28:2;O"
        result = self.parser.parse(input_str, raise_error=False)
        output = result.get_lipid_string()
        self.assertEqual(output, input_str)

    def test_se_output_matches_input(self):
        input_str = "SE 27:1/28:2"
        result = self.parser.parse(input_str, raise_error=False)
        output = result.get_lipid_string()
        self.assertEqual(output, input_str)

    def test_se_chain_less_than_2_carbons_fails(self):
        result = self.parser.parse("SE 27:1/1:0", raise_error=False)  # 1 carbon - invalid
        self.assertIsNone(result)

    def test_se_zero_chain_kept_in_output(self):
        # same string as pygoslin; "SE 27:1" alone is not a valid name
        result = self.parser.parse("SE 27:1/0:0", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "SE 27:1/0:0")

    def test_ce_zero_chain_kept_in_output(self):
        # same string as pygoslin
        result = self.parser.parse("CE 0:0", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "SE 27:1/0:0")

    def test_ce_alias_output(self):
        # no '/' in the input, so there is no placeholder chain to drop
        result = self.parser.parse("CE 18:1", raise_error=False)
        self.assertEqual(result.get_lipid_string(), "SE 27:1/18:1")





if __name__ == '__main__':
    unittest.main()
