import sys
import os
import unittest
from pygoslin.parser.Parser import RegularParser


class TestParserBasic(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    def test_parse_valid_pc(self):
        result = self.parser.parse("PC 16:0/18:1;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_parse_valid_mg(self):
        result = self.parser.parse("MG 16:0;O", raise_error=False)
        self.assertIsNotNone(result)

    def test_parse_invalid_hg(self):
        result = self.parser.parse("INVALID 16:0", raise_error=False)
        self.assertIsNone(result)

    def test_parse_valid_cer(self):
        result = self.parser.parse("Cer 18:1;O2/16:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_parse_valid_st(self):
        result = self.parser.parse("ST 28:2;O", raise_error=False)
        self.assertIsNotNone(result)


    def test_parse_output_matches_input_pc(self):
        input_str = "PC 16:0/18:1;O"
        result = self.parser.parse(input_str, raise_error=False)
        output = result.get_lipid_string()
        self.assertEqual(output, input_str)

    def test_parse_output_matches_input_mg(self):
        input_str = "MG 16:0/0:0/0:0"
        result = self.parser.parse(input_str, raise_error=False)
        output = result.get_lipid_string()
        self.assertEqual(output, input_str)

    def test_parse_output_matches_input_st(self):
        input_str = "ST 28:2;O"
        result = self.parser.parse(input_str, raise_error=False)
        output = result.get_lipid_string()
        self.assertEqual(output, input_str)



if __name__ == '__main__':
    unittest.main()