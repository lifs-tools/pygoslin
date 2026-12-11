import sys
import os
import unittest
from pygoslin.parser.Parser import RegularParser
import time
from pygoslin.parser.Parser import ShorthandParser

class TestConstraints(unittest.TestCase):

    def setUp(self):
        self.parser = RegularParser()

    def test_chain_one_carbon_fail(self):
        result = self.parser.parse("PC 18:1/1:0", raise_error=False)
        self.assertIsNone(result)

    def test_chain_no_carbon_fail(self):
        result = self.parser.parse("MG 0:0;O", raise_error=False)
        self.assertIsNone(result)

    def test_dg_sn_two_chains_is_goslin(self):
        result = self.parser.parse("DG 18:1_16:0", raise_error=False)
        self.assertIsNotNone(result)

    def test_invalid_chain_dg(self):
        result = self.parser.parse("DG 18:1/16:0", raise_error=False)
        self.assertIsNotNone(result)
        self.assertEqual(result.dialect, "Goslin")

    def test_timebenchmark(self):
        total_number = 10000
        st = time.time()
        for e in range(total_number):
            lipid = self.parser.parse("CL 22:6/22:6/18:1/20:4", raise_error=False)
        en = time.time()
        print(f"elapsed time: {en - st}")

        p = ShorthandParser()
        st = time.time()
        for e in range(total_number):
            lipid = p.parse("CL 22:6/22:6/18:1/20:4")
        en = time.time()
        print(f"elapsed time: {en - st}")
       
        self.assertIsNotNone(en)


if __name__ == '__main__':
    unittest.main()