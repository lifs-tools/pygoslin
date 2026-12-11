"""pygoslin's LipidParser with RegularParser as the first entry of parser_list:
names the regular parser accepts -> ParsedLipid, all others -> pygoslin's grammars."""
import unittest
from pygoslin.parser.Parser import LipidParser, RegularParser
from pygoslin.parser.RegularParser.ParsedLipid import ParsedLipid
from pygoslin.domain.LipidAdduct import LipidAdduct
from pygoslin.domain.LipidExceptions import LipidException
from pygoslin.tests.regular.helpers import pure_pygoslin_parser


class TestFastLipidParser(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.fast = LipidParser()
        cls.ref = pure_pygoslin_parser()

    def test_regular_parser_first(self):
        self.assertIsInstance(self.fast.parser_list[0], RegularParser)
        self.assertFalse(any(isinstance(p, RegularParser) for p in self.ref.parser_list))

    def test_fast_path(self):
        self.assertIsInstance(self.fast.parse("PC 16:0/18:1"), ParsedLipid)

    def test_fallback(self):
        self.assertIsInstance(self.fast.parse("PC 16:0/18:1[M+H]1+"), LipidAdduct)

    def test_not_a_lipid(self):
        with self.assertRaises(LipidException):
            self.fast.parse("xyz")

    def test_same_mass(self):
        for name in ["PC 16:0/18:1", "Cer 18:1;O2/16:0", "TG 16:0_18:1_18:2", "PE(O-16:0/18:1)"]:
            with self.subTest(name=name):
                self.assertAlmostEqual(self.fast.parse(name).get_mass(),
                                       self.ref.parse(name).get_mass(), places=6)
