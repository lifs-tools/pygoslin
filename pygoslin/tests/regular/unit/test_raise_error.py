import sys
import unittest

from pygoslin.parser.Parser import RegularParser
from pygoslin.domain.LipidExceptions import LipidException


class TestRaiseError(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.parser = RegularParser()

    def test_invalid_raises_by_default(self):
        with self.assertRaises(LipidException):
            self.parser.parse("xyz")

    def test_invalid_returns_none_without_raise(self):
        self.assertIsNone(self.parser.parse("xyz", raise_error=False))

    def test_handler_after_success(self):
        lipid = self.parser.parse("PC 16:0/18:1")
        self.assertIs(self.parser.parser_event_handler.content, lipid)

    def test_handler_after_failure(self):
        self.parser.parse("xyz", raise_error=False)
        self.assertIsNone(self.parser.parser_event_handler.content)