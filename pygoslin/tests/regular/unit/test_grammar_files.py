import sys
import os
import unittest
import pygoslin
from pygoslin.parser.RegularParser.Grammar import GRAMMAR_FILES


class TestGrammarFiles(unittest.TestCase):

    def test_grammar_files_exist_in_pygoslin_data(self):
        root = os.path.realpath(os.path.join(os.path.dirname(pygoslin.__file__),
                                             "data", "goslin", "RegularGrammars"))
        # the dialect order is the order the parser tries them in
        self.assertEqual(list(GRAMMAR_FILES), ["Shorthand2020", "Goslin", "LipidMaps"])
        for dialect, files in GRAMMAR_FILES.items():
            self.assertEqual(sorted(files), ["GL", "GP", "SP", "ST"])
            for category, grammar_path in files.items():
                with self.subTest(dialect=dialect, category=category):
                    self.assertTrue(os.path.isfile(grammar_path), grammar_path)
                    real = os.path.realpath(grammar_path)
                    self.assertEqual(os.path.commonpath([root, real]), root)
                    self.assertEqual(os.path.basename(os.path.dirname(real)), dialect)


if __name__ == '__main__':
    unittest.main()
