import sys
import types
import unittest
from pygoslin.parser.Parser import RegularParser
from pygoslin.parser.RegularParser.Grammar import parse_grammar, GRAMMAR_FILES
from pygoslin.parser.RegularParser.ParsedLipid import ParsedLipid
from pygoslin.parser.RegularParser.TextScanner import (step_headgroup, is_headgroup, is_word_start,
                                                       find_headgroups, step_chain, can_accept,
                                                       Runner, start_chain_runners, scan,
                                                       select_matches, split_tokens)


class TestHeadgroupStep(unittest.TestCase):

    def test_step_headgroup(self):
        cases = [
            (("", "D"), "D"),
            (("D", "a"), None),         # no head group starts with "Da"
            (("P", "C"), "PC"),
            (("PC", " "), None),        # head group done, chain phase takes over
            (("ST", " "), "ST "),       # sterol names like 'ST 27:1;O' contain a space
        ]
        for args, expected in cases:
            with self.subTest(args=args):
                self.assertEqual(step_headgroup(*args), expected)

    def test_is_headgroup(self):
        self.assertTrue(is_headgroup("PC"))
        self.assertTrue(is_headgroup("PE-O"))
        self.assertFalse(is_headgroup("P"))
        self.assertFalse(is_headgroup("ST "))


class TestWordStart(unittest.TestCase):

    def test_is_word_start(self):
        cases = [
            (("PC 18:1", 0), True),         # start of text
            (("Das Lipid PC", 10), True),   # after a space
            (("APC 18:1", 1), False),       # after a letter
            (("(PC 18:1)", 1), True),       # after punctuation
            (("x2PC", 2), False),           # after a digit
        ]
        for args, expected in cases:
            with self.subTest(args=args):
                self.assertEqual(is_word_start(*args), expected)


class TestFindHeadgroups(unittest.TestCase):

    def test_example_sentence(self):
        self.assertEqual(find_headgroups("Das Lipid PC 18:10 ist toll"), [(10, "PC")])

    def test_two_headgroups(self):
        self.assertEqual(find_headgroups("PE und PC"), [(0, "PE"), (7, "PC")])


class TestChainStep(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.transitions, _ = parse_grammar(GRAMMAR_FILES["Shorthand2020"]["GP"])

    def test_step_chain(self):
        cases = [
            (("p_chain_1", "1"), "p_digit_1a"),     # digit class
            (("p_digit_1a", ":"), "p_colon_1"),     # literal character
            (("p_chain_1", "x"), None),
            (("p_digit_2b", " "), None),            # a space ends the lipid
        ]
        for args, expected in cases:
            with self.subTest(args=args):
                self.assertEqual(step_chain(self.transitions, *args), expected)

    def test_can_accept(self):
        self.assertFalse(can_accept(self.transitions, "p_colon_1"))     # "PC 18:"
        self.assertTrue(can_accept(self.transitions, "p_digit_1b"))     # "PC 18:1"

    def test_split_tokens(self):
        lipidmaps_gp, _ = parse_grammar(GRAMMAR_FILES["LipidMaps"]["GP"])
        cases = [
            ((self.transitions, "O"), ([], "O")),               # could still become 'O-'
            ((self.transitions, "O-"), (["O-"], "")),
            ((self.transitions, "O1"), (["O", "1"], "")),       # 'O' alone, like ';O1'
            ((self.transitions, "P-1"), (["P-", "1"], "")),
            ((self.transitions, "1"), (["1"], "")),
            ((lipidmaps_gp, "]"), ([], "]")),                   # could become '])' or '],3'-['
            ((lipidmaps_gp, "],3'-["), (["],3'-["], "")),
            ((lipidmaps_gp, "]/"), (["]", "/"], "")),
        ]
        for args, expected in cases:
            with self.subTest(args=args[1]):
                self.assertEqual(split_tokens(*args), expected)


class TestTextScanning(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.parser = RegularParser()
        cls.grammars = cls.parser.grammars

    def test_start_chain_runners_ether(self):
        # "PE-O" hands the 'O-' prefix to the FSM: one runner per dialect, no duplicates
        runner = Runner(10)
        runner.read_so_far = "PE-O"
        chain_runners = start_chain_runners(runner, self.grammars)
        self.assertEqual(sorted(r.dialect for r in chain_runners),
                         sorted(self.grammars))
        for r in chain_runners:
            self.assertEqual((r.start, r.state, r.space_allowed), (10, "p_ether_1", True))

    def test_scan_longest_match_per_runner(self):
        # "PC 18:1" also accepts, but each runner reports only its longest match
        found = scan("Das Lipid PC 18:10 ist toll", self.grammars)
        self.assertEqual(sorted(found), [(10, 8, "Goslin"), (10, 8, "LipidMaps"),
                                         (10, 8, "Shorthand2020")])

    def test_scan_end_of_text(self):
        # runners still alive when the text ends must report too
        found = scan("PC 18:10", self.grammars)
        self.assertEqual({(start, length) for start, length, _ in found}, {(0, 8)})

    def test_scan_no_trailing_space(self):
        # the space after an alias like "Chol" must not become part of the match
        found = scan("Chol und", self.grammars)
        self.assertEqual({(start, length) for start, length, _ in found}, {(0, 4)})

    def test_select_matches(self):
        cases = [
            # dialects merge into one match
            ([(10, 8, "Shorthand2020"), (10, 8, "Goslin")], [(10, 8)]),
            # longest length per start wins
            ([(0, 8, "LipidMaps"), (0, 16, "Shorthand2020")], [(0, 16)]),
            # "DG" inside "Glc-DG" overlaps and is dropped
            ([(0, 16, "Shorthand2020"), (4, 12, "Goslin")], [(0, 16)]),
            # separate lipids are both kept
            ([(9, 7, "Goslin"), (0, 4, "Goslin")], [(0, 4), (9, 7)]),
            ([], []),
        ]
        for found, expected in cases:
            with self.subTest(found=found):
                self.assertEqual(select_matches(found), expected)

    def test_parse_text(self):
        cases = [
            ("Das Lipid PC 18:10 ist toll",
             [(10, "PC 18:10", "PC 18:10")]),
            ("PC 16:0/18:1, PE-O 18:0 und SM 18:1;O2/16:0.",
             [(0, "PC 16:0/18:1", "PC 16:0/18:1"),
              (14, "PE-O 18:0", "PE O-18:0"),
              (28, "SM 18:1;O2/16:0", "SM 18:1;O2/16:0")]),
            ("Glc-DG 16:0/18:1",
             [(0, "Glc-DG 16:0/18:1", "Glc-DG 16:0/18:1")]),
            ("Chol und Cer d18:1/16:0",
             [(0, "Chol", "ST 27:1;O"),
              (9, "Cer d18:1/16:0", "Cer 18:1;O2/16:0")]),
            ("APC 18:1 und xPC 18:1",           # no matches in the middle of a word
             []),
            ("Keine Lipide hier.",
             []),
            # multi-character tokens like 'O-' have to be read as a whole
            ("Das Lipid PC O-16:0/18:1 ist toll",       # ether chain first
             [(10, "PC O-16:0/18:1", "PC O-16:0/18:1")]),
            ("Das Lipid PE 16:0/P-18:0 ist toll",       # ether chain later
             [(10, "PE 16:0/P-18:0", "PE 16:0/P-18:0")]),
            ("CL 12:1/P-16:2;O3/12:0/20:4 und mehr",    # CL with P- in the middle
             [(0, "CL 12:1/P-16:2;O3/12:0/20:4", "CL 12:1/P-16:2;O3/12:0/20:4")]),
            ("Lipid PC(O-16:0/18:1).",                  # LIPID MAPS
             [(6, "PC(O-16:0/18:1)", "PC O-16:0/18:1")]),
            ("Cer d-18:1/16:0 und mehr",                # Goslin 'd-'
             [(0, "Cer d-18:1/16:0", "Cer 18:1;O2/16:0")]),
            ("Lipid CL(1'-[20:0/20:0],3'-[20:0/16:0]).",    # LIPID MAPS cardiolipin brackets
             [(6, "CL(1'-[20:0/20:0],3'-[20:0/16:0])", "CL 20:0/20:0/20:0/16:0")]),
            ("PC 16:0/O und mehr",                      # an unfinished token is not part of the lipid
             [(0, "PC 16:0", "PC 16:0")]),
            ("PS 14:2_24:0;O und PS 14:2_24:0;O.",      # a held back 'O' that ends the lipid
             [(0, "PS 14:2_24:0;O", "PS 14:2_24:0;O"),
              (19, "PS 14:2_24:0;O", "PS 14:2_24:0;O")]),
        ]
        for text, expected in cases:
            with self.subTest(text=text):
                result = list(self.parser.parse_text(text))
                # compare the normalized name, not the lipid object itself
                got = [(start, name, lipid.get_lipid_string())
                       for start, name, lipid in result]
                self.assertEqual(got, expected)
                for start, name, _ in result:
                    self.assertEqual(text[start:start + len(name)], name)

    def test_parse_text_is_generator(self):
        self.assertIsInstance(self.parser.parse_text(""), types.GeneratorType)
        result = list(self.parser.parse_text("Cells contained PC 16:0/18:1."))
        self.assertEqual([(start, name, lipid.get_lipid_string()) for start, name, lipid in result],
                         [(16, "PC 16:0/18:1", "PC 16:0/18:1")])
        self.assertIsInstance(result[0][2], ParsedLipid)


if __name__ == '__main__':
    unittest.main()
