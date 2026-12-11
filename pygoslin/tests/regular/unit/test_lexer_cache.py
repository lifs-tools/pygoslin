"""Regression tests for the grammar caches.

lexer() caches the multi-character literals of a grammar under id(transitions).
When a grammar dict is garbage-collected, Python may give a different grammar dict
the same id; the cache entry must then not be reused for it (it was, before the
identity check: the new grammar was lexed with the old grammar's literals)."""
import unittest

from pygoslin.parser.Parser import RegularParser
from pygoslin.parser.RegularParser import Grammar as G


class TestLexerCache(unittest.TestCase):
    # two tiny grammars with different multi-character tokens
    GRAMMAR_A = {"s": {"O-": ("t", None), "digit": ("t", None)}, "t": {"digit": ("t", None), "$": ("Ende", None)}}
    GRAMMAR_B = {"s": {"P-": ("t", None), "digit": ("t", None)}, "t": {"digit": ("t", None), "$": ("Ende", None)}}

    def _copy(self, grammar):
        return {state: dict(edges) for state, edges in grammar.items()}

    def test_literals_of_the_given_grammar(self):
        a, b = self._copy(self.GRAMMAR_A), self._copy(self.GRAMMAR_B)
        self.assertEqual(G.lexer("O-1$", a), ["O-", "1", "$"])
        self.assertEqual(G.lexer("P-1$", b), ["P-", "1", "$"])
        self.assertEqual(G.lexer("P-1$", a), ["P", "-", "1", "$"])     # 'P-' is no token of A

    def test_reused_id_does_not_reuse_entry(self):
        """Deterministic stand-in for id reuse: A's cache entries are moved to B's id,
        exactly what the cache looks like when B is allocated where dead A lived."""
        a, b = self._copy(self.GRAMMAR_A), self._copy(self.GRAMMAR_B)
        G.lexer("O-1$", a)                                   # fills the cache for A
        for cache in (G._SORTED_LITERALS_CACHE, G._LITERALS_BY_FIRST_CHAR):
            cache[id(b)] = cache.pop(id(a))
        try:
            self.assertEqual(G.lexer("P-1$", b), ["P-", "1", "$"])
            self.assertIs(G._SORTED_LITERALS_CACHE[id(b)][0], b)
        finally:
            for cache in (G._SORTED_LITERALS_CACHE, G._LITERALS_BY_FIRST_CHAR):
                cache.pop(id(b), None)

    def test_cache_entry_stores_its_grammar(self):
        transitions = RegularParser().grammars["Shorthand2020"]["GP"][0]
        G.lexer("16:0/18:1$", transitions)
        self.assertIs(G._SORTED_LITERALS_CACHE[id(transitions)][0], transitions)


class TestParseGrammarCache(unittest.TestCase):
    def test_parsed_once_and_shared(self):
        path = G.GRAMMAR_FILES["Shorthand2020"]["GP"]
        self.assertIs(G.parse_grammar(path), G.parse_grammar(path))
        first, second = RegularParser(), RegularParser()
        for dialect, categories in first.grammars.items():
            for category, grammar in categories.items():
                self.assertIs(grammar, second.grammars[dialect][category])

    def test_parsers_built_in_a_loop_agree(self):
        """Parsers created and discarded one after the other give the same results."""
        names = ["PC 16:0/18:1", "TG 16:0_18:1_18:2", "Cer 18:1;O2/16:0", "PE O-16:0/18:1", "ST 27:1;O"]
        expected = [RegularParser().parse(n).get_lipid_string() for n in names]
        for _ in range(20):
            parser = RegularParser()
            self.assertEqual([parser.parse(n).get_lipid_string() for n in names], expected)
            del parser


if __name__ == "__main__":
    unittest.main()
