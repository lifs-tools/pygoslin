"""Shared helpers for the regular parser's tests and benchmarks (not paths: see paths.py)."""


def pure_pygoslin_parser():
    """pygoslin's LipidParser WITHOUT the regular parser (parser_list[0]): the
    "pure pygoslin" reference for every comparison against the regular parser."""
    from pygoslin.parser.Parser import LipidParser, RegularParser
    ref = LipidParser()
    assert isinstance(ref.parser_list[0], RegularParser)
    ref.parser_list = ref.parser_list[1:]
    return ref
