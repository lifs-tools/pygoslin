"""
The regular parser's modules (grammars and FSM, handlers, result object, text scanner).

The class RegularParser itself is not in this package: it lives in pygoslin.parser.Parser,
next to pygoslin's other parsers, as the first entry of LipidParser.parser_list
(until step 7b in lipid_parser.py, now in _archive/parser/).
Import direction: Grammar <- ParsedLipid <- EventHandlers <- TextScanner.
"""
