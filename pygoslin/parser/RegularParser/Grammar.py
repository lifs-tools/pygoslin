"""
Regular chain grammars: where they are (GRAMMAR_FILES), how a .g4 file becomes a
transitions dict (parse_grammar), the finite state machine that walks a chain string
through it (run_fsm), and the EVENTS tables the handlers use (build_events).
Also the regex for table annotations like ' (a)' or ' [sn1]' (_ANNOTATION).

No imports of our own modules: everything else in this package imports from here.
"""
import re
from functools import lru_cache
from os import path

import pygoslin

# -------------------- from parsers/grammar_to_graph.py --------------------
# Reads a .g4 grammar file and returns a transitions dict and start state.
# Usage: parse_grammar("path/to/grammar.g4") -> (transitions, start_state)
#
# GRAMMAR_FILES[dialect][category] gives the regular chain grammars, which live in
# pygoslin/data/goslin/RegularGrammars/<dialect>/ like pygoslin's own .g4 files.
# This module imports nothing of our own, so every other module can import it.

GRAMMAR_DIR = path.join(path.dirname(pygoslin.__file__), "data", "goslin", "RegularGrammars")
CATEGORIES = ("GL", "GP", "SP", "ST")

# the dialect order is the order RegularParser tries them in
GRAMMAR_FILES = {
    "Shorthand2020": {c: path.join(GRAMMAR_DIR, "Shorthand2020", f"shorthand_reg_{c}_chains.g4") for c in CATEGORIES},
    "Goslin":        {c: path.join(GRAMMAR_DIR, "Goslin", f"goslin_reg_{c}_chains.g4") for c in CATEGORIES},
    "LipidMaps":     {c: path.join(GRAMMAR_DIR, "LipidMaps", f"LipidMaps_reg_{c}_chains.g4") for c in CATEGORIES},
}

SYMBOL_MAP = {
    "[A-Z]": "upper",
    "[a-z]": "lower",
    "[0-9]": "digit",
}

# Cached: the 12 grammar files are read once per process, no matter how often
# EventHandlers (build_events) and RegularParser() ask for them. All callers share the
# returned dicts, which is safe because nothing modifies them after they are built.
@lru_cache(maxsize=None)
def parse_grammar(filepath):
    with open(filepath, encoding="utf-8") as f:
        content = f.read()

    while '/*' in content:
        start = content.index('/*')
        end = content.index('*/') + 2
        content = content[:start] + content[end:]

    lines = []
    for line in content.split('\n'):
        if '//' in line:
            line = line[:line.index('//')]
        lines.append(line)

    transitions = {}

    start_state = None

    for line in lines:
        line = line.strip()
        if not line or ':' not in line:
            continue
        if line.startswith('grammar'):
            continue

        state, rhs = line.split(':', 1)     
        state = state.strip()

        if not len(transitions):
            start_state = state     

        if state == '$':                
            continue
        if state[0].isupper():          
            continue

        rhs = rhs.strip().rstrip(';')   

        transitions[state] = {}

        for alt in rhs.split('|'):
            tokens = alt.strip().split()
            if not tokens:
                continue

            first = tokens[0]
            next_state = tokens[1] if len(tokens) > 1 else None

            if first == '$':
                transitions[state]['$'] = ('Ende', None)
            elif first.startswith("'") and first.endswith("'"):
                label = first[1:-1].replace("\\\\", "\\").replace("\\'", "'")
                transitions[state][label] = (next_state, None)

            elif first in SYMBOL_MAP:
                label = SYMBOL_MAP[first]
                transitions[state][label] = (next_state, None)

    return transitions, start_state


# -------------------- from parsers/fsm_parser.py --------------------
# fsm = finite state machine -> it is more generic
# Generic FSM driver. Walks an input string through a transitions dict,
# firing handler events at each step.
# Usage: run_fsm(transitions, input_string, handler, start_state) -> bool

_LITERALS_CACHE = {}
_SORTED_LITERALS_CACHE = {}
_LITERALS_BY_FIRST_CHAR = {}
_CHAR_CLASS_CACHE = {} 

def lexer(input_string, transitions):
    symbols = []

    # Cache keyed by id(transitions). An id can be reused by a different dict once the
    # old one is garbage-collected, so each entry keeps its dict and is only used for
    # that very object (same check as TextScanner.multi_char_tokens).
    transitions_id = id(transitions)
    cached = _SORTED_LITERALS_CACHE.get(transitions_id)

    if cached is None or cached[0] is not transitions:
        literals = []
        for state in transitions:
            for label in transitions[state]:
                if len(label) > 1:
                    literals.append(label)
        
        literals.sort(key=len, reverse=True)
        _SORTED_LITERALS_CACHE[transitions_id] = (transitions, literals)
        
        by_char = {}
        for literal in literals:
            first_char = literal[0]
            if first_char not in by_char:
                by_char[first_char] = []
            by_char[first_char].append(literal)
        _LITERALS_BY_FIRST_CHAR[transitions_id] = by_char
    else:
        by_char = _LITERALS_BY_FIRST_CHAR[transitions_id]

    input_len = len(input_string)
    i = 0
    while i < input_len:
        matched = False
        char = input_string[i]
        
        candidates = by_char.get(char, [])
        for literal in candidates:
            if input_string.startswith(literal, i):
                symbols.append(literal)
                i += len(literal)
                matched = True
                break
        
        if not matched:
            symbols.append(char)
            i += 1
    
    return symbols





def _classify_char(symbol):
    if symbol in _CHAR_CLASS_CACHE:
        return _CHAR_CLASS_CACHE[symbol]
    
    if symbol == "$":
        result = "$"
    elif symbol.isupper():
        result = "upper"
    elif symbol.islower():
        result = "lower"
    elif symbol.isdigit():
        result = "digit"
    else:
        result = symbol
    
    _CHAR_CLASS_CACHE[symbol] = result
    return result


def classification(transitions, current_state, symbol):
    current_transitions = transitions.get(current_state)
    if current_transitions and symbol in current_transitions:
        label = symbol
    else:
        label = _classify_char(symbol)

    try:
        next_state, function = current_transitions[label]
  
        return next_state, function, label
    except KeyError:
        return "Error: no valid syntax"
    


def run_fsm(transitions, input_string, handler, start_state): 
    input_string += "$"
    token_list = lexer(input_string, transitions)
    current_state = start_state            
    

    for symbol in token_list: 
        result = classification(transitions, current_state, symbol)
        if isinstance(result, str):
            handler.on_reject(current_state)
            return False
        next_state, _ , label= result
        handler.handle_event(next_state + "_post_event", symbol)  # Direct concat
        current_state = next_state


    if current_state == "Ende": 
        handler.on_accept()
    else:
        handler.on_reject(current_state)
    return current_state == "Ende"


# -------------------- from parsers/event_tables.py --------------------
#  Building a handler's EVENTS table from grammar files

SYMBOL_ACTION = {
    "$"         : "end",
    ":"         : "colon",
    ";"         : "semicolon",
    "O"         : "oxygen",
    "digit"     : "digit",
    "/"         : "chain", 
    "\\"        : "chain", 
    "_"         : "chain", 
    "-"         : "chain",
    "m"         : "lcb_prefix", 
    "d"         : "lcb_prefix", 
    "t"         : "lcb_prefix",
    "d-"        : "lcb_prefix", 
    "t-"        : "lcb_prefix",
    "("         : "noop", 
    ")"         : "noop", 
    "1'-["      : "noop", 
    "])"        : "noop",
    "],3'-["    : "chain",
    "O-"        : "ether",
    "P-"        : "ether",
}

OXYGEN_SOURCES = {"semicolon", "oxygen", "oxygen_count"}

def classify(grammar_path):                                             
    transitions, _ = parse_grammar(grammar_path)
    inbound = {}                    # i                                 
    for state, edges in transitions.items():
        for symbol, (next_state, _) in edges.items():
            inbound.setdefault(next_state, set()).add((state, symbol))

    action = {}                                                         
    for state, arrivals in inbound.items():
        names = set()
        for _predecessor, symbol in arrivals:
            name = SYMBOL_ACTION.get(symbol)
            if name is None:
                raise ValueError(f"{grammar_path}: no action for symbol {symbol!r} "
                                 f"entering rule {state!r}")
            names.add(name)
        if len(names) > 1:
            raise ValueError(f"{grammar_path}: rule {state!r} is entered by symbols "
                             f"meaning {sorted(names)}")
        action[state] = names.pop()
    changed = True                                                      
    while changed:
        changed = False
        for state, arrivals in inbound.items():
            if action[state] != "digit":                                        
                continue
            preds = {p for p, s in arrivals if s == "digit"                     
                     and p != state}                                            
            if preds and all(action.get(p) in OXYGEN_SOURCES for p in preds):
                action[state] = "oxygen_count"
                changed = True
    return action

def build_events(grammar_path, actions):                                
    """actions maps an action name to the handler method that implements it"""
    table = {}
    for state, name in classify(grammar_path).items():
        if name not in actions:
            raise ValueError(f"{grammar_path}: handler has no {name!r} action " 
                             f"(needed by rule {state!r})")
        table[state + "_post_event"] = actions[name]
    return table


# -------------------- from lipid_parser.py --------------------
# Supplementary tables label rows with things like ' (a)', ' [sn1]', '[iso6]'.
# They are stripped before parsing and returned on the result. Left on, pygoslin
# falls back to SwissLipids and reads 'SM(40:2) (b)' as 250 Da heavier.
_ANNOTATION = re.compile(r"\s*(?:\((?:[a-z]|n\d)\)|\[(?:sn\d|iso\d+|rac|[RSrs])\])\s*$")


if __name__ == "__main__":
    import sys



    if len(sys.argv) < 2:
        print("Usage: python Grammar.py <grammar_file.g4>")
        sys.exit(1)

    transitions, start_state = parse_grammar(sys.argv[1])

    print("transitions = {")
    for state, trans in transitions.items():
        print(f'    "{state}": {{')
        for label, (next_state, _) in trans.items():
            print(f'        "{label}": ("{next_state}", None),')
        print('    },')
    print("}")




