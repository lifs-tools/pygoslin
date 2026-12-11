"""
Finds lipid names inside free text: the runner-based scanning helpers. The method
RegularParser.parse_text uses scan() and select_matches() from here.
"""
from pygoslin.parser.RegularParser.Grammar import _classify_char
from pygoslin.parser.RegularParser.EventHandlers import _LOOKUP, split_headgroup, route, get_start_state

# -------------------- from parsers/text_scanner.py --------------------
# Finds lipid names inside free text.
# Usage: RegularParser().parse_text(text) -> yields (start, name, ParsedLipid)
#        name is the lipid exactly as it appears in the input; ParsedLipid gives
#        the Shorthand2020 name (get_lipid_string) and the dialect it matched.
# This module holds the scanning helpers; parse_text itself is a method of
# RegularParser (pygoslin/parser/Parser.py), so this module does not import Parser.
#
# A runner is started at every word start and advances one character per step.
# Runners that cannot continue any known lipid name are terminated.

HEADGROUP_PREFIXES = {name[:i] for name in _LOOKUP for i in range(1, len(name) + 1)}

def step_headgroup(read_so_far, char):
    """Returns the extended string, or None if the runner has to be terminated."""
    extended = read_so_far + char
    if extended in HEADGROUP_PREFIXES:
        return extended
    return None

def is_headgroup(read_so_far):
    """True if what the runner has read is a complete headgroup name"""
    return read_so_far in _LOOKUP

def is_word_start(text, pos):
    """True if a runner may start at text[pos]"""
    if pos == 0:
        return True
    return not text[pos-1].isalnum()

class Runner:
    def __init__(self, start):
        self.start = start
        self.read_so_far = ""      
        self.transitions = None    
        self.state = None           
        self.dialect = None
        self.space_allowed = False
        self.last_accept = None
        self.pending = ""          
        self.token_prefixes = None  


def find_headgroups(text):
    """Returns [(start, headgroup), ...] for every complete head group in text."""
    runners = []
    found = []
    for pos in range(len(text)):
        if is_word_start(text, pos):
            runners.append(Runner(pos))
        survivors = []
        for runner in runners:
            extended = step_headgroup(runner.read_so_far, text[pos])
            if extended is None:
                continue
            runner.read_so_far = extended
            survivors.append(runner)
            if is_headgroup(runner.read_so_far):
                found.append((runner.start, runner.read_so_far))
        runners = survivors
    return found

_TOKENS = {}

def multi_char_tokens(transitions):
    """Returns (tokens, prefixes): the multi-character labels of a grammar, longest first,
    the same ones lexer() uses, and every proper prefix of them"""
    key = id(transitions)
    cached = _TOKENS.get(key)
    if cached is None or cached[0] is not transitions:
        labels = set()
        for state in transitions:
            for label in transitions[state]:
                if len(label) > 1:
                    labels.add(label)
        tokens = sorted(labels, key=len, reverse=True)
        prefixes = set()
        for token in tokens: 
            for i in range(1, len(token)):
                prefixes.add(token[:i])

        _TOKENS[key] = (transitions, tokens, prefixes)
    _, tokens, prefixes = _TOKENS[key]
    return tokens, prefixes

def split_tokens(transitions, buffer):
    """Cuts buffer into tokens like lexer() does: longest multi-character token first, otherwise one character.
    Returns (tokens, rest); rest is the start of a multi-character token that still needs more characters"""
    tokens, prefixes = multi_char_tokens(transitions)
    result = []
    while buffer and buffer not in prefixes:
        token = buffer[0]
        for candidate in tokens:
            if buffer.startswith(candidate):
                token = candidate
                break
        result.append(token)
        buffer = buffer[len(token):]
    return result, buffer

def step_chain(transitions, state, char):
    """Returns the next FSM state after char (a single character or a token like 'O-'), or None if the runner has to be terminated"""
    current_transitions = transitions.get(state)
    if not current_transitions:
        return None
    if char in current_transitions:
        label = char
    else:
        label = _classify_char(char)
        if label not in current_transitions:
            return None
    return current_transitions[label][0]

def can_accept(transitions, state):
    """True if the lipid read so far would be complete here"""
    return "$" in transitions.get(state, {})

def start_chain_runners(runner, grammars):
    """Returns one chain-phase runner per dialect for a runner that has just read a complete headgroup"""
    hg, prefix = split_headgroup(runner.read_so_far)
    chain_type, _ = route(hg)
    start = get_start_state(chain_type, hg)
    if start is None:
        return []

    chain_runners = []
    for dialect in grammars:
        transitions = grammars[dialect][chain_type][0]
        state = start
        if prefix:
            if prefix not in transitions[state]:
                continue
            state = transitions[state][prefix][0]

        new_runner = Runner(runner.start)
        new_runner.read_so_far = runner.read_so_far
        new_runner.transitions = transitions
        new_runner.token_prefixes = multi_char_tokens(transitions)[1]
        new_runner.state = state
        new_runner.dialect = dialect
        new_runner.space_allowed = True
        chain_runners.append(new_runner)

        
    return chain_runners

def step_runner(runner, char, grammars, pos):
    """advances one runner by char (text[pos]) and sets last_accept wherever the lipid could end.
    returns the runners that continue (empty list = terminated)"""
    if runner.transitions is None:
        extended = step_headgroup(runner.read_so_far, char)
        if extended is None:
            return []
        runner.read_so_far = extended
        result = [runner]
        if is_headgroup(runner.read_so_far):
            for chain_runner in start_chain_runners(runner, grammars):
                if can_accept(chain_runner.transitions, chain_runner.state):     # aliases like "Chol"
                    chain_runner.last_accept = pos + 1 - chain_runner.start
                result.append(chain_runner)
        return result

    if char == " " and runner.space_allowed:
        runner.space_allowed = False
        return [runner]
    runner.space_allowed = False

    if not runner.pending and char not in runner.token_prefixes:
        tokens = [char]        
        end = pos
    else:
        tokens, runner.pending = split_tokens(runner.transitions, runner.pending + char)
        end = pos + 1 - len(runner.pending) - sum(map(len, tokens))
    for token in tokens:
        runner.state = step_chain(runner.transitions, runner.state, token)
        if runner.state is None:
            return []
        end += len(token)
        if token != " " and can_accept(runner.transitions, runner.state):
            runner.last_accept = end - runner.start
    return [runner]

def scan(text, grammars):
    """Returns (start, length, dialect) for every position where a runner could end a lipid"""
    runners = []
    found = []
    for pos in range(len(text)):
        if is_word_start(text, pos):
            runners.append(Runner(pos))
        survivors = []
        for runner in runners:
            stepped = step_runner(runner, text[pos], grammars, pos)
            if not stepped:
                if runner.last_accept is not None:
                    found.append((runner.start, runner.last_accept, runner.dialect))
            survivors += stepped
        runners = survivors

    for runner in runners:
        if runner.last_accept is not None:
            found.append((runner.start, runner.last_accept, runner.dialect))
    return found

def select_matches(found):
    """Picks the final lipids from scan(): longest per start, earliest start wins, overlapping matches are dropped. Returns [(start, length), ...]"""
    best = {}
    for start, length, _ in found:
        if start not in best or length > best[start]:
            best[start] = length

    selected = []
    end = 0
    for start in sorted(best):
        if start >= end:
            selected.append((start, best[start]))
            end = start + best[start]

    return selected
