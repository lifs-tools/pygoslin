"""
The four chain handlers (GL, GP, SP, ST): they collect the chains from the FSM events
and build the ParsedLipid. Then the head-group router: which handler and start state
a head group uses (split_headgroup, route, get_start_state).
"""
from pygoslin.parser.BaseParserEventHandler import BaseParserEventHandler
from pygoslin.parser.RegularParser.Grammar import build_events, GRAMMAR_FILES
from pygoslin.parser.RegularParser.ParsedLipid import ParsedLipid

# -------------------- the chain handlers (from handlers/*_handler.py) --------------------

class _ChainHandler(BaseParserEventHandler):
    """What the four chain handlers share: collecting the chains from the FSM events.
    A subclass adds its EVENTS_BY_DIALECT (one line, _build_events_for) and on_accept."""

    def __init__(self, headgroup="", dialect="Shorthand2020"):
        super().__init__()
        self.headgroup = headgroup
        self.dialect = dialect
        self.EVENTS = self.EVENTS_BY_DIALECT[dialect]
        self.chains = []
        self.current_chain = {"carbons": 0, "unsaturations": 0}
        self.delimiter = None
        self.reading_unsaturations = False
        self.valid = True

    def handle_event(self, event_name, node):
        try:
            self.EVENTS[event_name](self, node)
        except KeyError:
            pass                    # a symbol without an action: nothing to record

    def digit(self, node):
        if self.reading_unsaturations:
            self.current_chain["unsaturations"] = self.current_chain["unsaturations"] *10 + int(node)
        else:
            self.current_chain["carbons"] = self.current_chain["carbons"] *10 + int(node)

    def colon(self, node):
        self.reading_unsaturations = True

    def semicolon(self, node):
        self.current_chain["oxygen"] = -1

    def oxygen(self, node):
        self.current_chain["oxygen"] = -1

    def oxygen_count(self, node):
        current = self.current_chain.get("oxygen")
        current = 0 if current is None or current < 0 else current
        self.current_chain["oxygen"] = current * 10 + int(node)

    def add_chain(self, delimiter):
        self.chains.append(self.current_chain)
        self.current_chain = {"carbons": 0, "unsaturations": 0}
        self.delimiter = delimiter
        self.reading_unsaturations = False

    def chain(self, node):
        self.add_chain("_" if node in ("_", "-") else "/")

    def noop(self, node):
        pass

    def ether(self, node):
        self.current_chain["ether"] = node[0]

    def lcb_prefix(self, node):
        self.current_chain["oxygen"] = {"m": 1, "d": 2, "t": 3}[node[0]]

    def end(self, node):
        pass

    _ACTIONS = {"digit": digit, "colon": colon, "semicolon": semicolon,
                "oxygen": oxygen, "oxygen_count": oxygen_count, "chain": chain,
                "lcb_prefix": lcb_prefix, "noop": noop, "end": end, "ether": ether}

    def on_reject(self, current_state):
        self.content = None


def _build_events_for(category):
    """EVENTS_BY_DIALECT of one lipid category: {dialect: EVENTS table}, in the dialect
    order of GRAMMAR_FILES (Shorthand2020, Goslin, LipidMaps), which is the try order."""
    return {dialect: build_events(files[category], _ChainHandler._ACTIONS)
            for dialect, files in GRAMMAR_FILES.items()}


class GlyceroLipidHandler(_ChainHandler):
    EVENTS_BY_DIALECT = _build_events_for("GL")

    def on_accept(self):
        if self.valid and (self.chains or self.current_chain["carbons"] > 0):
            if self.current_chain["carbons"] > 0 or self.delimiter is not None:
                self.chains.append(self.current_chain)

            if any(chain["carbons"] == 1 for chain in self.chains):
                self.content = None
                return

            real_chains = sum(1 for chain in self.chains if chain.get("carbons", 0) > 0)

            match self.headgroup:
                case 'MG':
                    if real_chains != 1:
                        self.valid = False

                case 'DG':
                    if self.delimiter is None:
                        if real_chains != 1:
                            self.valid = False
                    else: 
                        if real_chains != 2:
                            self.valid = False
                case 'TG':
                    if self.delimiter is None:
                        if real_chains != 1:
                            self.valid = False
                    else: 
                        if real_chains != 3:
                            self.valid = False

            if self.valid:
                self.content = ParsedLipid(self.headgroup, self.chains, self.delimiter, 'GL' )
            else: 
                self.content = None
        else: 
            self.content = None


LYSO_FORMS = {
    'LPA', 'LPC', 'LPE', 'LPG', 'LPI', 'LPS',
    'CPA', 'LCDPDAG', 'LDMPE', 'LMMPE', 'LPIM1', 'LPIM2', 'LPIM3',
    'LPIM4', 'LPIM5', 'LPIM6', 'LPIMIP', 'LPIN', 'PE-isoLG',
}

STANDARD_CLASSES = {
    'PA', 'PC', 'PE', 'PG', 'PI', 'PS', 'BMP',
    '6-Ac-Glc-GP', 'AC2SGL', 'CDP-DAG', 'CDP-DG', 'CDPDAG', 'DAT', 'DMPE',
    'GPA', 'GPC', 'GPCho', 'GPE', 'GPEtn', 'GPG', 'GPGro', 'GPI', 'GPIns',
    'GPS', 'GPSer', 'Glc-DG', 'Glc-GP', 'LBPA', 'MMPE', 'PE-CA', 'PE-CAP',
    'PE-CE', 'PE-CM', 'PE-FA', 'PE-Glc', 'PE-GlcA', 'PE-GlcK', 'PE-HNE',
    'PE-MDA', 'PE-NMe', 'PE-NMe2', 'PEt', 'PEtOH', 'PGP', 'PIM1', 'PIM2',
    'PIM3', 'PIM4', 'PIM5', 'PIM6', 'PIMIP', 'PMeOH', 'PPA', 'PS-CAP',
    'PS-MDA', 'PT', 'PlsA', 'PlsCho', 'PlsEtn', 'PlsGro', 'PlsIns',
    'PlsSer', 'PnC', 'PnE',
    'PIP', 'PIP2', 'PIP3', "PIP(3')", "PIP(4')", "PIP(5')",
    "PIP2(3',4')", "PIP2(3',5')", "PIP2(4',5')", "PIP3(3',4',5')",
}

class PhosphoLipidHandler(_ChainHandler):
    EVENTS_BY_DIALECT = _build_events_for("GP")

    def on_accept(self):
        if self.valid and (self.chains or self.current_chain["carbons"] > 0):
            if self.current_chain["carbons"] > 0 or self.delimiter is not None:
                self.chains.append(self.current_chain)

            # pygoslin rejects a FattyAcid with 1 carbon; 0:0 stays valid as a placeholder.
            if any(chain["carbons"] == 1 for chain in self.chains):
                self.content = None
                return


            real_chains = sum(1 for chain in self.chains if chain.get("carbons", 0) > 0)

            match self.headgroup:
                case hg if hg in LYSO_FORMS:
                    if real_chains != 1:
                        self.valid = False
                
                case hg if hg in STANDARD_CLASSES:
                    if self.delimiter is None:
                        if real_chains != 1:
                            self.valid = False
                    else:
                        if real_chains != 2:
                            self.valid = False
                
                case 'LCL':
                    if self.delimiter is None:
                        if real_chains != 1:
                            self.valid = False
                    elif self.delimiter == "/":
                        if len(self.chains) != 4 or real_chains != 3:
                            self.valid = False
                    else:
                        if real_chains != 3:
                            self.valid = False
                
                case 'CL':
                    if self.delimiter is None:
                        if real_chains != 1:
                            self.valid = False
                    else:
                        if real_chains != 4:
                            self.valid = False


            if self.valid:
                self.content = ParsedLipid(self.headgroup, self.chains, self.delimiter, 'GP' )

            else:
                self.content = None
        else:
            self.content = None


LCB_ONLY = {
    'SPB', 'LCB', 'SPH', 'Sph', 'So', 'Sa', 'SPA',
    'SPBP', 'LCBP', 'S1P', 'SIP', 'SPH-P', 'Sa1P',
}

class SphingoLipidHandler(_ChainHandler):
    EVENTS_BY_DIALECT = _build_events_for("SP")

    def on_accept(self):
        if self.valid and (self.chains or self.current_chain["carbons"] > 0):
            if self.current_chain["carbons"] > 0 or self.delimiter is not None:
                self.chains.append(self.current_chain)

            if any(chain["carbons"] == 1 for chain in self.chains):
                self.content = None
                return

            if self.headgroup in LCB_ONLY and sum(chain["carbons"] > 0 for chain in self.chains) != 1:
                self.content = None
                return

            self.content = ParsedLipid(self.headgroup, self.chains, self.delimiter, 'SP' )

        else:
            self.content = None


class SterolHandler(_ChainHandler):
    EVENTS_BY_DIALECT = _build_events_for("ST")

    def on_accept(self):
        if self.valid:
            if self.current_chain["carbons"] > 0 or self.delimiter is not None or self.reading_unsaturations:
                self.chains.append(self.current_chain)

            if any(chain["carbons"] == 1 for chain in self.chains):
                self.content = None
                return

            self.content = ParsedLipid(self.headgroup, self.chains, self.delimiter, 'ST' )

        else:
            self.content = None


# -------------------- from parsers/headgroup_router.py --------------------
# Routes headgroup name to lipid type and appropriate chain grammar.
# Usage: chain_type, handler_class = route(headgroup)

HEADGROUP_MAP = {
    # Glycerolipids
    'MG': ('GL', GlyceroLipidHandler),
    'DG': ('GL', GlyceroLipidHandler),
    'TG': ('GL', GlyceroLipidHandler),

    # Sphingolipids
    'ACer': ('SP', SphingoLipidHandler),
    'Cer': ('SP', SphingoLipidHandler),
    'CerPE': ('SP', SphingoLipidHandler),
    'CerP': ('SP', SphingoLipidHandler),
    'EPC': ('SP', SphingoLipidHandler),
    'EPC(PE-Cer)': ('SP', SphingoLipidHandler),
    'FMC-5': ('SP', SphingoLipidHandler),
    'FMC-6': ('SP', SphingoLipidHandler),
    'Gal Cer': ('SP', SphingoLipidHandler),
    'GB3': ('SP', SphingoLipidHandler),
    'Gb3': ('SP', SphingoLipidHandler),
    'GB4': ('SP', SphingoLipidHandler),
    'Gb4': ('SP', SphingoLipidHandler),
    'GD1': ('SP', SphingoLipidHandler),
    'Gd1': ('SP', SphingoLipidHandler),
    'GD2': ('SP', SphingoLipidHandler),
    'Gd2': ('SP', SphingoLipidHandler),
    'GD3': ('SP', SphingoLipidHandler),
    'Gd3': ('SP', SphingoLipidHandler),
    'GIPC': ('SP', SphingoLipidHandler),
    'Glc Cer': ('SP', SphingoLipidHandler),
    'GM1': ('SP', SphingoLipidHandler),
    'Gm1': ('SP', SphingoLipidHandler),
    'GM2': ('SP', SphingoLipidHandler),
    'Gm2': ('SP', SphingoLipidHandler),
    'GM3': ('SP', SphingoLipidHandler),
    'Gm3': ('SP', SphingoLipidHandler),
    'GM4': ('SP', SphingoLipidHandler),
    'Gm4': ('SP', SphingoLipidHandler),
    'GM5': ('SP', SphingoLipidHandler),
    'Gm5': ('SP', SphingoLipidHandler),
    'GP1': ('SP', SphingoLipidHandler),
    'Gp1': ('SP', SphingoLipidHandler),
    'GQ1': ('SP', SphingoLipidHandler),
    'Gq1': ('SP', SphingoLipidHandler),
    'GT1': ('SP', SphingoLipidHandler),
    'Gt1': ('SP', SphingoLipidHandler),
    'GT2': ('SP', SphingoLipidHandler),
    'Gt2': ('SP', SphingoLipidHandler),
    'GT3': ('SP', SphingoLipidHandler),
    'Gt3': ('SP', SphingoLipidHandler),
    'Hex2Cer': ('SP', SphingoLipidHandler),
    'Hex3Cer': ('SP', SphingoLipidHandler),
    'HexCer': ('SP', SphingoLipidHandler),
    'IPC': ('SP', SphingoLipidHandler),
    'La': ('SP', SphingoLipidHandler),
    'LCB': ('SP', SphingoLipidHandler),
    'LCBP': ('SP', SphingoLipidHandler),
    'LHexCer': ('SP', SphingoLipidHandler),
    'LHex2Cer': ('SP', SphingoLipidHandler),
    'LHex3Cer': ('SP', SphingoLipidHandler),
    'LIPCS': ('SP', SphingoLipidHandler),
    'LSM': ('SP', SphingoLipidHandler),
    'M(IP)2C': ('SP', SphingoLipidHandler),
    'MIPC': ('SP', SphingoLipidHandler),
    'MIP2C': ('SP', SphingoLipidHandler),
    'PE-Cer': ('SP', SphingoLipidHandler),
    'PI-Cer': ('SP', SphingoLipidHandler),
    'Sa1P': ('SP', SphingoLipidHandler),
    'Sa': ('SP', SphingoLipidHandler),
    'SHexCer': ('SP', SphingoLipidHandler),
    'SIP': ('SP', SphingoLipidHandler),
    'SM': ('SP', SphingoLipidHandler),
    'So': ('SP', SphingoLipidHandler),
    'SPA': ('SP', SphingoLipidHandler),
    'SPBP': ('SP', SphingoLipidHandler),
    'SPB': ('SP', SphingoLipidHandler),
    'SPH-P': ('SP', SphingoLipidHandler),
    'SPH': ('SP', SphingoLipidHandler),
    'Sph': ('SP', SphingoLipidHandler),
    'S1P': ('SP', SphingoLipidHandler),

    # Sphingolipids (Shorthand2020 sl_hg_*, Goslin hg_lsl/hg_dsl, LipidMaps hg_lsl)
    'GalCer': ('SP', SphingoLipidHandler),
    'LacCer': ('SP', SphingoLipidHandler),
    'SL': ('SP', SphingoLipidHandler),
    'LIPC': ('SP', SphingoLipidHandler),
    'HexSph': ('SP', SphingoLipidHandler),
    'GlcSph': ('SP', SphingoLipidHandler),
    'GalSph': ('SP', SphingoLipidHandler),
    'SPC': ('SP', SphingoLipidHandler),
    'SPA1P': ('SP', SphingoLipidHandler),
    "S(3')HexCer": ('SP', SphingoLipidHandler),
    "S(3')GalCer": ('SP', SphingoLipidHandler),

    # Phospholipids
    'LPA': ('GP', PhosphoLipidHandler),
    'LPC': ('GP', PhosphoLipidHandler),
    'LPE': ('GP', PhosphoLipidHandler),
    'LPG': ('GP', PhosphoLipidHandler),
    'LPI': ('GP', PhosphoLipidHandler),
    'LPS': ('GP', PhosphoLipidHandler),
    'PA': ('GP', PhosphoLipidHandler),
    'PC': ('GP', PhosphoLipidHandler),
    'PE': ('GP', PhosphoLipidHandler),
    'PG': ('GP', PhosphoLipidHandler),
    'PI': ('GP', PhosphoLipidHandler),
    'PS': ('GP', PhosphoLipidHandler),
    'BMP': ('GP', PhosphoLipidHandler),
    'CL': ('GP', PhosphoLipidHandler),
    'LCL': ('GP', PhosphoLipidHandler),


    # Phospholipids — 1 chain (Goslin hg_lpl, LipidMaps hg_lpl)
    'CPA': ('GP', PhosphoLipidHandler),
    'LCDPDAG': ('GP', PhosphoLipidHandler),
    'LDMPE': ('GP', PhosphoLipidHandler),
    'LMMPE': ('GP', PhosphoLipidHandler),
    'LPIM1': ('GP', PhosphoLipidHandler),
    'LPIM2': ('GP', PhosphoLipidHandler),
    'LPIM3': ('GP', PhosphoLipidHandler),
    'LPIM4': ('GP', PhosphoLipidHandler),
    'LPIM5': ('GP', PhosphoLipidHandler),
    'LPIM6': ('GP', PhosphoLipidHandler),
    'LPIMIP': ('GP', PhosphoLipidHandler),
    'LPIN': ('GP', PhosphoLipidHandler),
    'PE-isoLG': ('GP', PhosphoLipidHandler),

    # Phospholipids — 2 chains (Shorthand2020 pl_hg_double, Goslin hg_pl, LipidMaps hg_dpl)
    '6-Ac-Glc-GP': ('GP', PhosphoLipidHandler),
    'AC2SGL': ('GP', PhosphoLipidHandler),
    'CDP-DAG': ('GP', PhosphoLipidHandler),
    'CDP-DG': ('GP', PhosphoLipidHandler),
    'CDPDAG': ('GP', PhosphoLipidHandler),
    'DAT': ('GP', PhosphoLipidHandler),
    'DMPE': ('GP', PhosphoLipidHandler),
    'GPA': ('GP', PhosphoLipidHandler),
    'GPC': ('GP', PhosphoLipidHandler),
    'GPCho': ('GP', PhosphoLipidHandler),
    'GPE': ('GP', PhosphoLipidHandler),
    'GPEtn': ('GP', PhosphoLipidHandler),
    'GPG': ('GP', PhosphoLipidHandler),
    'GPGro': ('GP', PhosphoLipidHandler),
    'GPI': ('GP', PhosphoLipidHandler),
    'GPIns': ('GP', PhosphoLipidHandler),
    'GPS': ('GP', PhosphoLipidHandler),
    'GPSer': ('GP', PhosphoLipidHandler),
    'Glc-DG': ('GP', PhosphoLipidHandler),
    'Glc-GP': ('GP', PhosphoLipidHandler),
    'LBPA': ('GP', PhosphoLipidHandler),
    'MMPE': ('GP', PhosphoLipidHandler),
    'PE-CA': ('GP', PhosphoLipidHandler),
    'PE-CAP': ('GP', PhosphoLipidHandler),
    'PE-CE': ('GP', PhosphoLipidHandler),
    'PE-CM': ('GP', PhosphoLipidHandler),
    'PE-FA': ('GP', PhosphoLipidHandler),
    'PE-Glc': ('GP', PhosphoLipidHandler),
    'PE-GlcA': ('GP', PhosphoLipidHandler),
    'PE-GlcK': ('GP', PhosphoLipidHandler),
    'PE-HNE': ('GP', PhosphoLipidHandler),
    'PE-MDA': ('GP', PhosphoLipidHandler),
    'PE-NMe': ('GP', PhosphoLipidHandler),
    'PE-NMe2': ('GP', PhosphoLipidHandler),
    'PEt': ('GP', PhosphoLipidHandler),
    'PEtOH': ('GP', PhosphoLipidHandler),
    'PGP': ('GP', PhosphoLipidHandler),
    'PIM1': ('GP', PhosphoLipidHandler),
    'PIM2': ('GP', PhosphoLipidHandler),
    'PIM3': ('GP', PhosphoLipidHandler),
    'PIM4': ('GP', PhosphoLipidHandler),
    'PIM5': ('GP', PhosphoLipidHandler),
    'PIM6': ('GP', PhosphoLipidHandler),
    'PIMIP': ('GP', PhosphoLipidHandler),
    'PMeOH': ('GP', PhosphoLipidHandler),
    'PPA': ('GP', PhosphoLipidHandler),
    'PS-CAP': ('GP', PhosphoLipidHandler),
    'PS-MDA': ('GP', PhosphoLipidHandler),
    'PT': ('GP', PhosphoLipidHandler),
    'PlsA': ('GP', PhosphoLipidHandler),
    'PlsCho': ('GP', PhosphoLipidHandler),
    'PlsEtn': ('GP', PhosphoLipidHandler),
    'PlsGro': ('GP', PhosphoLipidHandler),
    'PlsIns': ('GP', PhosphoLipidHandler),
    'PlsSer': ('GP', PhosphoLipidHandler),
    'PnC': ('GP', PhosphoLipidHandler),
    'PnE': ('GP', PhosphoLipidHandler),

    # Phosphoinositol phosphates — 2 chains like PI (Shorthand2020 hg_pip, Goslin hg_pip,
    # LipidMaps hg_dpl). Only the seven valid position combinations; Shorthand2020 spelling.
    'PIP': ('GP', PhosphoLipidHandler),
    'PIP2': ('GP', PhosphoLipidHandler),
    'PIP3': ('GP', PhosphoLipidHandler),
    "PIP(3')": ('GP', PhosphoLipidHandler),
    "PIP(4')": ('GP', PhosphoLipidHandler),
    "PIP(5')": ('GP', PhosphoLipidHandler),
    "PIP2(3',4')": ('GP', PhosphoLipidHandler),
    "PIP2(3',5')": ('GP', PhosphoLipidHandler),
    "PIP2(4',5')": ('GP', PhosphoLipidHandler),
    "PIP3(3',4',5')": ('GP', PhosphoLipidHandler),

    # Sterols
    'ST 27:1;O': ('ST', SterolHandler),
    'ST 27:2;O': ('ST', SterolHandler),
    'ST 28:1;O': ('ST', SterolHandler),    
    'ST 28:2;O': ('ST', SterolHandler),
    'ST 28:3;O': ('ST', SterolHandler),
    'ST 29:1;O': ('ST', SterolHandler),
    'ST 29:2;O': ('ST', SterolHandler),
    'ST 30:2;O': ('ST', SterolHandler),

    'SE 27:1': ('ST', SterolHandler),
    'SE 27:2': ('ST', SterolHandler),
    'SE 28:1': ('ST', SterolHandler),
    'SE 28:2': ('ST', SterolHandler),
    'SE 28:3': ('ST', SterolHandler),
    'SE 29:1': ('ST', SterolHandler),    
    'SE 29:2': ('ST', SterolHandler),
    'SE 30:2': ('ST', SterolHandler),

    # Sterols missing from Shorthand2020's sterol_definition / sterol_ester_definition

    'ST 27:0;O;S': ('ST', SterolHandler),
    'ST 27:1;O;S': ('ST', SterolHandler),
    'ST 28:1;O;S': ('ST', SterolHandler),
    'ST 28:2;O;S': ('ST', SterolHandler),
    'ST 29:1;O;S': ('ST', SterolHandler),
    "ST 27:1;O;Hex": ('ST', SterolHandler),
    "ST 28:1;O;Hex": ('ST', SterolHandler),
    "ST 28:2;O;Hex": ('ST', SterolHandler),


}


ALIASES = {
    'MAG': 'MG', 'DAG': 'DG', 'TAG': 'TG',
    'lysoPA': 'LPA', 'LysoPA': 'LPA',
    'lysoPC': 'LPC', 'LysoPC': 'LPC',
    'lysoPE': 'LPE', 'LysoPE': 'LPE',
    'lysoPG': 'LPG', 'LysoPG': 'LPG',
    'lysoPI': 'LPI', 'LysoPI': 'LPI',
    'lysoPS': 'LPS', 'LysoPS': 'LPS',
    'LysoSM': 'LSM',
    'MLCL': 'LCL',
    'Cholesterol': 'ST 27:1;O', 
    'cholesterol': 'ST 27:1;O',
    'CE': 'SE 27:1', 
    'ChE': 'SE 27:1',
    'Cholesteryl ester': 'SE 27:1', 
    'Cholesterol ester': 'SE 27:1',
    'ChoE': 'SE 27:1',
    'CholE': 'SE 27:1',
    'Chol': 'ST 27:1;O',
    'PIP1': 'PIP',
    "PIP[3']": "PIP(3')", "PIP[4']": "PIP(4')", "PIP[5']": "PIP(5')",
    "PIP2[3',4']": "PIP2(3',4')", "PIP2[3',5']": "PIP2(3',5')", "PIP2[4',5']": "PIP2(4',5')",
    "PIP3[3',4',5']": "PIP3(3',4',5')",
}

HEADGROUP_ETHER = {}
for _base in ('PA', 'PC', 'PE', 'PG', 'PI', 'PS', 'PIP', 'PIP2', 'PIP3',
              'LPA', 'LPC', 'LPE', 'LPG', 'LPI', 'LPS',
              'MG', 'DG', 'TG'):
    HEADGROUP_ETHER[_base + '-O'] = (_base, 'O-')
    HEADGROUP_ETHER[_base + '-o'] = (_base, 'O-')
    HEADGROUP_ETHER[_base + '-P'] = (_base, 'P-')
    HEADGROUP_ETHER[_base + '-p'] = (_base, 'P-')

def _index_headgroups(names):
    index = {}
    for name in names:
        index.setdefault(name[0], set()).add(len(name))
    return {char: sorted(lengths, reverse=True) for char, lengths in index.items()}


_LOOKUP = set(HEADGROUP_MAP) | set(ALIASES) | set(HEADGROUP_ETHER)
_HEADGROUP_LENGTHS = _index_headgroups(_LOOKUP)


def split_headgroup(text):
    """Returns (headgroup, chain_part), or (None, None) if nothing matches."""
    if not text:
        return None, None
    for length in _HEADGROUP_LENGTHS.get(text[0], ()):
        if length <= len(text) and text[:length] in _LOOKUP:
            name = text[:length]
            rest = text[length:]
            if rest.startswith(" "):
                rest = rest[1:]
            if name in HEADGROUP_ETHER:
                base, marker = HEADGROUP_ETHER[name]
                return base, marker + rest
            return ALIASES.get(name, name), rest
    return None, None


def route(headgroup):
    """Returns (chain_type, handler_class) for headgroup, or (None, None) if not found."""
    if headgroup in HEADGROUP_MAP:
        return HEADGROUP_MAP[headgroup]
    return None, None

START_STATE = {
    'MG': "mg_chain_1", 'DG': "dg_chain_1", 'TG': "tg_chain_1",

    'LPA': "l_chain_1", 'LPC': "l_chain_1", 'LPE': "l_chain_1",
    'LPG': "l_chain_1", 'LPI': "l_chain_1", 'LPS': "l_chain_1",

    'PA': "p_chain_1", 'PC': "p_chain_1", 'PE': "p_chain_1",
    'PG': "p_chain_1", 'PI': "p_chain_1", 'PS': "p_chain_1",

    'BMP': "bmp_chain_1", 'CL': "cl_chain_1", 'LCL': "lcl_chain_1",
}

for _name in ('CPA', 'LCDPDAG', 'LDMPE', 'LMMPE', 'LPIM1', 'LPIM2', 'LPIM3',
              'LPIM4', 'LPIM5', 'LPIM6', 'LPIMIP', 'LPIN', 'PE-isoLG'):
    START_STATE[_name] = "l_chain_1"

for _name in ('6-Ac-Glc-GP', 'AC2SGL', 'CDP-DAG', 'CDP-DG', 'CDPDAG', 'DAT', 'DMPE',
              'GPA', 'GPC', 'GPCho', 'GPE', 'GPEtn', 'GPG', 'GPGro', 'GPI', 'GPIns',
              'GPS', 'GPSer', 'Glc-DG', 'Glc-GP', 'LBPA', 'MMPE', 'PE-CA', 'PE-CAP',
              'PE-CE', 'PE-CM', 'PE-FA', 'PE-Glc', 'PE-GlcA', 'PE-GlcK', 'PE-HNE',
              'PE-MDA', 'PE-NMe', 'PE-NMe2', 'PEt', 'PEtOH', 'PGP', 'PIM1', 'PIM2',
              'PIM3', 'PIM4', 'PIM5', 'PIM6', 'PIMIP', 'PMeOH', 'PPA', 'PS-CAP',
              'PS-MDA', 'PT', 'PlsA', 'PlsCho', 'PlsEtn', 'PlsGro', 'PlsIns',
              'PlsSer', 'PnC', 'PnE',
              'PIP', 'PIP2', 'PIP3', "PIP(3')", "PIP(4')", "PIP(5')",
              "PIP2(3',4')", "PIP2(3',5')", "PIP2(4',5')", "PIP3(3',4',5')"):
    START_STATE[_name] = "p_chain_1"


def get_start_state(chain_type, headgroup):
    """Returns the grammar rule the FSM starts from, or None."""
    state = START_STATE.get(headgroup)
    if state:
        return state
    if chain_type == 'SP':
        return "sp_chain_1"
    if chain_type == 'ST':
        if headgroup.startswith('ST'):
            return "st_chain_1"
        if headgroup.startswith('SE'):
            return "se_chain_1"
    return None
