"""
The result of a successful parse (ParsedLipid) and the pygoslin object built from it
on demand (create_lipid, with the faster FastSpecies/FastMolecularSpecies/FastSnPosition).
"""
from pygoslin.domain.Element import Element
from pygoslin.domain.FattyAcid import FattyAcid
from pygoslin.domain.FunctionalGroup import get_functional_group
from pygoslin.domain.HeadGroup import HeadGroup
from pygoslin.domain.LipidAdduct import LipidAdduct
from pygoslin.domain.LipidClass import all_lipids
from pygoslin.domain.LipidCompleteStructure import LipidCompleteStructure
from pygoslin.domain.LipidExceptions import LipidException
from pygoslin.domain.LipidFaBondType import LipidFaBondType
from pygoslin.domain.LipidLevel import LipidLevel
from pygoslin.domain.LipidMolecularSpecies import LipidMolecularSpecies
from pygoslin.domain.LipidSnPosition import LipidSnPosition
from pygoslin.domain.LipidSpecies import LipidSpecies
from pygoslin.domain.LipidSpeciesInfo import LipidSpeciesInfo

# -------------------- from parsers/fast_domain.py --------------------
# Faster drop-in subclasses of the pygoslin domain classes used by lipid_builder.
#
# Motivation
# ----------
# Profiling create_lipid on 3300 sphingolipids showed one dominant line:
#
#     LipidSpeciesInfo.py:88
#     88   6000   25672507.0   4278.8   76.0   self.num_carbon += fa.get_elements()[Element.C]
#
#     2.567 s / 6000 calls -- 76% of LipidSpeciesInfo.add, 51% of create_lipid
#
# Maintenance note
# ----------------
# FastSpecies.__init__ and FastInfo.add are copies of the upstream bodies as of
# pygoslin in this repository (LipidSpecies.py lines 40-52, LipidSpeciesInfo.py
# lines 69-89). If those files are ever updated, these two methods need to be re-checked.

_LCB = frozenset((LipidFaBondType.LCB_REGULAR, LipidFaBondType.LCB_EXCEPTION))
_ETHER = frozenset((LipidFaBondType.ETHER_PLASMENYL, LipidFaBondType.ETHER_PLASMANYL))


def carbon_count(fg):
    fg.compute_elements()
    carbons = fg.elements[Element.C]
    for fg_list in fg.functional_groups.values():
        for child in fg_list:
            carbons += carbon_count(child) * child.count
    return carbons


class FastInfo(LipidSpeciesInfo):

    def add(self, fa):
        bond_type = fa.lipid_FA_bond_type

        if bond_type in _ETHER and bond_type not in _LCB:
            self.num_ethers += 1
            self.lipid_FA_bond_type = LipidFaBondType.ETHER_PLASMANYL
            self.extended_class = bond_type

        elif bond_type in _LCB:
            self.lipid_FA_bond_type = bond_type

        else:
            self.num_specified_fa += 1

        for fg, fg_list in fa.functional_groups.items():
            if fg not in self.functional_groups:
                self.functional_groups[fg] = []
            for func_group in fg_list:
                self.functional_groups[fg].append(func_group.copy())

        self.num_carbon += carbon_count(fa)          
        self.double_bonds += fa.get_double_bonds()


class FastSpecies(LipidSpecies):


    def __init__(self, headgroup, fa=[]):
        self.headgroup = headgroup

        self.info = FastInfo(self.headgroup.lipid_class)
        self.info.level = LipidLevel.SPECIES
        self.fa_list = []

        fa_it = len(fa) > 0 and fa[0].lipid_FA_bond_type in _LCB
        for i, fatty_acid in enumerate(fa):
            if i > 0 or not fa_it:
                fatty_acid.name += "%i" % (i + 1 - fa_it)
            fatty_acid.position = -1
            self.info.add(fatty_acid)


class FastMolecularSpecies(LipidMolecularSpecies, FastSpecies):
    """Upstream LipidMolecularSpecies; its super().__init__ lands on FastSpecies."""


class FastSnPosition(LipidSnPosition, FastMolecularSpecies):
    """Upstream LipidSnPosition; its super().__init__ lands on FastMolecularSpecies."""


# -------------------- from parsers/lipid_builder.py --------------------
# Build pygoslin lipid objects from parsed chain data.

_HEADGROUPS = {}
ETHER_BOND = {"O": LipidFaBondType.ETHER_PLASMANYL,
              "P": LipidFaBondType.ETHER_PLASMENYL}


def create_fatty_acid(headgroup_name, carbons, unsaturations, oxygen_count, lipid_type, chain_index, ether = None):
    if ether is not None:
        bond_type = ETHER_BOND[ether]
        fa_name = "FA"

    elif lipid_type == 'SP' and chain_index == 0:
        headgroup = _HEADGROUPS.get(headgroup_name)
        if headgroup is None:
            headgroup = _HEADGROUPS[headgroup_name] = HeadGroup(headgroup_name)
        bond_type = (LipidFaBondType.LCB_EXCEPTION if headgroup.sp_exception else LipidFaBondType.LCB_REGULAR)
        fa_name = "LCB"
        if oxygen_count is None:
            oxygen_count = 2

    
    else:
        bond_type = LipidFaBondType.ESTER
        fa_name = "FA"

    fa = FattyAcid(fa_name, carbons, unsaturations, lipid_FA_bond_type=bond_type)
    if oxygen_count == -1:
        oxygen_count = 1
    if oxygen_count is not None:
        if bond_type == LipidFaBondType.LCB_REGULAR:
            oxygen_count -= 1
        if oxygen_count > 0:
            fa.functional_groups["OH"] = [get_functional_group("OH") for _ in range(oxygen_count)]
    return fa



def create_lipid(headgroup_name, chains, delimiter, lipid_type):
    try:
        headgroup = _HEADGROUPS.get(headgroup_name)
        if headgroup is None:
            headgroup = _HEADGROUPS[headgroup_name] = HeadGroup(headgroup_name)
        fa_list = []
        for chain_index, chain in enumerate(chains):
            fa = create_fatty_acid(
                headgroup_name,
                chain["carbons"],
                chain["unsaturations"],
                chain["oxygen"] if "oxygen" in chain else None,
                lipid_type,
                chain_index,
                chain.get("ether")
            )
            fa_list.append(fa)
            
        if lipid_type in {'ST'}:
            if fa_list:
                lipid = FastSpecies(headgroup, fa_list)
            else:
                lipid = LipidCompleteStructure(headgroup)


        elif delimiter == "_":
            lipid = FastMolecularSpecies(headgroup, fa_list)
        elif delimiter =="/":
            lipid = FastSnPosition(headgroup, fa_list)
        else:
            lipid = FastSpecies(headgroup, fa_list)
        

        lipid_adduct = LipidAdduct()
        lipid_adduct.lipid = lipid
              

        return lipid_adduct

    except Exception:
        return None

# -------------------- from parsers/parsed_lipid.py --------------------
# ParsedLipid: the result of a successful parse.
#
# Holds the chain data the FSM extracted and renders it as a Shorthand2020
# string directly (get_lipid_string without a level).
#
# Every other public attribute or method of pygoslin's LipidAdduct (get_mass,
# get_sum_formula, lipid, get_extended_class, ...) is forwarded via __getattr__:
# the LipidAdduct is built once on first access, kept, and used from then on.
# If it cannot be built, a LipidException is raised.

def _forwarded_names():
    """Public names of LipidAdduct that ParsedLipid hands on to the pygoslin object."""
    names = set()
    for name in dir(LipidAdduct):
        if not name.startswith("_"):
            names.add(name)
    names.add("lipid")
    return frozenset(names)

SEPARATOR_OUT = {"\\": "/", "-": "_"}
ETHER_OUT = {"O": "O-", "P": "P-"}
_HEADGROUP_STRINGS = {}
_POSS_FA = {}
_FORWARDED = _forwarded_names()


class ParsedLipid:

    def __init__(self, headgroup, chains, delimiter, lipid_type, dialect=None):
        self.headgroup = headgroup
        self.chains = chains
        self.delimiter = delimiter
        self.lipid_type = lipid_type
        self.dialect = dialect
        self.annotations = []
        self._lipid_string = None
        self._adduct = None
        self._adduct_built = False
        self.adduct = None
        self.fragment = None
        self.sum_formula = None

    def get_lipid_string(self, level=None):
        if level is not None:
            return self._require_adduct().get_lipid_string(level)

        if self._lipid_string is None:
            self._lipid_string = self._build_string()
        return self._lipid_string

    def _is_regular_lcb(self, chain, index):
        """True for the 1st chain of a SP whose LCB carries the C1 oxygen (LCB_REGULAR in lipid_builder)
        False for Cer/SPB-like exceptions"""
        if self.lipid_type != "SP" or index != 0 or chain.get("ether"):
            return False
        headgroup = _HEADGROUPS.get(self.headgroup)
        if headgroup is None:
            headgroup = _HEADGROUPS[self.headgroup] = HeadGroup(self.headgroup)
        return not headgroup.sp_exception

    def _is_species_level(self):
        """True for species level as pygoslin sees it: no delimiter, and the class has more
        than one fatty-acyl position. Lyso classes (poss_fa = 1, e.g. LPE) are not."""
        if self.delimiter is not None:
            return False
        poss_fa = _POSS_FA.get(self.headgroup)
        if poss_fa is None:
            headgroup = _HEADGROUPS.get(self.headgroup)
            if headgroup is None:
                headgroup = _HEADGROUPS[self.headgroup] = HeadGroup(self.headgroup)
            poss_fa = _POSS_FA[self.headgroup] = all_lipids[headgroup.lipid_class]["poss_fa"]
        return poss_fa > 1


    def _chain_str(self, chain, index):
        ether, unsaturations = chain.get("ether"), chain["unsaturations"]
        if ether == "P" and self._is_species_level():
            ether, unsaturations = "O", unsaturations + 1
        text = f"{ETHER_OUT.get(ether, '')}{chain['carbons']}:{unsaturations}"
        oxygen = chain.get("oxygen")
        if oxygen is None and index == 0 and self.lipid_type == "SP" and not chain.get("ether"):
            oxygen = 2
        if oxygen == -1:
            oxygen = 1  
        if oxygen == 0 and self._is_regular_lcb(chain, index):
            oxygen = 1
        if oxygen is not None and oxygen > 0:
            text += ";O" if oxygen == 1 else f";O{oxygen}"
        return text



    def _build_string(self):
        name = _HEADGROUP_STRINGS.get(self.headgroup)
        if name is None:
            name = _HEADGROUP_STRINGS[self.headgroup] = HeadGroup(self.headgroup).get_lipid_string()
        if not self.chains:
            return name

        separator = self.delimiter if self.delimiter else "/"
        separator = SEPARATOR_OUT.get(separator, separator)
        chains = self.chains

        if (self.lipid_type == "GL" and self.delimiter is not None
                and separator == "/" and len(chains) < 3):
            chains = list(chains) + [{"carbons": 0, "unsaturations": 0}] * (3 - len(chains))

        if self.lipid_type == "ST":
            if self.delimiter is not None:
                chains = chains[1:]
            if not chains:
                return name
            return name + separator + separator.join(
                self._chain_str(c, i) for i, c in enumerate(chains))

        return f"{name} " + separator.join(
            self._chain_str(c, i) for i, c in enumerate(chains))


    def get_adduct(self):
        if not self._adduct_built:
            self._adduct = create_lipid(self.headgroup, self.chains, self.delimiter, self.lipid_type)
            self._adduct_built = True
        return self._adduct

    def _require_adduct(self):
        adduct = self.get_adduct()
        if adduct is None:
            raise LipidException(
                f"could not build pygoslin object for {self.get_lipid_string()!r}"
            )
        return adduct

    def __getattr__(self, name):
        """Called only when normal lookup fails."""
        if name not in _FORWARDED:
            raise AttributeError(f"'ParsedLipid' object has no attribute {name!r}")
        return getattr(self._require_adduct(), name)

    def __str__(self):
        return self.get_lipid_string()

    def __repr__(self):
        return f"ParsedLipid({self.get_lipid_string()!r}, dialect={self.dialect!r})"
