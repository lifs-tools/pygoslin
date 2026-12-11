"""
Every data and result location of the regular parser's tests, benchmarks and tools,
in one place. ROOT is this folder (pygoslin/tests/regular/); CODE_ROOT is the folder
that contains the pygoslin package, from which every script is run:
    python -m pygoslin.tests.regular.<folder>.<script>
The regular grammars are not here: they belong to the parser and are defined in
pygoslin/parser/RegularParser/Grammar.py (GRAMMAR_FILES, under pygoslin/data/goslin/RegularGrammars).
"""
from pathlib import Path

ROOT          = Path(__file__).resolve().parent            # pygoslin/tests/regular/
CODE_ROOT     = ROOT.parents[2]                            # folder containing the pygoslin package
DATASETS_DIR  = ROOT / "datasets"
RESULTS_DIR   = DATASETS_DIR / "results"
REAL_DATA_DIR = DATASETS_DIR / "real"                      # published supplementary tables
PYGOSLIN_TESTFILES = CODE_ROOT / "pygoslin" / "data" / "goslin" / "testfiles"


def resolve(path):
    """Command-line paths: absolute ones as given, relative ones against ROOT,
    so 'datasets/x.csv' works whichever folder the script is started from."""
    path = Path(path)
    return path if path.is_absolute() else ROOT / path


def output_file(path):
    """Command-line output files: a bare file name goes into RESULTS_DIR,
    anything with a folder in it is handled like resolve()."""
    path = Path(path)
    return RESULTS_DIR / path if path.parent == Path(".") else resolve(path)


def short(path):
    """Path relative to ROOT for printing, or as-is when it lies outside."""
    try:
        return Path(path).resolve().relative_to(ROOT).as_posix()
    except ValueError:
        return str(path)
