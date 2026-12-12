"""Import the immutable Alice-comparator source without modifying it."""
from pathlib import Path
import sys
from importlib.util import module_from_spec, spec_from_file_location

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / 'aggregate-mass'
sys.path.insert(0, str(PRIOR))
import run as previous
spec = spec_from_file_location('frozen_aggregate_panel', PRIOR / 'panel.py')
prior_panel = module_from_spec(spec)
spec.loader.exec_module(prior_panel)
import replay
from common import PREC, T, UNIT, base_factor
from moment import AMPLITUDE, DIM, LEAF, LINE, block_summary, ceil_div, wire
from progressive import Reader
