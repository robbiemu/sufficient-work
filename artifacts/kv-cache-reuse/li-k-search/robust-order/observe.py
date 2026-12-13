"""Use the corrected dense observer at this reader's 0.039 RMS tolerance."""
from fractions import Fraction
import importlib.util
from pathlib import Path


_path = Path(__file__).resolve().parents[1] / "projection" / "observer.py"
_spec = importlib.util.spec_from_file_location("li_k_original_rms_observer", _path)
_observer = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(_observer)


def audit(rows, query, output):
    return _observer.audit(rows, query, output, Fraction(39, 1000))
