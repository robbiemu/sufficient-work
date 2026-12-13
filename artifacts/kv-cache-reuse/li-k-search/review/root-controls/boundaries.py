"""Root reproduction of independently reported static failures and paid recovery."""
import json
from pathlib import Path
import sys

import numpy as np

SUBJECT = Path(__file__).resolve().parents[2] / 'local-envelope'
sys.path.insert(0, str(SUBJECT))
import geometry
import boundary

keys = np.zeros((128, 128), '<u2')
queries = np.zeros((2, 128), 'i8')
queries[0, 0] = 1
failures = []
for bits in (0, 2, 4):
    index = geometry.build(keys, np.arange(128, dtype='<u4'), bits, 'time')
    try:
        geometry.read_bounds(index, queries, 0)
    except OverflowError as error:
        failures.append({'bits': bits, 'failure': str(error)})
assert len(failures) == 3
out = {'static_zero_pool_overflow': failures,
       'zero_value_fallback': boundary.fixture(False),
       'zero_floor_positive_value_fallback': boundary.fixture(True)}
print(json.dumps(out, indent=2, sort_keys=True))
