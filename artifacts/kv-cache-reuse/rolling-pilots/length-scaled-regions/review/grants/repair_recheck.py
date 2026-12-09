"""Check raw and slack ledger accounting on the missing-origin regression."""
from contextlib import redirect_stdout
from hashlib import sha256
import io
import json
from pathlib import Path
import sys

import numpy as np


repo, original, repaired = map(Path, sys.argv[1:])
expected = {"adaptive.py", "scaled_pick.py", "slack.py", "spotcheck.py", "paired_probe.py"}
changed = {source.name for source in original.glob("*.py")
           if source.read_bytes() != (repaired / source.name).read_bytes()}
assert changed == expected

sys.path.insert(0, str(repaired))
import scaled_pick as subject
import slack

subject.setup(repo, True)
slack.a = subject
slack.verify = subject.verify


class ReadTrace:
    def __init__(self, source):
        self.source = source
        self.addresses = set()

    def __getitem__(self, key):
        self.addresses.update(int(i) for i in key)
        return self.source[key]


pool = 1040
visible = pool + 1
keys = np.zeros((visible, 128), "<u2")
keys[0, 0] = keys[1025:pool, 0] = 0xC200
values = np.zeros_like(keys)
values[:, 0] = 0x3F80
query = np.zeros((4, 128))
query[:, 0] = 8
retained = np.r_[np.arange(1, 1025), pool]
traced = ReadTrace(keys)
origin, origin_rows = subject.base_shift(query, traced, pool, visible)
assert origin_rows.tolist() == [pool] * 4 and traced.addresses == {0, pool}
keys_decoded, values_decoded = subject.decode(keys), subject.decode(values)
scores = subject.exact_dots(query, keys_decoded)
_, upper = subject.enclose_weights(scores, origin)
caps = subject.caps_grant(upper, retained, pool, 16, 0, True)
nominal = np.exp((query @ keys_decoded.T - (query @ keys_decoded[-1])[:, None]) / np.sqrt(128))
seed = [1, 2, 3, 4]
tape = subject.p.ref.ClockForest(subject.p.ref.dyadic_roots(pool), seed).complete(pool)
baseline = dict(split=dict(query_K_B=256 * visible), common=dict(V_B=256 * visible),
                signed=dict(query_K_B=256 * visible), shared_mark_sha256=subject.sha(tape.astype("<f8")))
row, work = subject.run(query, traced, values, pool, visible, origin, origin_rows, retained,
                        4096, caps, seed, 1.0, "mass-one", 1, baseline, True)
assert row["issued"] and row["prefix_proposals"] == 0
assert row["paid_K_rows"] == len(traced.addresses) == 1026
assert row["additional_K_over_paid_origin_and_core_B"] == 0
with redirect_stdout(io.StringIO()):
    slack.compared(row, work, scores, nominal, keys_decoded, values_decoded,
                   pool, retained, caps, baseline, origin, True)
assert row["physical_budget"]["initial_core_K_and_meta_B"] == row["K_B"]
assert row["physical_budget"]["new_key_rows"] == 0
print(json.dumps(dict(origin_rows=row["origin_rows"], read_K_rows=row["paid_K_rows"],
                      new_key_rows=row["physical_budget"]["new_key_rows"],
                      K_B=row["K_B"], V_B=row["V_B"], output_sha256=row["output_sha256"],
                      source_hashes={name: sha256((repaired / name).read_bytes()).hexdigest()
                                     for name in sorted(changed)}), indent=2, sort_keys=True))
