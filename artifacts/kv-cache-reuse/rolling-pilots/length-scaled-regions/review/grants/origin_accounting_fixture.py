"""Show the extra row-zero read when the ranked core and origins omit it."""
import json
from pathlib import Path
import sys

import numpy as np


repo, pack = map(Path, sys.argv[1:])
sys.path.insert(0, str(pack))
import scaled_pick as subject

subject.setup(repo, True)


class KeyReads:
    def __init__(self, words):
        self.words = words
        self.rows = set()

    def __getitem__(self, ids):
        self.rows.update(map(int, ids))
        return self.words[ids]


pool = 1040
visible = pool + 1
key = np.zeros((visible, 128), dtype="<u2")
key[0, 0] = 0xC200  # BF16 -32
key[1025:pool, 0] = 0xC200
values = np.zeros_like(key)
values[:, 0] = 0x3F80
query = np.zeros((4, 128))
query[:, 0] = 8
retained = np.r_[np.arange(1, 1025), pool]
reads = KeyReads(key)
origin, origins = subject.base_shift(query, reads, pool, visible)
assert reads.rows == {0, pool}
assert origins.tolist() == [pool] * 4
_, upper = subject.enclose_weights(subject.exact_dots(query, subject.decode(key)), origin)
regions = subject.caps_grant(upper, retained, pool, 16, 0, True)
baseline = dict(split=dict(query_K_B=256*visible), common=dict(V_B=256*visible),
                signed=dict(query_K_B=256*visible))
report, _ = subject.run(query, reads, values, pool, visible, origin, origins, retained, 4096,
                        regions, [1, 2, 3, 4], 1.0, "mass-one", 1, baseline, True)
assert report["issued"] and report["prefix_proposals"] == 0
assert len(reads.rows) == report["paid_K_rows"] + 1
print(json.dumps(dict(origin_rows=origins.tolist(), row_zero_retained=0 in retained,
                      proposals=report["prefix_proposals"], seen_key_rows=len(reads.rows),
                      reported_key_rows=report["paid_K_rows"], missing_raw_K_bytes=256),
                 indent=2, sort_keys=True))
