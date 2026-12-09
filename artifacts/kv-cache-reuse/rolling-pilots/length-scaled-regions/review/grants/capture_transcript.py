"""Observe address and cap evidence from the frozen program without editing it."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np


def hash_ids(ids):
    return hashlib.sha256(np.asarray(sorted(ids), dtype="<u4").tobytes()).hexdigest()


pack, path = map(Path, sys.argv[1:3])
sys.path.insert(0, str(pack))
import scaled_pick as subject

original_verify = subject.verify
transcripts = []
caps = {}


def verify(result, work, exact, weights, keys, values, pool, retained, regions,
           baseline, origins, trim):
    answer = original_verify(result, work, exact, weights, keys, values, pool,
                             retained, regions, baseline, origins, trim)
    _, checks, _, proposed, stages, _, _, paid_k = work
    width = 16
    assert all(count == width for _, count, _ in regions)
    grid = result["grid"]
    base_key = f'{len(keys)}_{len(retained)}_{grid}'
    packed = np.zeros((len(origins), pool // width), dtype="<f8")
    for start, count, cap in regions:
        packed[:, start // width] = cap
    caps[base_key] = packed
    paid_v = set(retained).union(*(set(hit) for _, _, hit, _ in checks))
    transcript = dict(visible=len(keys), retained_rows=len(retained), grid=grid,
                      array=base_key, K_ids=hash_ids(paid_k), V_ids=hash_ids(paid_v),
                      proposals=hash_ids(proposed),
                      stages=[hash_ids(i for i, (j, _) in stages.items() if j == level)
                              for level in range(len(result["attempts"]))],
                      checks=[dict(h=int(h), j=j, hit=hash_ids(hit), heavy=hash_ids(hot))
                              for h, j, hit, hot in checks])
    transcripts.append(transcript)
    return answer


subject.verify = verify
sys.argv = [sys.argv[0], *sys.argv[3:]]
subject.main()
path.with_suffix(".json").write_text(json.dumps(transcripts, indent=2, sort_keys=True) + "\n")
np.savez_compressed(path.with_suffix(".npz"), **caps)
