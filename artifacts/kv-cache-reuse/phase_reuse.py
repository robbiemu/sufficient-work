"""Check a relative-position score shortcut on same-token greedy layer-zero pairs."""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from replay_join import read_operands, sha, stats, write_gzip
from replay_li_levels import decode


def run(captures, manifest):
    pin = json.loads(manifest.read_bytes())
    rows = []
    for prompt in pin["prompts"]:
        name, checksum = next((f, d) for f, d in prompt["layer_file_sha256"].items()
                              if int(Path(f).stem.rsplit("_", 1)[-1]) == 0)
        qraw, kraw, _ = read_operands(captures, prompt, name, checksum)
        tok = np.load(captures / prompt["id"] / "token_ids.npy", allow_pickle=False)
        assert sha256_words(tok) == prompt["token_ids_sha256_le_u32"]
        pos = prompt["query_positions"]
        for group in (0, 1):
            q = decode(qraw[:, group * 6:(group + 1) * 6])
            k = decode(kraw[:, group])
            scores = (q.reshape(-1, q.shape[-1]) @ k.T / math.sqrt(q.shape[-1])).reshape(len(q), 6, len(k))
            for late in range(len(pos)):
                a = pos[late]
                for early in range(late):
                    b = pos[early]
                    if tok[a] != tok[b]:
                        continue
                    earlier = np.arange(b + 1)
                    later = earlier + (a - b)
                    same_class = tok[later] == tok[earlier]
                    comparison = scores[late][:, later[same_class]] - scores[early][:, earlier[same_class]]
                    span = np.ptp(comparison, axis=1)
                    rows.append(dict(prompt=prompt["id"], workload=prompt["workload"], group=group,
                                     offsets=[early, late], token=int(tok[a]), matching_lags=int(same_class.sum()),
                                     span=span.tolist(),
                                     best_uniform_two_query_error=float(span.max() / 4),
                                     radius_over_5pct_sufficiency=bool(span.max() / 4 > math.asinh(.05))))
        print(prompt["id"], flush=True)
    return rows


def sha256_words(tokens):
    import hashlib
    assert tokens.ndim == 1 and tokens.dtype == np.dtype("<u4")
    return hashlib.sha256(tokens.astype("<u4", copy=False).tobytes()).hexdigest()


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("capture", "manifest", "output"):
        ap.add_argument(name, type=Path)
    a = ap.parse_args()
    rows = run(a.capture, a.manifest)
    summary = {}
    for w in sorted({r["workload"] for r in rows}):
        selected = [r for r in rows if r["workload"] == w]
        summary[w] = dict(calls=len(selected), matching=stats(r["matching_lags"] for r in selected),
                          error_floor=stats(r["best_uniform_two_query_error"] for r in selected),
                          exceeding=sum(r["radius_over_5pct_sufficiency"] for r in selected))
    write_gzip(a.output, dict(source_sha256=sha(Path(__file__)), manifest_sha256=sha(a.manifest),
                              rows=rows, summary=summary))


if __name__ == "__main__":
    main()
