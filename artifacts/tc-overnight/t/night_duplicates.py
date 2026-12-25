"""Post-study equivalence classes of prompt tokens. Never load model weights."""
from collections import Counter
from pathlib import Path
import json
import resource
from time import perf_counter

from night_data import SCRIPTS, describe, digest, dump, encode, prepare, LIMIT
from night_guard import poll


def first_index(items):
    pos = {}
    return [pos.setdefault(v, i) for i, v in enumerate(items)]


def check_panel(rows, code, meta, path, stage, i, name):
    rec = json.loads(path.read_bytes())
    assert (rec["stage"], rec["idx"], rec["subject"]) == (stage, i, name)
    keys = ("checkpoint", "panels_sha256", "draw_sha256", "label_ids", "data_sha256")
    assert all(rec["run"][k] == meta[k] for k in keys)
    enc = encode(rows, code, meta["label_ids"])
    assert len(enc) == 65 and rec["labels"] == [e[1] for e in enc]
    assert rec["inputs"] == json.loads(json.dumps(describe(enc)))
    # No prompt contents, names of respondents or model activations are emitted.
    # Index 0 is the query. Indices 1 through 64 are the candidates in order.
    raw = [tuple(t.strip() for t in (r["question"], *r["choices"])) for r in rows]
    full = [tuple(tuple(code(" " + t)) for t in parts) for parts in raw]
    ids = [tuple(e[0]) for e in enc]
    for v in (raw, full, ids):
        assert len(v) == 65
    truncated = [e[2] > LIMIT for e in enc]
    kept = [e[3] for e in enc]
    original = [list(map(len, f)) for f in full]
    assert all(len(z) == 5 for z in original)
    return dict(stage=stage, idx=i, subject=name, panel_sha256=digest(path),
                raw=first_index(raw), pieces=first_index(full), ids=first_index(ids),
                lengths=original, keep=kept, truncated=truncated,
                max_multiplicity=max(Counter(ids[1:]).values()))


def main():
    start = perf_counter()
    _, data, draws, code, meta = prepare("data/panels.json", SCRIPTS / "draws.json")
    prepared = perf_counter()
    result = []
    for stage in ("development", "audit", "final"):
        for i, name in enumerate(draws[stage]):
            poll()
            rows = data["panels"][name]
            path = Path("receipt") / f"{stage}-{i:02d}.json"
            result.append(check_panel(rows[:1]+rows[4:], code, meta, path, stage, i, name))
    assert len(result) == 57
    out = Path("receipt/token-classes.json")
    dump(out, dict(meta=meta, source=digest(__file__), rows=result,
                   setup_s=prepared-start, elapsed_s=perf_counter()-start,
                   peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss))
    print(out.name, len(result), digest(out), flush=True)


if __name__ == "__main__":
    main()
