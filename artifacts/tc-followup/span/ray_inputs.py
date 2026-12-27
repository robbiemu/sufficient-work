"""Extract numerical fixtures for the new direction measurement from the frozen rays."""
from hashlib import sha256
import json
from fractions import Fraction as Q
from pathlib import Path
import sys

import replay as r


def to_mask(indices):
    return sum(1 << i for i in indices)


def key(pair):
    return list(map(to_mask, pair))


def main():
    old = r.old_checker()
    digest = sha256()
    items = []
    for j in range(26):
        p = r.load(f"t/panels/final-{j:02}.json")
        a = r.load(f"t/four/four-{j:02}.json")
        assert p["subject"] == a["subject"]
        assert a["canonical"] == sha256((r.ROOT/f"t/panels/final-{j:02}.json").read_bytes()).hexdigest()
        tables = [r.keys(p, a, method) for method in r.MODES]
        paths = [r.ray(tables, q) for q in range(4)]
        center = paths[0][0][2]
        assert all(path[0][2] == center for path in paths)
        sets = [frozenset(a["choices"]["sets"][label]) for label in a["order"]]
        n = {m: [v[0] for v in p[m]["rows"]] for m in r.MODES}
        d = {m: [v[1:] for v in a["dots"][m]] for m in r.MODES}
        H = {m: a["query_grams"][m]["four"] for m in r.MODES}
        flags = r.prepare(d["full"], n["full"], H["full"])
        assert flags.feasible and old.EPS == r.EPS
        obs = old.anchor(a)
        radii = [old.root((1+old.EPS)*Q(u), True)/16 for u in n["full"]]
        entries = {}
        moves = []
        for path in paths:
            moves.append([[str(t), side, key(pair)] for t, side, pair in path])
        for pair in sorted({pair for path in paths for _, _, pair in path}, key=key):
            score = flags.check(*pair)
            score["old"] = old.check_pair(center, pair, obs, radii)["angle"]
            score["union"] = score["span_residual"] or score["old"]
            bits = "".join(str(int(score[k])) for k in
                           ("single_raw", "span_raw", "span_residual", "old", "union"))
            h, f = key(pair)
            digest.update(f"{j:02d} {h:016x} {f:016x} {bits}\n".encode("ascii"))
            stored = [sets.index(s) for s in pair] if all(s in sets for s in pair) else None
            entries[f"{h}-{f}"] = dict(flags=score, stored=stored)
        items.append(dict(idx=j, subject=p["subject"], tables=tables, paths=moves, n=n, d=d, H=H,
                          gram=a["gram"], sets=list(map(to_mask, sets)), order=a["order"], entries=entries,
                          source=a["canonical"], four=sha256(
                              (r.ROOT/f"t/four/four-{j:02}.json").read_bytes()).hexdigest()))
    assert digest.hexdigest() == json.loads(Path(__file__).with_name("replay.json").read_bytes())[
        "decisions_sha256"]
    data = (json.dumps(items, separators=(",", ":"), sort_keys=True, allow_nan=False)+"\n").encode()
    with Path(sys.argv[1]).open("xb") as f:
        f.write(data)
    print("subjects", len(items), "pairs", sum(len(d["entries"]) for d in items),
          "decisions", digest.hexdigest(), "input", sha256(data).hexdigest())


if __name__ == "__main__":
    assert __debug__
    main()
