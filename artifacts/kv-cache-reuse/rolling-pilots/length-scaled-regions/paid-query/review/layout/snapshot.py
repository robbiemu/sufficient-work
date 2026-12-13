"""A companion belongs to one append-only history, even at equal page counts."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from packed import Alias, packed_query
from calibrate import BASE, PHASE, PHASES
from dyadic_index import Writer


def example():
    base = np.zeros(1, dtype=BASE)
    base["basis"][0] = 4096*np.eye(128)
    base["bits"][0, 0], base["bits"][0, 1] = 2, 4
    phases = np.zeros(len(PHASES), dtype=PHASE)
    phases["g"] = 1.
    key = np.zeros((192, 128), "<f4")
    v = np.zeros_like(key)
    v[:, 0] = 1
    v[1:128, 0] = -1
    q = np.zeros((4, 128))
    q[:, 0] = 16
    pairs = []
    for z in (-24, 24):
        key[1:128, 0] = z
        w = Writer(192, base.tobytes()+phases.tobytes(), (PHASES[0],))
        w.append(*[(x.view("<u4") >> 16).astype("<u2") for x in (key, v)])
        alias = Alias()
        alias.publish(w)
        pairs.append((w, alias))
    return pairs, q


def run(w, alias, q):
    r = packed_query(w, alias, q, PHASES[0], seed=3)
    assert np.all(r.output[:, 1:] == 0)
    return dict(issued=r.log["issued"], stops=r.stops, first=r.output[:, 0].tolist(),
                guard=r.log["rms_upper"])


def main():
    import packed
    code = Path(packed.__file__).read_text()
    revision = sha256(code.encode()).hexdigest()
    observed = json.loads(Path(__file__).with_name("crossed.json").read_bytes())
    ((a, old), (b, new)), q = example()
    x, y = run(a, old, q), run(b, new, q)
    assert x == observed["negative"] and y == observed["positive"]
    assert x["first"] == [1]*4 and y["first"] == [-1]*4
    assert x == observed["crossed"] and x["issued"]

    if revision == observed["revision"]:
        old.publish(b)
        assert run(b, old, q) == observed["crossed"]
        raise AssertionError("old revision incorrectly accepted another writer")
    assert revision == "a12863b83cc25fee70420f24c43a91a38b6736d743478afc389f14f0db34de1e"
    guard = ('        if self.owner is not w:\n'
             '            raise ValueError("companion belongs to a different writer")\n')
    assert code.count(guard) == 2
    before = code.replace(guard, "").replace("        self.owner = None\n", "").replace(
        "        if self.owner is None:\n            self.owner = w\n", "")
    assert sha256(before.encode()).hexdigest() == observed["revision"]
    for action in (lambda: old.publish(b), lambda: old.view(b), lambda: run(b, old, q)):
        try:
            action()
        except ValueError as exc:
            assert str(exc) == "companion belongs to a different writer"
        else:
            raise AssertionError("crossed histories")
    assert run(a, old, q) == x and run(b, new, q) == y
    print("rejected cross-history publication, view and query, preserved both issued vectors")


if __name__ == "__main__":
    main()
