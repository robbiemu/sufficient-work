"""Read the saved 68 by 68 numerical tables, one subject at a time."""
from hashlib import sha256
from itertools import combinations_with_replacement
from pathlib import Path
import gzip
import json


ROOT = Path(__file__).resolve().parents[2]


def panels():
    wire = (ROOT/"information/switch.json").read_bytes()
    before = json.loads(wire)
    after = json.loads((ROOT/"information/common.json").read_bytes())
    assert after["switch"] == sha256(wire).hexdigest()
    assert before["radii"][0] == "0" and before["columns"] == ["one", "trial"]
    for k, (a, b) in enumerate(zip(before["panels"], after["panels"], strict=True)):
        assert k == a["idx"] == b["idx"] and a["subject"] == b["subject"]
        yield a, b["rows"]


def reference(source):
    k = source["idx"]
    wire = (ROOT/f"selection/qwen/final-{k:02}.json.gz").read_bytes()
    assert sha256(wire).hexdigest() == source["sha256"]
    table = json.loads(gzip.decompress(wire))
    assert table["subject"] == source["subject"] and table["idx"] == k
    assert len(table["grams"]) == 52
    gram = [[None]*68 for _ in range(68)]
    for (i, j), values in zip(combinations_with_replacement(range(68), 2),
                              zip(*table["grams"], strict=True), strict=True):
        f = 0.0
        for x in values:
            f += x
        gram[i][j] = gram[j][i] = f.as_integer_ratio()
    return gram
