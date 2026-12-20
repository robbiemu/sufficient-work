"""Independent transposition certificate for the SHA-pinned order 1024 replay."""

from hashlib import sha256
from pathlib import Path
from runpy import run_path

path = Path(__file__).with_name("round_checks.py")
assert (
    sha256(path.read_bytes()).hexdigest()
    == "727e420db7da1e6adfaa0a3b9a134f9d6e4eb79adbed1176328db4eb8ba42963"
)
d = run_path(str(path))
n, base, forced, target = (d[k] for k in ("n", "base", "forced", "target"))
pairs = {}
for j, (key, i) in d["active"].items():
    a, b = d["pools"][key][i::2]
    assert a == j and a < n // 2 <= b
    assert a not in pairs and b not in pairs
    pairs[a], pairs[b] = b, a
    for t, row in enumerate(base):
        c, w, z = key
        u = d["groups"][key][0]
        swapped = d["dot"](d["pi"](w, d["perm"][c][t // d["C"]]), u)
        assert ((row >> a) ^ (row >> b)) & 1 == swapped
    assert ((base[target] >> a) ^ (base[target] >> b)) & 1
for t, j in d["first"] + d["second"]:
    assert ((base[t] >> j) ^ (base[t] >> pairs.get(j, j))) & 1 == 0
mask = 0
for key, i in d["flips"]:
    a, b = d["pools"][key][i::2]
    mask |= (1 << a) | (1 << b)
for row, fr in zip(base, forced):
    assert ((row ^ fr) & ~mask) == 0
    for j, k in pairs.items():
        assert ((fr >> j) ^ (row >> (k if (mask >> j) & 1 else j))) & 1 == 0
print("disjoint transpositions certified", len(pairs) // 2)
print(
    "changed last replies between different target choices",
    sum(((d["alt"][i] ^ base[i]) >> j) & 1 for i, j in d["second"]),
)
