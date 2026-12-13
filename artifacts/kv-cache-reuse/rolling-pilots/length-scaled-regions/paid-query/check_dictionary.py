"""Replay cold dictionaries, the tree and a dense observer on identical inputs."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np

from bucket import DIM, units
from check_tree import HISTORIES, fixture, key_profile, run_tree
from dictionary import CODECS, KEY_B, Writer, query, read_dictionary


def distinct_fixture():
    """4,096 distinct BF16 key rows on the same axis, queries and values."""
    k, v, q = fixture(4096, 1)
    magnitudes = np.arange(0x3800, 0x4000, dtype="<u2")
    k[0::2, 0] = magnitudes | 0x8000
    k[1::2, 0] = magnitudes
    return k, v, q


def dense_groups(k, v):
    """Observer over original rows, outside every serialized reader."""
    members = defaultdict(list)
    for key, val in zip(k, v, strict=True):
        members[units(key)].append(units(val))
    return {key: (len(rows), tuple(map(sum, zip(*rows)))) for key, rows in members.items()}


def check_publication(writer, expected):
    n, entries, bill = read_dictionary(writer.directory, writer.arena)
    assert len(entries) == len(expected)
    assert {k: (m, sums) for k, m, sums in entries} == expected
    assert n == sum(m for m, _ in expected.values())
    assert bill["key_B"] == KEY_B*len(expected)
    assert bill["paid_B"] == writer.size()["index_B"]


def boundary():
    # +0 and -0 alias. One signed sum cancels to zero, another contains a
    # single value quantum, and the last exceeds the finite BF16 range.
    k = np.zeros((6, DIM), dtype="<u2")
    k[:, 0] = [0x8000, 0, 1, 1, 0x8001, 0x8001]
    v = np.zeros_like(k)
    v[0, 0], v[1, 0] = 0x7f7f, 0xff7f
    v[2, 1], v[3, 1] = 2, 0x8001
    v[4:, 2] = 0xff7f
    q = np.zeros((1, DIM), dtype="<u2")
    q[0, 0] = 0x3f80
    expected = dense_groups(k, v)
    assert key_profile(list(map(units, k))) == dict(varying=1, distinct_keys=3)

    def check_thresholds(n, words, ge):
        a = units(words)
        rows = [(sum(x*y for x, y in zip(a, units(key))), units(val)) for key, val in zip(k, v)]
        levels = {s+i for s, _ in rows for i in (-1, 0, 1)}
        # Include ties, empty and full sides, and movement in both directions.
        for t in sorted(levels)+sorted(levels, reverse=True):
            selected = [value for score, value in rows if score >= t]
            sums = tuple(map(sum, zip(*selected))) if selected else (0,)*DIM
            assert ge(a, t) == (len(selected), sums)
        assert n == len(rows)

    for codec in CODECS:
        writer = Writer(codec)
        writer.extend(k[:3], v[:3])
        old = writer.directory, writer.arena
        writer.extend(k[3:], v[3:])
        check_publication(writer, expected)
        old_n, _, _ = read_dictionary(*old)
        assert old_n == 3 and writer.arena[:KEY_B] == k[0].tobytes()
        with patch("dictionary.head", check_thresholds):
            query(writer.directory, writer.arena, q)


def compare(name, k, v, q, cuts):
    tree, reference = run_tree(k, v, q, cuts)
    expected = dense_groups(k, v)
    data = dict(fixture=name, n=len(k), cuts=cuts, varying=tree["varying"],
                distinct_keys=tree["distinct_keys"], dense_B=tree["dense_B"],
                relative_error=tree["relative_error"], heads=tree["heads"],
                fp32_sha256=tree["fp32_sha256"],
                tree={s: tree[s] for s in ("query", "writer", "backing")})
    assert len(expected) == data["distinct_keys"]
    for codec in CODECS:
        writer = Writer(codec)
        start = 0
        for stop in cuts:
            writer.extend(k[start:stop], v[start:stop])
            start = stop
        assert start == len(k)
        check_publication(writer, expected)
        answers, bill = query(writer.directory, writer.arena, q)
        for (x, record), (truth, tree_record) in zip(answers, reference, strict=True):
            assert x.tobytes() == truth.tobytes() and record == tree_record
        assert bill["paid_B"] == writer.size()["index_B"]
        assert bill["ranges"] == tree["query"]["ranges"]
        assert bill["dot_products"] == len(q)*len(expected)
        data[codec] = dict(query=bill, writer=dict(writer.bill), backing=writer.size())
    return data


def suite():
    boundary()
    names = {0: "constant", DIM: "modulo-127", 1: "period-128"}
    results = [compare(names[rank], *fixture(n, rank), cuts) for n, rank, cuts in HISTORIES]
    distinct = compare("distinct-bf16-axis", *distinct_fixture(), [4096])
    assert distinct["varying"] == 1 and distinct["distinct_keys"] == distinct["n"]
    assert distinct["tree"]["query"]["mixed"] > 0
    assert any(len(h["bins"]) > 1 for h in distinct["heads"])
    return results+[distinct]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path)
    args = parser.parse_args()
    result = json.loads(json.dumps(suite(), allow_nan=False))
    if args.write:
        args.write.write_text(json.dumps(result, sort_keys=True, indent=2)+"\n")
    else:
        assert result == json.loads((Path(__file__).parent/"evidence/dictionary.json").read_text())
    for r in result:
        print(r["fixture"], r["n"], r["distinct_keys"], r["tree"]["query"]["paid_B"],
              r["plain"]["query"]["paid_B"], r["scaled"]["query"]["paid_B"], r["dense_B"],
              r["tree"]["query"]["mixed"], max(map(float, r["relative_error"])))
