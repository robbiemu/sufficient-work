# Independent review of the exact-key dictionary controls

**Verdict — reproduced.** The original 4,096-row input contains 128 distinct keys. Its scaled dictionary reads 65,664 B per four-head call, below the tree’s 354,944 B. On the duplicate-free 4,096-row input, the tree reads 1,330,560 B and saves 766,592 B against a dense scan. A tree build and one query on that input cost 36,913,280 B. Dense append and scan cost 4,194,304 B. The two fixtures support a cold query comparison for the published implementations on one varying key coordinate. [Dictionary results](../../dictionary.md) · [Six receipts](../../evidence/dictionary.json)

## Inputs and outputs

I counted keys after converting each finite BF16 word exactly to a signed integer in units of $2^{-133}$. The five historical runs give (varying coordinates, distinct keys) of (0, 1), (127, 127), (1, 128), (1, 128), and (1, 128). In the 128-row modulo fixture, zero-based column 63 equals $-31/32$ throughout and rows 0 and 127 agree. Comparing the historical receipts with commit `270138c483359d419b4f6c293ce26c0d62b91a5b` gives five added `distinct_keys` fields and one change from 128 to 127 in `varying`. The old input generator, output digests, bin receipts, and writer and reader bills agree. [Historical fixture](../../check_tree.py) · [Historical receipts](../../evidence/tree.json)

The duplicate-free fixture uses both signs of each of the 2,048 finite, positive magnitude words from `0x3800` through `0x3fff`. I compared the other 127 key columns, all values and all four queries byte for byte with the repeated-key input. The change removes all duplicate keys and changes their distribution along the axis. [Control generator](../../check_dictionary.py)

For each of the six histories I computed exact dot products on the original rows, assigned bins from integer deficits, and counted each bin directly. I enclosed each issued coefficient’s exponential target with the independent numerical checker, verified the coefficient was within two downward quanta, applied the issued coefficients to the individual values, and rounded each exact ratio with an independent integer nearest-even converter. All 512 FP32 words per history matched the tree digest and both dictionaries. On the duplicate-free input the heads occupied 8, 8, 4 and 1 bins. The separate 80-digit real-softmax diagnostic reported a maximum error of `0.0000327462008` times the original attention-weighted value RMS. [Independent rounding](../tree/check.py) · [Exponential enclosures](../numerics/edges.py)

## Physical reads and writer charges

I parsed both dictionary directories and their line-padded packets against the native rows at every publication, 12 prefixes per codec across the six histories. Every 256 B representative matched the first original key in its numerical group. The multiplicities and all 128 signed sums matched direct integer additions. For the scaled packets I computed the greatest common divisor of the sums and checked its power of two, with shift zero for an all-zero group. On the repeated 4,096-row fixture all 128 groups had shift 127. I also traced the cold reader’s directory-byte iterations and arena slices. Each call consumed the entire directory once and made one contiguous representative slice and one contiguous aggregate slice per key, with no gaps or overlaps. [Writer and reader](../../dictionary.py)

| Duplicate-free input | Directory read, B | Key read, B | Aggregate read, B | Cold query, B | Writer through publication, B |
| --- | ---: | ---: | ---: | ---: | ---: |
| Plain dictionary | 256 | 1,048,576 | 10,488,448 | 11,537,280 | 15,731,840 |
| Scaled dictionary | 256 | 1,048,576 | 1,051,264 | 2,100,096 | 6,294,656 |

Each dictionary appended exactly 512 B of native K/V per new row, reread 512 B per row of its full current prefix at every cut, and wrote the lengths of its new arena and directory. The directory charges include the empty-directory write and the previous-directory read at each cut. The independently accumulated ledgers matched every dictionary writer field, including both carried histories. Raw dense paid 2,097,152 B to append the 4,096 rows and the same amount to scan them once.

On the duplicate-free tree I metered the arena slices and native fetches. The traversal read one 128 B directory line and 10,394 index lines of 128 B, with zero raw row fetches. It made 110 simplex searches and 123 mixed-child descents. The writer made one 31,388,032 B arena, wrote the empty and final directories, read the empty directory, and read and wrote the 2,097,152 B native prefix. This accounts for 35,582,720 B of writer traffic and a final index of 31,388,160 B. The result depends on the full-key dictionary layout, the tree’s shared-coordinate representation, and the stated staging policy. An optimized one-dimensional index, a multi-query publication schedule, and measured latency require their own comparisons. [Tree slice meter](../tree/check.py) · [Index discussion](../../index.md) · [Overview](../../README.md) · [Manuscript, paid controls](../../../../../../../drafts/certified-attention-from-integer-halfspace-sums.tex)

## Boundary check

I checked eight original rows at four publications ending after rows 1, 3, 7 and 8. Let $u=2^{-133}$ and $F$ be the largest finite BF16 value. In row order the two key coordinates (0, 7) were $(+0,-0),(-0,+0),(1,+0),(1,-0),(-1,0),(-1,0),(u,u),(-u,u)$. Value coordinate 0 on the first four rows was $F,-F,-F,-F$. Coordinate 1 on the third and fourth rows was $u,2u$. Coordinate 5 on the fifth and sixth rows was 1. Coordinate 2 on the last two rows was $-u,u$. All unspecified coordinates were positive zero. The four queries on coordinates (0, 7) were $(1,0),(-1,1),(1,-1),(0,0)$.

Both encodings preserved the five numerical keys, the zero sum after cancellation, the signed sum beyond the BF16 range, the odd three-unit sum and the exact power of two. A direct scan agreed with both readers at each attained score and at either adjacent integer threshold, in forward and reverse order, including the query that tied all rows. The four completed heads had FP32 SHA-256 `2fdaaf3918c1fc340eb7ba5e411afd2f53b95228c5defadddbefa787fa84a7bc`.

## Reproduction

I used CPython 3.12.16 and NumPy 2.3.5 on Linux x86-64, with assertions enabled. The inputs require no capture or seed. From the repository root run

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
python3 -B "$P/check_tree.py"
python3 -B "$P/check_dictionary.py"
git diff 270138c483359d419b4f6c293ce26c0d62b91a5b -- "$P/evidence/tree.json"
~~~

<details>
<summary>Independent reproduction of the 4,096-row word digests and the duplicate-free tree transfers</summary>

With `P` set as above, this uses the existing independent tree and numerical review helpers. The last line prints `10394 0 35582720`.

~~~sh
AUDIT_PATH="$P" PYTHONPATH="$P:$P/review/tree" python3 -B - <<'PY'
from collections import Counter
from functools import cache
from hashlib import sha256
from pathlib import Path
import json, os, runpy

import numpy as np
import check as independent
from check_dictionary import distinct_fixture, fixture
from dictionary import Writer, query

p = Path(os.environ["AUDIT_PATH"])
weights = runpy.run_path(str(p / "review/numerics/edges.py"))["weights"]
scalar = cache(independent.units)
def vector(row):
    return tuple(map(scalar, row.tolist()))

originals = json.loads((p / "evidence/dictionary.json").read_text())
for data, receipt in [(fixture(4096, 1), originals[2]), (distinct_fixture(), originals[-1])]:
    k, v, q = data
    keys = list(map(vector, k))
    values = list(map(vector, v))
    assert len(set(keys)) == receipt["distinct_keys"]
    raw_words = []
    for row, reported in zip(q, receipt["heads"], strict=True):
        a = vector(row)
        scores = [independent.dot(a, key) for key in keys]
        maximum = max(scores)
        bins = [(maximum - score) // (1 << 263) for score in scores]
        entries = reported["bins"]
        assert str(maximum) == reported["maximum"] and reported["tail"] == 0
        assert Counter(bins) == {j: count for j, count, coeff in entries}
        coefficients = {j: coeff for j, count, coeff in entries}
        for j, coeff in coefficients.items():
            low, high = weights((j + 1) << 263)
            unit = 1 << (len(k).bit_length() + 24)
            assert coeff <= unit * low <= unit * high < coeff + 2
        row_coefficients = [coefficients[j] for j in bins]
        denominator = sum(row_coefficients)
        assert hex(denominator) == reported["weighted_count"]
        words = [independent.rank(sum(a*x for a, x in zip(row_coefficients, column)),
                                  denominator) for column in zip(*values)]
        raw_words.append(np.asarray(words, dtype="<u4").tobytes())
    assert sha256(b"".join(raw_words)).hexdigest() == receipt["fp32_sha256"]
    for codec in ("plain", "scaled"):
        w = Writer(codec)
        w.extend(k, v)
        emitted, bill = query(w.directory, w.arena, q)
        assert [x.tobytes() for x, _ in emitted] == raw_words
        assert bill == receipt[codec]["query"] and dict(w.bill) == receipt[codec]["writer"]
    print(receipt["distinct_keys"], receipt["fp32_sha256"])

w = independent.Writer()
empty_directory = len(w.directory)
w.extend(k, v)
meter = independent.Meter(w)
meter.reader.query(q)
assert meter.check() == originals[-1]["tree"]["query"]
assert w.rebuilt == [(0, 4096, 31388032)]
writer_bytes = 2*empty_directory + len(w.directory) + len(w.blocks[0]) + 2*sum(map(len, w.raw))
print(len(meter.index), len(meter.native), writer_bytes)
PY
~~~

</details>

## Reviewed revisions

| File | SHA-256 |
| --- | --- |
| `dictionary.py` | `2e4a2c765926df2aed42895d0234a9d972ce9cf53d6128653a0dca9aef52cbc2` |
| `check_dictionary.py` | `ad012fb5d046eb24c98c7d92888491f459684bd269c43ac07e3dde65f436a75c` |
| `check_tree.py` | `6c37dec3aa071e381f849b694a2c5d935b61427964df8c04468b9b4e5711d83a` |
| `evidence/tree.json` | `449af62669f2bb2a8e9c3155f592a0330b6d2f3f257699702c2cc87b55327c32` |
| `evidence/dictionary.json` | `27b898a997561dfc7c993db8f67c233f02dafde8faceff385c1f2ccb8f655753` |
| `dictionary.md` | `5766c7e1e35cf90447e6189d6efdb9ee53045624911d02be1bc598b78fcf670b` |
| `review/tree/check.py` | `aa6f77101fda2e3dc879f52a1086f89db8dba749737a817727d495bb1270dc93` |
| `review/numerics/edges.py` | `71335afea55b4dc6d540d9a741784340ba1a379369079bd13cc64918c96f6bb8` |
