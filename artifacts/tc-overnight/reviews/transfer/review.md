# Independent review of exact W4 transfer

The corrected [format theorem](../../shared/theory/low-bits.md) holds under the [fixed calibration rules](../../plans/shared.md). The [registered transfer test](../../plans/low-bits.md) and [saved report](../../reports/transfer.json) agree. At 3.50 bits per weight **plus 16 bits per row**, every row or tile pattern fits for **167 of 168 projections**. Every saved tiled Pareto witness fits for **168 of 168**. The one exception for arbitrary patterns is layer 0's key projection.

A fresh Codex agent checked the evidence on base `40977a9`. The [manifest](inputs.sha256) identifies 536 inputs, including theorem `ad1ac493495d3538524825ca5cada7b65a609c623d018ac3f71a5c97b3315140` and report `ca7e134c7d3582193e63051ec5f7e1fdf2b9029e5053c2024b47e765ee684055`.

## Argument and boundary cases

* Each residue admits one signed representative for zero and two otherwise. The exception indicator uniquely restores the signed integer. Repeating residue one allows every exception mask at one fixed scale on the full alphabet. Counting masks in the four fixed tags gives 1, 16, 120 and 65,399 possibilities. A fixed independent payload therefore needs at least 0, 4, 7 and 16 bits. Adding the tag and 48 base bits gives 50, 54, 57 and 66. Even the dense tag can appear in packed mode beside a zero tag in a two-block array. The converse concerns this tag rule and full alphabet. It leaves other alphabets, joint codes and product-only decoders open.
* Packed bit counts add by row before padding. For disjoint groups, choosing the more expensive recipe in each group attains the largest packed bit count. Byte rounding and taking the minimum with direct W4 preserve order. Add the selector and scales once. This gives necessity and sufficiency for transmitting **any** one realized mask. The decoder restores the exact factors, preserving both products under the original A8 rules. Randomized calibration may draw once before transmission. Retaining a randomization policy can cost extra.
* The corrected text replaces an earlier example whose opposite recipe orders cannot occur here. Clamping and nearest-even rounding preserve scale order. At fixed sign, the magnitude of the saturated code never decreases going from /7 to /8. The positive exception threshold is 4 and the negative magnitude threshold is 5. Thus /8 contains all /7 exceptions and attains the maximum for any grouping. Every one of 304,128 saved profile pairs satisfies the implied ordering of tag counts at each threshold, excess exceptions above three per block in aggregate, and total cost. Costs tie in 2,554 rows.
* The row starting with 7, 3.25, 3.25 followed by thirteen zeros gives one exception at /7 and three at /8. The packets take 10 and 11 bytes. A two-exception single block costs 57 bits and already ties direct W4 after rounding, so the selector must pick direct. Dropping the side channel can change both products. The stated 64 and 256 are squared differences against the quantized products. Zero inputs or cancellation can hide a changed weight.

## Receipts and coverage

The independent [check](check.py) reconstructs the tiled staircases and exposed vertices from exact losses, bounds every leaf of the saved row proofs using its price and checks both midpoint masks. It checks source and capture links, tensor order, profiles, integer bit charges, byte padding, selectors and timing sums. All fields match across seven families, 540 tiled points and 61,866 row proof nodes. The [transcript](check.txt) includes all three thresholds and four timed choices. No measured projection required direct fallback, even at its maximum.

The [exception](../../shared/transfer/lowbits-001.json) has 128 rows of 896 entries. The allowance is 50,176 bytes for the selector and body plus 256 for scales. Uniform /8 requires 403,196 body bits, hence 50,657 bytes total, **225 over**. Its single stored tiled optimum costs 49,590. If scales must fit *inside* 3.50 bits, the all-pattern count drops to 163. The registered test pays scales separately. A maximum over stored witnesses suffices for those answers. Tied alternative witnesses may cost less.

Across 357,826,560 weights, the worst pattern per projection totals 152,280,028 bytes including scales, saving 27,241,508 against unframed W4. The uniform three-bit field with scales and no selector costs 134,793,216 bytes. That field alone changes 14,218,215 integers at /7 and 23,349,193 at /8. The 15,750,144 A8 bytes remain unchanged under the study's per-projection accounting.

## What the measurements establish

The [measurement driver](../../shared/measure_low_bits.py) assembles one pair of codes and scales per trial and gives it to both paths. The [implementation](../../shared/low_bits.py) charges validity checks to each path and computes the fallback decision inside the charged encoder. All 672 receipt pairs agree on decoded word digests. Direct ran first 336 times. For 96 single-piece uniform trials, the original 128-row digest also covers the entire projection. All 43 repeated mask trials agree on both packet digests and decoded words.

The driver checks A8 and 4,752 weight-piece fingerprints before timing transfer. Larger arrays have separate original piece hashes. Their whole-array hashes cannot be reconstructed from those alone. The replay checks the recorded links, counts, decisions and consistency. Reproducing the profiles, original packet bytes and elapsed times from scratch would require the measurement inputs. This review used no checkpoint or activation arrays.

| Seconds over all paired trials | Pack | Unpack | Verify |
|---|---:|---:|---:|
| Direct unframed W4 | 2.102 | 8.145 | 1.412 |
| Framed transfer | 11.676 | 4.937 | 1.415 |

The charged path took longer overall to pack and unpack. Two invocations recorded 1.356 seconds of setup including 0.012 for the public tables of 196,882 array bytes. Setup plus recorded projection work totals 58.471 seconds, including both paths, candidate reconstruction and checks. The clock excludes interpreter startup, final receipt writing and network transport. These observations establish a wire-size tradeoff for this implementation. They do not establish a speedup or lower end-to-end calibration cost under [question C](../../../../investigation/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md). The deployed W4 buffer and previous limits on row optimality remain unchanged. The 168 projections form a census of one checkpoint.

## Replay

Run from the project root. The independent check uses only the Python standard library. Both it and the supplied report verifier reproduced their respective outputs byte for byte.

```sh
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=artifacts/tc-overnight
review="$base/reviews/transfer"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
python3.11 -B "$base/shared/transfer_report.py" | cmp - "$base/reports/transfer.json"
```

I also ran the public controls and compared a synthetic packet covering all 65,536 masks against the real codec. Every byte, scale and code matched. This local check used Python 3.11.15 and NumPy 2.3.5. The recorded measurement environment used Python 3.12.3 and NumPy 2.2.6. With NumPy available, continue in the same shell.

```sh
python3.11 -B "$base/shared/test_low_bits.py" | cmp - "$base/shared/test_low_bits.txt"
PYTHONPATH="$review:$base/shared:$PYTHONPATH" python3.11 -B - <<'PY'
import numpy as np
import low_bits as lb
from check import sweep_packet

tab = lb.tables()
z = np.ones((65536, 32), np.int8)
z[:, :16] -= (((np.arange(65536)[:, None] >> np.arange(16)) & 1)*8).astype(np.int8)
u = np.full(65536, 1 << 24, np.int64)
pkt = lb.encoder(z, u, tab)
assert pkt == sweep_packet()
d, h = lb.decoder(pkt, z.shape, tab)
assert np.array_equal(d, z) and np.array_equal(h, u)
PY
```
