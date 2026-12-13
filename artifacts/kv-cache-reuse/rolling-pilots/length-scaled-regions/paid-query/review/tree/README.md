# Independent executable review of the integer halfspace reader

**Verdict.** I support [the halfspace result](../../index.md) against [K](../../../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) for the [stated model](../../proof.md). The corrected implementation buys sufficient statistics for whole subsets, charges the index and raw leaf reads, and certifies the actual FP32 answer against real attention on the original BF16 words. The deterministic tolerance is 0.036 times that head’s original weighted value RMS, simultaneously for a fixed number of heads. The two 64K controls read more than dense.

## A publication bug caught and retested

In the first revision of [range_tree.py](../../range_tree.py), SHA-256 `9dda4ca3e7126edf7948419767a5fd71b38245a8b9bffdefb70ce46557ae40dd`, the reader held the writer’s live block dictionary. I saved a reader on keys (0, 1) with values (0, 0), appended keys (64, 64) with values (1, 1), then asked the saved reader for query 1. Only coordinate zero varies. The old two-row directory pointed into a replacement four-row block. The two new top rows filled the old count and the reader silently emitted 1.0 for an original mean of zero.

The corrected writer pins a shallow copy of the block handles. Arenas are immutable and the original rows are append-only. The [regression](check.py) now returns positive zero on the saved publication and 0.9963583946228027 on the new one. Use one reader per call and acquire it between completed appends. Directory entries name the live blocks by chronological start and length. This check assumes serialized publication and counts distinct aligned 128 B backing lines within a call.

## What I checked

I independently decoded the padded records and BF16 words. I checked that roots cover the chronological prefix without overlap, every arena line belongs to exactly one record, and child memberships, signed vector sums, counts, split order and postings match the original rows. I recomputed signatures and the strict separator test with multiplicities on the posted vertices. On a ten-step path ending at 65 rows, the final directory, blocks and raw bytes matched a cold build. These fixtures use deterministic quantile trials.

The [simplex search](../../geometry.py) restricts vertices to the sample cell and to one cube face containing the normalized query. Every positive term of a representation must lie on that face, since the chosen coordinate already attains its extreme. The signed face coordinate forces the coefficients to sum to one. A signed form cannot vanish at the tie-free query. Zeros at individual vertices cause no ambiguity when the remaining signs agree. I also checked that the early bounding box uses paid extrema and that a recursive visit receives the original query and threshold.

A concrete 128-row case has 97 copies of (0, 0), one each of (4, 2) through (12, 2), and 22 copies of (20, 2), in integer units. The 97-row class splits 48 and 49. A separate common coordinate holds maximal finite BF16. After removing its contribution, the predicate is \(x-y\ge6\). The nine-row class needs another arrangement, which drops its now-common second coordinate. Exactly five of those nine rows and all 22 upper rows qualify. A complete query on the same tree bought 32,384 B with staging, including the 128 B directory, against 65,536 B of raw K/V. The 16-row four-head fixture instead bought 32,768 B against 8,192 B dense.

My [checker](check.py) intercepted actual arena slices and row fetches separately from logical requests. It compared 1,030 standalone threshold queries and all 14,621 range replies in 19 head evaluations against direct integer scans. Four evaluations repeat the same inputs through the cursor described below. With \(h=2^{263}\) and \(J=96p\), the [bucket](../../bucket.py) edges were tested at deficits \(0,h-1,h,h+1,2h-1,2h,Jh-1,Jh\). The penultimate row belongs to bin 2687 with coefficient zero. Only the last row is in the omitted tail.

For the small fixtures I enclosed the original exponentials and the coefficient targets independently. For \(m=2^{80}\) and the tested deficits in logit units \(0\le x<m\),
\[
  (1-x/m)^m\le \exp(-x)\le (1+x/m)^{-m}.
\]
An integer square root brackets \(\sqrt{128}\). I rounded both endpoints outward at every squaring on a 192-bit fractional grid. The checker validates each occupied coefficient within two downward grid units, rebuilds weighted numerators and denominators, and rounds by integer quotient and remainder. Both signs of halfway and subnormal words, signed zeros, maximal dots and zero RMS passed.

For the emitted vector \(z\), I bounded each component of \(\sum_i w_i(v_i-z)\) by interval sums over all original rows. The squared norm upper bound divided by lower bounds for \((\sum_i w_i)(\sum_i w_i\|v_i\|^2)\) controls the squared relative error. The largest positive-RMS ratio was below **0.00268964**. Zero-energy fixtures emitted zeros. This finite check is separate from the uniform error proof.

## All-raw cursor and 64K accounting

The [diagnostic cursor](../../native_tree.py) requires raw roots and buys all postings and rows first. It sorts exact dots per head. A lower-bound search includes every tie. Moving the cursor adds or subtracts exactly the values crossing that boundary. On a 24-row, two-root, four-head example the cursor and ordinary reader gave identical receipts per head and identical FP32 words. I checked 2,196 replies per path against scans and counted 264 row movements on the cursor. Both paid 12,672 B. Local sorting and reuse explain why the cursor only requests each backing row once.

I independently priced the [64K receipts](../../evidence/native-tree.json) from their all-raw block layouts. A row ID uses one byte below 32, two below 4,096 and three thereafter at these lengths. Each posting list includes its tuple tags and rounds up separately. Both directories fit one line. The carry from 65,216 to 65,344 rows builds blocks of sizes 64, 128, 256 and 64. I also checked cumulative writer reads and writes.

| PG-19 offset | Dense K/V | Directory and postings | Total paid |
| --- | ---: | ---: | ---: |
| 127 | 33,390,592 B | 192,640 B | 33,583,232 B |
| 255 | 33,456,128 B | 193,024 B | 33,649,152 B |

I did not regenerate the captures or remeasure their errors. The native observer reuses the issued coefficients and [word converter](../../../dyadic/terminal.py) when checking reconstructed sums. My independent word conversion and exponential checks cover the small fixtures. I did not exercise the large randomized construction, exhaustive fallback or full-dimensional arrangements. The worst-case bound is a mathematical claim in the growing-address model. These checks do not establish latency or exact shared-mark recovery.

## Reproduction

Run from the repository root with assertions enabled. I used CPython 3.12.10 and NumPy 2.5.5 on CPU. No capture input or random seed is required.

```sh
rtk proxy timeout 30 env PYTHONPATH=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query \
  python3 -B artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/review/tree/check.py
```

The final line reports `max_rms_e8=268964`, `heads=19`, `replies=14621` and `thresholds=1030`.

### Reviewed revisions

| File | SHA-256 |
| --- | --- |
| `proof.md` | `ee6e6fbf8010fa8510e5ae33eb4bf0cf2eddf46edada0f32b6122ebc322ff188` |
| `range_tree.py` | `5d60f82913809d1ec5fc48bef20a5af2261cbe0cbf7f86ce1fb3cecb6087e3b3` |
| `geometry.py` | `558492d654ae2aa85807b69f9a53185816259720fdfbb4c55f972bec42490590` |
| `bucket.py` | `b267c07e55e30530041ac9946f8481302f81ce23b51837bd8dcc72309903a1d5` |
| `../dyadic/terminal.py` | `18bbdf81ab6c3643892d81c7345eaf534eb40adb9972b3b01d525183e5ac594d` |
| `native_tree.py` | `23afb107ead20efe8fa182e638726ec85db90d9dd0ccce535b794a39fd96f538` |
| `evidence/native-tree.json` | `c43eced3331d52dafa146c6c9c4aa3542f303bc8348c7dab49f2e944c203b929` |
