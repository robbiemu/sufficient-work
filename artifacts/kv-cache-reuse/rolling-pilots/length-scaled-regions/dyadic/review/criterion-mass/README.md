# Independent check of the K3 computation

The [ordinary-mass pass](../../ordinary.md) certifies all rows for which the query did not buy the original key. This includes prefix-only rows. Every whole skipped node must leave through the first, coarse screen. The sink belongs to a touched node even when the reader buys no prefix there.

## Accounting and evidence

[The audit](audit.py) uses only Python’s standard library and the compact deposit. It pairs the 3,456 primary and K3 rows with their history, absolute position, stop sequence, output hash and source cost. It checks four mass inequalities per row, all 36 detailed checkpoints and every entry in the [K3, writer and construction tables](../../histories.md). Nearest-rank p95 takes the 365th smallest bill among 384 queries. The comparison retains all 14 dense exits.

A check on each selective row uses the three retirement counts. Let $m$ be the sealed row count, $W$ the node width, $s_0,s_1$ the counts retired after the coarse and first-prefix bounds, and $z$ the number of completely untouched nodes. A sealed key other than the sink either leaves early or needs the relevant string. For first and second prefix charges $B_1,B_2$,

$$
Wz \le s_0,\qquad
128\lceil(m-1-s_0)/4\rceil \le B_1 \le 32(m-Wz),\qquad
128\lceil(m-1-s_0-s_1)/4\rceil \le B_2 \le B_1 .
$$

The lower bounds count capacity. Neighboring addresses share a 128 B line. The upper bound follows because a line never crosses a node. This checks the physical feasibility of the compact counts. The [earlier audit](../mass/review.md) traced actual backing gathers on the two native pilots.

For the seven writers I reconstructed initial publication, later appends and seals, including dirty line reads and the one merge. The split calculation takes its padded rank-page extents from the [independent native replay](../walk/native.json). The 388 nested publications and the four per separate history give 412 events for each writer. The [receipt](receipt.json) includes each split and dyadic total. The smallest selective margin, after adding the norm and rounded eager source, was 1,029,504 B on RULER 16K. No selective call in that window skipped a whole region after the extra pass.

The [MPFR witness](../../evidence/optimum.json) and [Decimal witness](../mass/receipt.json) agree on eligible counts, selected address hashes, sufficient upper endpoints, row floors and prices. Both necessary inequalities have a positive deficit one row below the claimed count. The field `inferred_sink_lane` accounts for the one lane lost when the second prefix stream includes the line containing row zero. This oracle has the complete scores. I checked both arguments and their deposited results. I did not regenerate the large operands or rerun full-population exponentials in this review.

## Small counterexamples and recovery

[The fixtures](fixtures.py) call the real controller and optional pass, instrument backing gathers and independently evaluate the small set of distinct logits with 60-digit Decimal arithmetic. The latter is a numerical check. The certificate uses the reader’s outward arithmetic. Seed 551 fixes the 1,088-row inputs and clock. Seed 221130 fixes 250 stable-prefix cases and 6,400 product cases. On each unsaturated product the integer cost must cover the exact product of the two binary64 operands.

With a single uniform head, 26 keys stay unopened. The 381,568 B key bill exceeds the 278,528 B dense reference. In the `tilt` case the extra pass buys 30 and 180 new lines in the two streams. A forced arithmetic failure after the second lower sum retains those lines and finishes all original keys at 388,224 B. The output, V addresses and random receipt remain unchanged. [Fixture results](fixtures.json)

## Recheck

Run from repository root with an empty writable `OUT` and the [pinned numerical Python](../../reproduce.md) in `Y`. The first check passed with CPython 3.9.6 and 3.12.10. The fixtures ran on CPU with CPython 3.12.10 and NumPy 2.5.5. Use assertions and one numerical thread. The [local manifest](SHA256SUMS) pins these five files.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/dyadic
R="$P/review/criterion-mass"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
python3 -B "$R/audit.py" "$P" > "$OUT/criterion.json"
cmp "$OUT/criterion.json" "$R/receipt.json"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 \
  "$Y" -B "$R/fixtures.py" "$P" > "$OUT/boundaries.json"
cmp "$OUT/boundaries.json" "$R/fixtures.json"
~~~
