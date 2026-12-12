# Independent audit of the complete-tape accumulator

The revised observer passes both queries which the [archive](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/review/grants/audit.py) rejected. This code runs after the live reader freezes its answer and traffic. The [reader audit](review.md) and [independent results](wide_proof.json) use observer SHA-256 `6d2e27ba7f7ceb07dafaa15a3331bc76307acd958f12eb53112466605bfd23e5`.

## Integer safety

On the archive's common lattice, conversion of finite normal BF16 words and zeros must round-trip exactly. Rejecting the minimum signed 64-bit integer before either absolute value matters. The [regression](signed.py) places \(-2^{56}\) in one operand and forces seven fractional bits. Its scaled value is \(-2^{63}\). In the [previous observer](signed_before.json) the absolute value stayed negative, so a much smaller coordinate could set the maximum. Tests on each operand reached both the coarse and column checks and returned wrapped dots. The [repaired observer](signed_after.json) rejects all four. It rejects a column bound exactly \(2^{62}\) and agrees with exact signed dots and their differences at \(255\cdot2^{54}\) with opposing signs.

For any head \(h\), key \(i\) and subset of coordinates \(J\),

\[
 \left|\sum_{c\in J} q_{hc}k_{ic}\right|
 \le \sum_c |q_{hc}|\max_r|k_{rc}|
 \le 128\max|q|\max|k|.
\]

The coarse test accepts when the last expression is strictly below \(2^{62}\). Otherwise the observer requires the middle expression below \(2^{62}\) on every head. Python integers evaluate the bound. It covers each product and any partial sum of the signed 64-bit reduction. Subtracting the maximum retained dot has magnitude strictly below \(2^{63}\). The observer uses assertions, so optimization flags that remove assertions invalidate these checks.

## Independent reconstruction

[The script](wide.py) computes the scale and peak from unsigned BF16 magnitude bits at each exact query prefix. It checks six separate histories and the three windows of one nested trajectory. Across 3,456 calls the greatest scaled operand magnitude was 658,505,728. Exactly these two calls exceeded the coarse limit, agreeing with the [reader team's census](accumulator.json).

| History and offset | Coarse | Column bound | Dots | Stops | Largest guard / observed error |
| --- | ---: | ---: | ---: | --- | ---: |
| [RULER 32K, 354](ruler-32768-354-355.jsonl) | 7,642,045,617,694,310,400 | 319,156,548,012,081,152 | 130,700 | 1, 3, 1, 3 | 4.8727% / 0.6335% |
| [Nested 64K, 201](nested-969-970.jsonl) | 4,618,019,205,403,377,664 | 167,303,959,172,612,096 | 261,160 | 2, 2, 1, 2 | 4.8522% / 0.5543% |

Percentages round up. I split the scaled operands at 24 bits, with a signed high limb and an unsigned low limb. Each limb has magnitude at most \(2^{26}\), so each 128-term subtotal is at most \(2^{59}\) in magnitude. Python integers recombine the four subtotals. All 391,860 dots and the differences supplied to MPFR matched. I then reconstructed the two completed tapes and repeated the integer weight and FP32 midpoint tests in the [reader audit](review.md), taking an outward reciprocal for any positive shifted logit. All 23 reached head-level decisions, hit and heavy masks, first entries, stops, and 2,944 candidate words matched, including all 1,024 emitted FP32 words. Independent guard estimates differ by less than \(1.76\cdot10^{-12}\).

The RULER query proposed all 32,511 eligible rows and skipped zero regions. The nested query skipped 655 of 8,144. Both beat matched split on distinct K and V lines. Adding padded source lines only to the new reader reverses both comparisons. Neither query passes its ordinary K3 cap, although RULER's observed raw-key unread mass is 2.463% after rounding up. The census covers every stated prefix. Independent tape reconstruction here covers the two exceptional queries only.

## Reproduction

Use the [reader audit environment](review.md#reproduction) and set `NESTED` to the folder containing `nested.npz` and `nested.json`. The nested query cursor is \(2\cdot384+201=969\).

~~~sh
rtk proxy timeout -k 5 120 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$REVIEW/signed.py" "$READER"
rtk proxy timeout -k 5 180 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$READER/check_accumulator.py" "$RAW" "$NESTED" > "$OUT/accumulator.json"
rtk proxy timeout -k 5 180 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$READER/lifecycle.py" "$RAW" "$OUT" --case ruler-32768 --mpfr "$MPFR" --start 354 --end 355
rtk proxy timeout -k 5 180 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$READER/lifecycle.py" "$NESTED" "$OUT" --case nested --mpfr "$MPFR" --start 969 --end 970
rtk proxy timeout -k 5 180 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PYTHON" -B "$REVIEW/wide.py" "$READER" "$RAW" "$NESTED" "$OUT" "$MPFR" "$OUT/accumulator.json" "$OUT/wide_proof.json"
~~~
