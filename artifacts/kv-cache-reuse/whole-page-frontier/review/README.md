# Independent review of the layer-zero whole-key page screen

I audited the group-1 screen against the fixed centered staged reader at pressure 0.005. The evidence uses checkout cd2a99f, the six pinned greedy development histories, the native layer-zero BF16 operands, and the verified JOINTKV2 stores. The full layer comparison retains the group-0, shared ID, value norm, and local tail bills. Python 3.12.10, NumPy 2.5.5 and zlib 1.2.12 reproduced every parsed field for two histories, PG-19 28988 at 32K and RULER seed 40 at 16K, across all five page and center receipts. That covers 328 setting/call records.

The independent recost rebuilt all 36 exact page partitions and regenerated the exact and box-synopsis wire bytes from the raw BF16 stores and zlib. It verified every packet digest, directory and permutation price, then decoded the receipts' masks and repriced all 480 whole-key and temporal setting/call rows. It also regenerated the center wire digests and checked the aligned norm prices. The center trials' replay regenerates page membership when pricing selected exact pages.

| Development comparison | Checked outcome |
| --- | --- |
| Near-exact per-class mass grant, log slack 0.05 | Every one of the six layouts won all 18 calls. Four-class ID order saved a median 316,224 B before the costs of obtaining the granted masses. |
| Free live score extrema with whole-key refinement | Four-class ID and value order each won 2/18. Four-class key order and all three sixteen-class layouts won 0/18. |
| Paid pre-RoPE boxes with whole-key refinement | 0/108 wins at pressure 0.005, with no exact retries. All sixteen-class variants opened every page. |
| Sixteen-class ID-order value centers with exact masses and proposal cutoff 0.035 | 18/18 certified and won. Median bill reduction was 141,120 B and the median number of closed pages was 126.5. The smallest saving was 11,008 B. |
| Free live score extrema with value centers | Both sixteen-class layouts won 0/18 at each cutoff. The four-class ID layout won 2/18 at both cutoffs, and four-class value order won 1/18 at cutoff 0.02. |
| Paid boxes with value centers | All 140 emitted results lost. Four setting/call combinations across three calls failed the gate at cutoff 0.035, with one in four-class ID order and three in four-class value order. |
| Four-class key order and free temporal score-drift extrema | 5/12 wins with free state and 0/12 after charging the state read alone. The least loss after reading all prior Float32 state was 128,512 B. The norm-cap variant closed zero pages at both widths. |

The temporal recurrence receipts contain 1,386 entries per group across the three panels. The smallest recorded Cauchy radius was 2,516.06 logits in group 0 and 1,063.06 in group 1. Each entry minimizes the worst-head, worst-class norm radius over shared earlier queries. That statistic gives the largest radius for the chosen reference and permits much narrower bounds for some classes. The temporal screen grants the previous query's exact class masses and, in the exact-change arm, the current native score changes within each class. The state price accounts for reading and writing Float32 endpoints and the exact previous queries and shifts. Producing the exact masses for closed keys is also granted.

## Certificate and assumptions

Native BF16 factors come from the same absolute positions used for exact rotation. For each product the sign of the factor selects the minimizing or maximizing endpoint. Float32 multiplication followed by BF16 rounding is monotone at the finite operands in this replay, and the rounded sum is monotone in each product. Directed corner dots, exponentials and class sums carry those enclosures to the certificate. The temporal enclosure follows by multiplying each old shifted weight by the exponential of the score drift and the known old-minus-new shift. Class extrema and outward Float32 anchor endpoints enclose the resulting class total. The replay's interval assertions check overlap with independently computed exact intervals. The enclosures follow from the endpoint operations.

For a closed page of total mass m, the virtual BF16 center c changes the true numerator by the sum of its row weights times their value differences from c. A radius r bounds that norm by U times r for the page upper mass endpoint U. The original energy satisfies Q_page at least L times the squared minimum original value norm. The final gate adds the omitted numerator bound using the lower original weighted-RMS scale. It guards the emitted vector for all six heads. The radius order and cutoff are proposal heuristics. Their oracle scale is computed from the exact native masses even in the paid-box and free-extrema center screens. Every center trial also starts with the granted exact-control V mask, then charges all initial and additional V loaded on opened pages. This mask and the proposal scale have no construction bill. A center trial that exhausts the remaining values above the gate returns no vector and has no completed route price.

The read model covers aligned warm traffic over a fixed sealed prefix with resident scratch. Exact key records and box synopses are packed and round-tripped. Permutation, fixed-width center fields, and prior state are priced at their stated aligned widths. No native timings, full publication bill, append cost, or end-to-end decoder results were measured here.

## Exact example and adverse boundary

With every logit zero, put three copies of value (1,+1/32) and one of (1,−1/32) on a closed two-class page. Pay four exact tail values (1,0). The unweighted class center is (1,0), closed ordinary mass is 1/2, the omitted numerator has norm 1/16, and the radius charge alone gives error below 1/64 weighted-RMS. The center therefore passes the output gate despite a large ordinary unopened mass.

With the same counts, take closed scalar values +1 and −1 and four zero tail values. Swap the closed signs between the classes. The total mass 4, center 0, radius 1 and original norm floor 1 remain identical. The possible exact outputs are ±1/4 and the original weighted RMS is 1/sqrt(2) in both cases. Any common output has worst-case squared relative error at least 1/8.

## Bounded follow-up checks

The 0.02 paid-box pressure screen on the same 18 development calls also won 0/108 against the fixed 0.005 staged comparator. The smallest excess was 158,464 B and all sixteen-class box tests opened all pages. Pressure relaxation alone yielded no crossover in this check.

Temporal state was repriced under the favorable assumption that only classes on ultimately closed pages would need the prior six-head Float32 endpoints and their indices would be known for free. Every nominal win still disappeared on reads alone. The least loss was 12,928 B even with the query and shift state waived. This comparison leaves room for a more compact state representation or state kept within a separately accounted fast-memory budget.

A second check stored the previous exact mass at page granularity and put each unopened page behind its paid BF16 value center. It grants the exact within-page extrema of native score changes as well as the common previous V-mask and proposal scale. Saving state across sixteen classes makes the page-wide drift spread larger. Across both widths, three partitions, two proposal limits, and offsets 31 and 63 on all six histories, there were zero wins among 136 accepted variants with free state. The least excess was 112,000 B and eight variants failed the gate. The combination is preserved in [the replay](center_temporal.py) and [the receipt](center-temporal.json.gz). The [paid-pressure screen](box-pressure02.json.gz) uses the adjacent page replay with pressure 0.02.

The output screen leaves K3 open. It checks a finite whole-page headroom and does not establish ordinary missed-mass control, practical query-dependent region masses, or sublinear candidate generation.

## Reproduction

Use [the packet's five original replay commands](../README.md#reproduction) on PG-19 28988 at 32K and RULER seed 40 at 16K, appending the options shown in its README and the prompt filter `--prompt pg19-test-28988-32768 ruler-niah_multikey_1-seed-40-16384`.

Give these outputs the names used by the audit's optional replay comparator, namely page-frontier-review-plain.json.gz, page-frontier-review-temporal.json.gz, page-frontier-review-grant.json.gz, page-frontier-review-extrema.json.gz, and page-frontier-review-box.json.gz respectively.

~~~sh
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$PYTHON" -B "$PACKET/review/check.py" "$PACKET" "$DEV_MANIFEST" "$DEV_STORES" "$BASELINE" \
  --replays "$REPLAY_DIR"
~~~

The source and output receipt SHA-256 digests are recorded in the same packet. The frozen development page source begins 7a742cddabb2, the centered page source begins ded81bc53280, and the baseline digest begins dce1cb0a350a.


Reproduce the combined temporal center screen with the same packet, inputs, and baseline used above.

~~~sh
rtk proxy env PYTHONPATH="$PACKET" OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 \
  "$PYTHON" -B "$PACKET/review/center_temporal.py" "$REPO" "$DEV_MANIFEST" "$DEV_CAPTURES" \
  "$DEV_STORES" "$BASELINE" "$REPLAY_DIR/center-temporal.json.gz" \
  --mode temporal --width 4 16 --layout id keys values --limit .02 .035 --offset 31 63
~~~
