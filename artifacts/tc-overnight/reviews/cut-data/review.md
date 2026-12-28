# Independent replay of the strict cutoff measurements

**Verdict.** The saved measurements support a conditional answer to [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) for repeated validation requests on an acquired bank of full-gradient features. Every tested decision agrees. The savings count exact affine evaluations after acquisition. This evidence leaves fresh gradient acquisition, training outcomes, complete rankings and general lower bounds open.

The [path plan](../../plans/query-paths.md) and [index plan](../../plans/cut-order.md) specify four rays and a strict zero cutoff. The plans disclose prior single-query results. All 26 final subjects appear in frozen order. “Held out” applies to the four-query outcomes at registration. The reports alone cannot independently establish registration time.

## Decisions and scope

[The replay](check.py) pairs each [four-query receipt](../../t/four/) with its [canonical panel](../../t/panels/) by digest, subject and position. It excludes the singleton control and divides each of the other four full dots by the binary64 square root of the candidate squared norm. Regard the rounded quotients as exact dyadics. Each query interpolates from their mean to one quotient. The candidate norms are positive and the recorded full Gram gives a positive query norm throughout every segment, checked at endpoints and any interior minimum. Omitting this common denominator preserves the sign. The center order and signs also match the separate four-query scorer.

Independent endpoint interpolation supplies the 64-bit oracle in original ID order. The five [measured builders](../../t/cut_cached.py) agree on 26,728 grid requests and on every endpoint, interior zero and intervening open interval sampled at its midpoint. The union contains 31,440 distinct path and parameter pairs. Between consecutive zeroes all affine signs and threshold comparisons stay fixed. The grid alone hits no zero. The 2,402 crossings occupy 2,304 distinct interior coordinates across paths. Six coordinates have simultaneous crossings, with up to 19 rows. An extra eight-row regression checks mixed slopes at a shared root, endpoint zeroes and a constant zero.

For example, [subject 12](../../t/four/four-12.json), ray 1, has only one switch. Candidate 26 starts positive and leaves the mask at exactly $2039436215560443/16563537567119971$. A decreasing row changes at equality. An increasing row enters only afterwards. At a shared zero both are excluded.

On a fixed segment, equal Boolean answers at both ends certify the entire segment. With $k$ differing rows the trit rule evaluates exactly $k$ scores per request, saving $64-k$. The observed range is 1 to 56. Across four rays per subject the union rule has 1,352 ambiguous rows out of 1,664. A segment with all rows ambiguous would save nothing under the trit rule.

Ordering the switches with decreasing rows first at ties and complementing decreasing answers gives a prefix. Tracing actual evaluator reads reproduces the [reported counts](../../reports/paths.json) for one grid pass. Direct uses 1,710,592 affine scores, endpoint trits 617,314 and sorted search 160,540. The sorted maximum is seven on the grid and over all cells. Three paths reach seven, on 172 grid requests altogether. The numeric index uses zero online source rows. Its midpoint search implies 117,494 stored threshold comparisons, at most six per request. The per-row transition baseline compares all 64 nonconstant rows on each request.

Across 104 paths the numeric index uses 160,384 mask bits plus 269,319 bits summed over threshold fields. Sorted search uses 46,592 permutation and orientation bits plus a 6,656-bit orientation cache. The trit mask and ID lists use 21,068 bits. These logical counts exclude framing, Python overhead and the common input bank.

## Timing and dependencies

All 1,560 [timed records](../../reports/path-clock.json) match the independently reconstructed 257-mask digests and explicit halfway masks. The five source digests and index plan match. [The benchmark](../../t/bench_paths.py) rotates method order by subject and round, retaining all 312 subject, ray and round combinations per method. The [summary](../../reports/path-time.json) reproduces, including paired medians and strict break-even calculations.

| Method | Setup + one, ms | Setup + grid, ms | Grid wins incl. setup vs direct | Median paired grid ratio incl. setup | Break-even requests |
| --- | ---: | ---: | ---: | ---: | ---: |
| Direct | 1.756 | 329.882 | — | 1.000 | — |
| Transitions | 13.768 | 293.344 | 311 | 0.890 | 65 |
| Trit | 7.383 | 123.318 | 312 | 0.329 | 9 |
| Sorted | 81.057 | 237.285 | 312 | 0.728 | 120 |
| Numeric | 21.296 | 51.404 | 312 | 0.152 | 19 |

Times sum three rounds, with a fresh verified index for each path and round. Every method returns a full bitset. Direct wins all single-use pairs. The field `center` stores the single at $t=1/2$, executed immediately before the grid. Grid totals exclude that call. Break-even assumes future requests cost the observed pooled grid average. The shared construction of all affine banks took another 3.443623 ms once. File reads and cross-method digest verification sit outside the method totals. These paired Python measurements establish no timing guarantee on other hardware or request mixes.

The [reuse plan](../../plans/reuse.md) depends on the primary panels and additional four-query controls. Their recorded wall and carried pieces sum separately to 4,942.692 and 4,919.435 seconds, excluding launch setup. Each supplementary receipt includes one singleton and four batched query examples. Recorded retention reached 59,460,481,365 bytes within 80 GiB. The offline comparison adds no model evaluations. This replay checks receipt accounting and the timing transcript. It cannot certify host isolation, elapsed time independently, or the entire sprint budget.

## Reproduction

The [70 pinned inputs](inputs.sha256) identify the sprint evidence and question on checkout base `40977a9`. Run from the project root and compare with [saved stdout](check.txt).

```sh
review=artifacts/tc-overnight/reviews/cut-data
shasum -a 256 -c "$review/inputs.sha256"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$review/check.py" | diff -u "$review/check.txt" -
(cd "$review" && shasum -a 256 -c SHA256SUMS)
```
