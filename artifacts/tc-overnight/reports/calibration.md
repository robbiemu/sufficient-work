# C · Keep enough information for every W4A8 mask

**Assessment.** The [written criterion for C](../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) has a constrained positive answer. For the fixed weights, two fixed calibration batches and the tiled quantizer below, the sketch changes **neither loss at any mask**. Consequently it preserves feasibility, the optimum and every tie at every second-product budget. It was smaller than the original inputs for all 168 projections, even under a dimension-only bound that allows arbitrary finite BF16 inputs. This is a storage result. Construction still evaluates both alternatives. Total calibration time did not show a saving.

[Theorem and necessity proof](../shared/theory/loss-information.md) · [Storage plan](../plans/loss-sketch.md) · [All packets](../shared/sketches) · [Results](pack.json) · [Independent theory check](../reviews/loss-info/review.md) · [Independent packet check](../reviews/pack/review.md)

## Before calibration

Use one frozen BF16 projection of shape $m$ by $k$. Each consecutive group of at most 64 outputs takes one shared choice of /7 or /8 clipping recipe, with separate binary16 scales per row. A8 /127 column rounding is fixed across all masks. Use two batches of 32 input columns each, exact products of represented numbers, and a sum of squared errors over the output entries of each batch. All axes are fixed. See [the quantizer](../plans/shared.md) for ties and clipping.

1. Check that choices affect disjoint output groups, that the objective adds over them and that both calibration batches stay fixed. This is natural when fitting a single projection for two traffic classes. A later change to weights, calibration population, input rounding or output metric may require a rebuild.
2. Put $g=\lceil m/64\rceil$, $L=\lceil\log_2 k\rceil$, $a=1046+\lceil\log_2(32m)\rceil+2L$ and $b=517+2L$. For the supplied binary format with positive 32-bit dimensions the worst byte size is
   $$
   56+\lceil 2a/8\rceil+\lceil 2gb/8\rceil .
   $$
   Check that it is smaller than $128k$ bytes of inputs. For maps sharing the bank, add their bounds before comparing. Saving space is a sufficient condition for this use. Exact loss preservation holds even if the inequality fails.
3. If certification of a completed exact deterministic search within the declared state limits is also needed, check $g\le16$ as in the [solver report](shared.md). There is no such limit on evaluating a given mask from the sketch. A search cap is an unknown.

For example the smallest inner width in the selected transformer is 896, so a two-batch bank already costs 114,688 bytes. The largest expansion has 4,864 outputs but only 76 binary choices. Its bound is 10,530 bytes. Narrow attention projections need even less. At $m=64,k=2$ just the header and worst-case offsets exceed the input, so the storage precheck can genuinely fail.

## What must be remembered?

For each task keep the loss at the all-/7 choice and the signed change for each single switch. Each masked loss is the starting loss plus the sum of its switches. The identity follows by adding over output groups. It preserves even the costs of dominated masks, and it commutes with expectation over complete weight masks. Opposing changes in different groups cause a shared-budget tradeoff. A cross term between two groups violates the identity. For example $(s_1+s_2)^2$ has single-switch costs 1 and 1 and joint cost 4.

The strongest storage comparison is with an optimal representation that only has to return one winning mask and the exact first price, or identify infeasibility. With $g=76,k=896$ any such worst-case exact deterministic answer needs **at least 76,622 bits**, even if all the weight information and both encoded activation batches are available. Our wider interface uses at most **83,792 payload bits** before framing and byte rounding, 9.36% above that lower bound. This follows by embedding independent changes at 488 binary places per task and group and independent 1,038-bit offsets in the BF16 inputs. The first budgets permitting each switch count recover all those hidden values and the ordering. The [construction](../shared/theory/loss-information.md#necessary-even-for-optimizing) uses saturation and extreme exponents. The much smaller actual files are consistent with this worst-case lower bound. No conclusion about approximate or coarse-grid answers follows.

## Census on the original two batches

The checkpoint, all seven map families and all 24 layers were chosen before the [original measurements](shared.md). This supplemental storage comparison was specified after those losses were known. Its guarantee is algebraic on the entire stated class. Its byte counts describe this model and the selected batches.

| Retained representation | Bytes | Supported requests |
|---|---:|---|
| Unique BF16 input banks | 23,199,744 | Can change weights or quantizer with recomputation |
| Dimension-only upper bound | 693,432 | Both exact losses of every tile mask |
| Four unsigned group costs | 264,994 | Both exact losses of every tile mask |
| Two offsets and signed changes | **115,420** | Both exact losses of every tile mask |
| Deterministic staircase plus mask at each vertex | **28,058** | Optimum, one witness and the mean curve |

There were 96 distinct banks. **All 96** passed even after summing the shape bounds of all maps using that bank. Counting the inputs once per projection would inflate the baseline to 31,457,280 bytes. All three encoded formats include a 24-byte header, 32-byte integrity digest and separate stream padding. Only the signed packets are retained. These are logical file bytes and exclude filesystem allocation, common code and the lookup associating a file with a model layer. The files do not contain the original A8 or W4 fields. Reproducing those requires the underlying words or inputs. No deployment bit saving is claimed.

The curve was smaller in 167/168 cases. Block 7's attention output is the exception, 370 bytes for signed losses versus 395 for the curve. At position 9, the sketch occupies 122 bytes. The optimum at second ceiling 54.49 uses mask 0. Pricing mask 1 instead returns a smaller first loss but its second loss is about 54.5143.

**Where the curve loses information.** Use $W=(7,0)$ with each batch repeating $(32\pm1/4,127)$ 32 times, holding the sign fixed. Both instances have the same A8 words. Both curves have only mask zero, with losses $(98,98)$. The alternative mask costs either 22,050 or 28,322 per batch. The [independent review](../reviews/pack/review.md) checks this example and the complete census.

## Work and replay

* Construction from raw inputs needs the two target products and both decoded alternatives. It can stream the sums. The original guarded capture took 24.682 s, and exact cost tables took 45.045 s. Original grouped reduction and baselines took 0.06774 s and the deterministic tile merges took 0.00150 s. [Full accounting](shared.md#accounting) includes other overheads.
* The offline [storage measurement](pack-clock.json) on the coordination host took 0.418 s for all 168 archives together, including controls. Opening and decoding the source archives took 0.217 s and regrouping 0.0385 s. Packing the signed sketch took 0.0133 s, the group alternative 0.0100 s and the curve 0.00122 s. Sketch unpacking took 0.00486 s. Checking single-switch equality and both alternative decodings took 0.0593 s. Reduction from the sketch took 0.00478 s versus 0.00308 s on the grouped costs.
* All 4,920 zero or single-switch pairs, 540 deterministic vertices and 382 expected vertices agreed with the archives. Independent verification checked all 214 supporting segments. The six slots per projection contain duplicate ceilings. Across both contracts 2,016 responses include 336 infeasibilities and 79 two-mask mixtures. Shared lookup on already loaded curves took 0.00201 s. The two witness checks used those same answers. They took 0.0152 s for signed costs with a saved-answer comparison and 0.0107 s for grouped costs. A new solver invocation from a packed file was outside these timings.
* Querying a mask after decoding costs at most $2g$ additions. The [solver](../shared/solver.md) pays separately for optimization. Recomputing a trusted certificate from the original inputs costs another construction. The replay checks the saved arithmetic and pins. It cannot establish the contents of an unavailable checkpoint from a hash alone.

From `artifacts/tc-overnight`, with Python 3.11, the first four commands need only the standard library. The last also needs NumPy.

~~~sh
python3.11 -B shared/loss_sketch.py shared/sketches/projection-009.q4 --ceiling 54.49
python3.11 -B shared/loss_sketch.py shared/sketches/projection-009.q4 --mask 0x1
python3.11 -B shared/pack_study.py | cmp - reports/pack.json
python3.11 -B shared/test_sketch.py | cmp - shared/test_sketch.txt
python3.11 -B shared/test_information.py | cmp - shared/test_information.txt
~~~

This meets a specific calibration criterion. It leaves adaptive GPTQ feedback, unknown future weights, optimal general quantizers and [Sao et al.'s full finite-rate converse](https://arxiv.org/html/2609.05641v1#S10) open. The next empirical question is how many activation banks can be discarded when several different calibration recipes must stay supported.
