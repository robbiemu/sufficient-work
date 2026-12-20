# H2 test plan before seeing the 1.5B activation scores

The [H2 criterion](../../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) asks for one shared mask, actual low-bit layer error including severe tails, and a measured comparison with a budgeted search. The [0.5B comparison](../../../records/69b284f3-5c28-4c29-8aeb-db3b8af891ce.md) motivates a confirmatory **MLP down-projection** test on the larger Qwen2.5-1.5B-Instruct checkpoint from [the decoder replay](../../rekv-engineering/serving/decode.py). A separate attention-output bank tests the boundary with the same rules. A failure on that bank must be reported separately. No result about model loss, other checkpoints, or arbitrary inputs follows.

## Bank and holdout

Use zero-based layers 4 and 12, one 128-sign vector **shared across both layers**, all contiguous groups, documents and domains in a bank. Fit the MLP bank separately from the attention bank. Capture unmodified FP32 layer inputs with eager attention using the original BF16 checkpoint weights widened to FP32. Use the [public parent and window procedure](../../../scripts/capture_hadamard_corpus.py) with its pinned WikiText-2 articles, CPython 3.12.10 library files, tokenizer data, seeds and positions 48–59 of each 61-token window. Keep the first 24 eligible parents of each domain in the original seeded order for calibration. Evaluate every remaining eligible unique parent after removing any repeated 60-token model input, giving calibration priority. Verify the disjoint sets and publish hashes. This is a census of those fixed windows. Earlier smaller-model studies used these corpora. No unseen-population or pretraining-disjointness claim.

## Selection and cost

Apply the existing normalized dyadic Walsh selector to all width-128 groups in the bank at its bank-size temperature. Compute the actual projected calibration SSE, audit the selected signs with the existing stored-input integer crest threshold and fail the dyadic arm on audit failure. Compare with plain Walsh and with the lowest summed calibration layer SSE of plain plus seeded random signs. Use the nine seeds in [the prior matched replay](../../../scripts/replay_hadamard_matched_clip.py). The random winner gets the same audit and keeps its place even if the peak test fails. The test of interest is layer error. All candidate scoring uses the same stored FP32 group step of 0.90/7 times the rotated peak, round-to-nearest-even, signed codes −7 through 7, and reference weights. Compute the output residual after inverse transformation with the repository's binary64 layer scoring. No runtime escapes or mask changes.

On a single Spark CPU thread, time complete warm calibration from the same prepared bank. Include construction or draws, scoring, comparisons and verification. Time plain as well. Use alternating orders, choose adjacent random-draw counts by measured calibration medians alone, one at or below the dyadic median and the next above it. If a single draw already costs more, keep that comparator. Compare to **both** brackets, including all winners, and report timing variability, setup and experimental repeats separately. Archive masks and calibration scores before evaluating the holdout. Do not rerank using evaluation scores.

## Frozen gates

Test every layer × domain cell separately. Primary reliability requires all of the following in all four MLP cells.

* Aggregate layer SSE divided by reference output energy at most 1.5%, nearest-rank p99 token squared relative error at most 2%, and at most one in a thousand tokens above 3%. Report the maximum as well.
* Against every seeded winner in both brackets and against plain, at most 1% additional aggregate layer SSE, at most 2% additional token p99, and at most 5% of parents with more than 10% extra document SSE. Report the largest document ratio as well.
* The dyadic median must be no more than the upper search median. Give the lower cost too, including the difference in draws. Account separately for input capture common to all arms.

For a zero denominator use zero for zero error and infinity for positive error. Use direct inequalities for comparisons. The absolute caps are explicit engineering targets motivated by the prior roughly 1% MLP aggregate and 1.2–1.4% token p99. Relative margins and the severe incidence target use an exploratory reaggregation of the old 0.5B results. These choices have no independent timestamp. Passing indicates reliable finite-panel control within these margins, without requiring a win on mean error. Keep a failed gate visible even if an average improves.
