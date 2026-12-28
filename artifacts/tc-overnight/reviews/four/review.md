# Independent review of restarted scoring and the four-query control

24 December 2026 UTC. I support the corrected [query check](../../t/night_exact.py), [layer observer](../../t/night_layers.py), [retention](../../t/night_keep.py) and [supplementary replay](../../t/night_four.py) for the registered numerical diagnostic with a fixed CPU environment, enabled assertions, one worker and private journals. I found a failure of the original norm-only check and reproduced its repair. Near-zero centered norms need separate scrutiny.

The [input manifest](INPUTS.sha256) pins the code, plans and supplied tests. The [ledger](../../plans/ledger.md) through the layer profile entry comprised 49 lines with SHA-256 `3021cede1a24b0a35a473757f2c3b0bc928a2fd911f2e477c0bcbec08ef8804a`. I ran synthetic checks locally. I did not access the measurement host, checkpoint, real data or trial outcomes. This review covers the computation and restart semantics. It establishes no observed success rate, time advantage, layer reweighting guarantee or fine-tuning benefit.

## A restart that changes the answer

[The witness](witness.py) changes only the repeated full query. Every readout has hidden value 1 and residual $(-0.5,0.5)$. All input derivatives and block contributions vanish. The remaining scalar is 1 on candidates 0–15 and 2 on candidates 16–63. The query scalar starts at 2. The full order selects 16–31 by position among tied winners. The readout selects 0–15. Their centered scalar updates are $0.25$ and $-0.75$.

Stop after scoring the first 16 candidates. If the repeated query scalar changes to $-2$, its squared norm remains 4.5. All folded readout comparisons agree. [The old driver](../../t/night_current.py) accepts the mixed scores, the full set becomes 0–15, the centered cosine changes from $-1$ to $1$ and the joint decision flips to pass. This deliberately violates query stability. I have no evidence of such a change in a live trial.

The repair fingerprints the shape, dtype and logical bytes of the named query fields. It rejected this change before the next batch marker. Restoring the good query reproduced both sets of scores, orders, 26 Gram contributions and decisions. The supplied tests also rejected 32 changed repeats and accepted 32 good repeats across both modes and all partial lengths. A legacy query marker lacks the required digest. Keep each journal on its original driver and check earlier logs for any actual repeats. The journal key alone omits the query wrapper and observer. Check both query sources, the full query and all 16 batch profile sources, and the retention source separately.

## Direct comparison with dense gradients

[The independent checker](check.py) differentiates cross-entropy on a 2,130-parameter causal toy graph with tied input and output weights, repeated IDs, right padding and 24 distinct blocks. A separate output weight copy gives the isolated head derivative. For the tied parameter the gradient is the sum of input and output derivatives. Its dot has four terms including both mixed products. The observer recorded 129 vectors of 29 terms. Every head term and every full reduction agreed exactly with its corresponding numerical score operand in the fixture.

I tested both pass orders through the actual `night_exact.py final` and `night_layers.py final` entry points and `night_four.main`. Only synthetic inputs, loading, telemetry, storage availability and interruptions were staged. The observer left query digests, score rows, primary Gram contributions, control scores and decisions unchanged. Direct gradients agreed on all six orders, 640 candidate-query dots within tolerance, all 26 contributions to the eight-group Gram, eight raw or centered directions and the four endpoints per comparison. The largest absolute discrepancy divided by the larger of 1 and the absolute dense value was $2.303\times10^{-7}$.

For four queries, sum the four candidate dots and divide by the square root of the candidate squared norm times the sum of the 16 query Gram entries. The factors of four cancel. With queries $(100,0)$ and three copies of $(0,1)$, the unit-axis scores have ratio 100 to 3. Averaging individual cosines reverses that order with ratio 1 to 3. The code used the former. The label orders use frequency then position. Every update uses unnormalized **full** candidate gradients. Centering subtracts the same 64-row mean, excluding the queries. An empty matched group uses a pool placeholder only for storage. Its actual membership remains empty.

[Boundary checks](negative.py) rejected five damaged journal files, a stale digest, changed canonical scores or orders and an altered common Gram. Exact zero centered squared norms yielded undefined cosines. A numerical boundary remains. For 64 identical readout gradients with hidden value 1.39 and residual $(-0.4,0.4)$ in FP32, the exact centered vectors vanish. On this build Gram subtraction left a squared norm of $1.11\times10^{-16}$ and both cosine routines returned 1. The checker preserves the rounded matrix too. Inspect centered squared norms relative to the raw pool and selection scale before interpreting a pass. The frozen [primary](../../plans/training.md) decisions and [explanatory controls](../../plans/diagnostics.md) remain separate.

## Work and coverage

* Three synthetic primary stops left 43 of 59 pieces reusable. Both singleton repeats occurred in earlier attempts. The last receipt showed none in `repeated_now`. Count all `repeat_query` log entries and interrupted calls. The current wall plus carried seconds includes earlier published arithmetic. It omits earlier setup, some publication and revalidation, abandoned work and earlier repeated singletons. A sum of whole job clocks already includes the carried work.
* Query verification is in score elapsed time. The observer's conversion time is inside query wall or batch contraction. These overlap the measured calls. Retention review and the final receipt write follow the recorded panel wall. Charge process setup, verification, retention and lost work once in whole-run accounting.
* Three control stops left 29 of 50 pieces reusable. Each control used two fresh full calls of sizes one and four. It reused the same 64 canonical candidate norms and factors, recovering 24 layers twice with 768 factor checks per pass. Charge the original acquisition as a dependency of any standalone comparison, plus both passes, query work and validation. The singleton must reproduce both orders, its norms exactly and its scores within $10^{-10}$. The same three primary means are checked in every component and in total.
* The 80 GiB check covers retained candidate journals. At the [specified widths](../../shared/capture_shared.py), raw array sizes per subject are 2,286,747,648 bytes for candidates and 626,918,400 bytes for the two query snapshots. Across 26 subjects this is about 55.37 and 15.18 GiB before headers and failed slices. Free space must exceed the cap. Check the retained prefix before starting. The [control](../../plans/reuse.md) checks candidate availability after measuring the queries. Follow the [saved order](../../plans/execution.md), stop at a gap and report coverage out of 26.

## Reproduce

I used Python 3.11.15, NumPy 2.3.5 and CPU PyTorch 2.12.1. From `artifacts/tc-overnight` with those packages available, run the following. The [script](replay.sh) checks all input pins and supplied summaries. It removes only varying timing and private-byte log lines from the supplied tests. Other numerical builds may change the last digits and whether they recreate the rounded cancellation matrix.

```sh
set -euo pipefail
(cd reviews/four && shasum -a 256 -c SHA256SUMS)
bash reviews/four/replay.sh | diff -u reviews/four/stdout -
```
