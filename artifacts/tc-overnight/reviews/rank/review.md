# Independent review of the prospective gradient diagnostics

23 December 2026 UTC. Internal mathematical review by a fresh Codex agent, Python 3.11.15. The model setting beyond the agent family was unavailable.

**Verdict.** I reproduced the saved outputs and support the revised claims under their stated observation and sampling models. The bank test permits a decision for a group of unseen tasks before ranking them. The frozen Kendall test also permits a decision before ranking the panel. The stratified recall, optional stratified Kendall and deterministic update tests use a tentative head ranking before committing to selection. Only the rank and bank rules in `plans/training.md` have the status assigned there. The optional variants require their own prospective label if evaluated. None of these proofs establishes empirical coverage or lower elapsed cost on Qwen.

## Evidence

All paths below are relative to `artifacts/tc-overnight`. These SHA-256 hashes identify the final files I read and checked.

```text
66760f7dbe583ff5d617dafe7b4fbc84babead10a38f1576502e76cb9a973d6c  plans/training.md
b0891e06c09b6960dc71267fab367da3caf2bd888943a47bc1eb208afdd965ec  plans/draws.json
2c6a6e4b94994fb03cfff2c421d7e6138c2ac9fe6eb52b098952e5d5e9ce5e64  t/theory/pilot_direction.md
33a69e0c9f6eeb320a3531f84dcaf6e6edf6042caca525d85b157d75dac83667  t/theory/pilot_direction.py
50146e253b97ac7e48db063e642585986bad8a467122dcd4ebc146ee3ef2a635  t/theory/pilot_direction.txt
265aa4214213bc53f016d2c491a5dde487c6d8ca3bbaec6d1b21ba040c94ce3a  t/theory/pilot_kendall.md
f9153a07c9b2eec804e86708acb946332f7557789d933dde70b134e62c22a42a  t/theory/pilot_kendall.py
e9bc3266ee19099a7e6ada33a66353ea5cbda0146ceddd8e6f6c5b6ddaeb74f6  t/theory/pilot_kendall.txt
87e88422a9aa01d75978d11684d4820c7b9b849a416676b20e2543c373405a5c  t/theory/pilot_rank.md
adb952bf9d196bfc26ead6ade537278504cd427ad61675436c36756374e67297  t/theory/pilot_rank.py
a37b18b94d01c6a1ae8b1c53efbb29e9be4cb0ee76894fc4edfb3507664f68ad  t/theory/pilot_rank.txt
0b78adfedeac61dfb1f87c0503b9caa9f92303b23d327c1b2b69e45f10df3387  t/night_data.py
cad15851f34ef44029390a82f6403c768125f46d8347cdd6288b7fb39142362b  t/make_panels.py
```

Earlier direction note, code and stdout were `0d9335837e3507b6a6841fc808da782cbe454616675ce15a47e3171f367948fe`, `43a9001d18978ee24802a787de0a3111ba418da1359dccfe533b3c879fb2d02c` and `d9348bd78a85ccd42c3b3469ba2c7f03e5b9130241186867fd05b92e445a28c9`. Earlier Kendall note was `f057cc871430684b04d66ca7af46e83fc5bc603ea586259448ef8f97366baabe`. I reproduced the three original outputs, then repeated all three on the revised files. Every `cmp` matched. The revised code now abstains for nonpositive cutoffs even on full-pool pilots, and the revised text and code permit independent scales using joint concavity. The Kendall exact-order claim now explicitly requires agreement if and only if the test passes. These changes address my objections.

## Sampling, tests and accounting

- The 5, 26 and 26 names are unique and disjoint. The 57 candidate permutations and all 912 unordered pair draws are well formed. The stored training-plan digest matches. The input generator applies the specified hash ordering and keeps the first four dev rows separate. I read the generator and tokenizer definitions without running the models or reading raw examples. A saved permutation verifies the realization. The file alone cannot establish OS entropy, independence from later choices or the time of freezing.
- A uniform random order restricted to two fixed strata induces independent uniform within-stratum permutations. For any two specified relative orders there are exactly `C(N,k)` interleavings. A draw-dependent head or reference order invalidates this argument. Make stable ID tie keys from row positions and require the same comparison outcomes for partial and direct evaluation. Numerical batch dependence, NaNs and zero denominators require an explicit failure path.
- At least six fixed misses in 52 leave no audit misses with probability at most `C(26,6)/C(52,6) = 253/22372`. A union bound across four predeclared endpoints gives `253/5593 = 0.0452351…`. This controls the probability of ever authorizing a bad endpoint under the randomized split. It does not control error conditional on authorization, and it applies only to the fixed 26 remaining tasks. Failed or incomplete requests cannot silently disappear. Changes to the model, tasks, prompts or outcome definitions based on the split can void the fixed-bank interpretation.
- For top-16 recall, each of five marked winning outsiders outranks each of five marked missed insiders. With X and Y marks sampled, their rectangle contributes area at least XY. The four-block order achieves equality. Passing means zero sampled marks on either side, or exactly one on both. Counting those disjoint cases gives `1189/25662 = 0.0463331…`. Letting area two pass raises the worst probability to `231263/2360904`. I also checked all 16,128 nontrivial-stratum order and subset choices at N=7. Repeating a failed test once with fresh independent probes gives `1−(1−1189/25662)² = 0.0905194…` on the extremal bad order. On a fixed bad task all assurances can be wrong.
- The frozen Kendall rule has bad-order inversion count at least 505 among 2,016. With 16 independent pair draws its probability of passing is at most `(1511/2016)^16 = 0.00991706…`. Keep duplicate pairs for the comparison rule and reuse their scores. The frozen pair lists touch totals of 126, 656 and 672 distinct candidate IDs across development, audit and final tasks respectively, counting once per task. The final tasks span 22–30 IDs each. Those counts assume all pairs are tested. Failure requires completing the direct scoring work. Successful decisions still need the remaining head scores for selection.
- The optional stratified Kendall proof bounds a different pilot. A shift concentrates the two induced counts for subsets differing only by a swapped endpoint, leaving their sum fixed. Convexity of the hinge gives monotonicity. Repeated shifts terminate, yielding an isolated final vertex or a universal first one. Deleting that vertex justifies the two recursive branches. Their maxima need not come from one graph, so this is an upper bound. My independent packed-integer recurrence gave `B=613282303474048184`. Of all 29-subsets, `W=884359469524090560` fit. Counting those containing a fixed pair and dividing by the pair's pilot inclusion probability recovers each coefficient. The rounded-up coefficients imply conditional mean at most 26 on a pass. Jensen then gives `B/(14W) = 0.0495340191…`. The bad example has `63+…+56+29=505` inversions. Omitting all eight high IDs gives the stated pass probability. For perfect pilot agreement alone the sharp worst wrong probability for exact order is `299/376`.
- A data-dependent adversary can break either individual ranking guarantee. For every saved permutation I moved five unprobed outsiders ahead of five unprobed insiders, producing recall 11/16 and a clean pilot. For every pair list I kept all touched IDs in order and reversed all untouched IDs in a block at the more discordant end. That produces at least 1,008 inversions with all sampled comparisons agreeing. These are tests of the assumptions, with no evidence that the real outcomes were chosen this way.
- Charge the full audit, setup, all head and query work, deeper probes, gate work and unscored rows on fallback, with reuse only when implemented. The stratified candidate count per request is 32 on success and 64 on full fallback when keys are reused. Additional measurements of outcomes after the decision belong in a separate ledger. Report wrong assurances per attempt, wrong among passes when defined, coverage and abstentions. Individual 5% bounds do not supply 5% simultaneous guarantees across multiple gates, retries, or endpoints. I did not inspect a timed model scorer, validate its decisions against a direct implementation or establish comparative runtime.

## Centered direction and boundaries

For a true positive pilot threshold T the bounded branch has Δ = T²−β² > 0 and a>0. Squaring and completing the square gives the displayed ellipsoid. Its radial bound follows from the least eigenvalue Δ. For β=T and a≤0, positive visible norm prevents finite attainment. For β=T and a>0 or β>T one unread body can become arbitrarily long while winning. Fixing every other nonzero-support unknown below t is legitimate under independent completions. In the two centered sums the exceptional row has opposite nonzero coefficients, giving infimum −1. Include zero-support rows among the known inputs. At t≤0 the argument that all remaining rows can be pushed strictly below t need not work. A tied maximum counts for the exact miss calculation only with favorable ID. The replay deliberately overincludes weak ties for safety. My independent grid checked 7,776 two-dimensional ellipsoid cases including 482 attainable points. The one-dimensional demonstration code is not a general implementation for arbitrary supports.

At each possible number r of entrants the known winners must be the first k−r pilots. For r>0, full directional differences are averages of the per-entrant differences used in the test. Completing the quadratic in the common body center yields M. The visible nonzero condition and c>0 rule out a nonnegative quadratic bound at a zero target update. An identical-gradient pool has exact set recovery and undefined centered direction, so the explicit zero rule is necessary. For D>0 the scalar optimum is interior, and the envelope derivative fixes the norm ratio at that optimum. For D=0 an endpoint optimum admits the claimed ratio by increasing the unrestricted common-center norm toward the unit ratio. This sharpness requires a freely varying center. The simultaneous test remains sufficient.

The original caution about distinct scales was unnecessarily restrictive. Write g(z)=2−c(z+1/z). For any actual entrants use their mean z. Weighted Cauchy–Schwarz bounds the two negative quadratic penalties using their individual denominators zᵢ and g(zᵢ). Concavity of g only improves the second denominator. The revised proof therefore holds with a different scale for each entrant. I separately checked a strict improvement at c=4/5, k=2, m=(1,0), visible rows `(1,1,13/20,7/4,−19/10)` and first two probed bodies `1/100`. The two potential entrants have visible contrasts 3/10 and 5/2. Even dropping body penalties, all common scales fail the two-row check since `c²r∑qᵢ²−(∑qᵢ)²=172/625>0`. Using scales 11/20, 1 and 19/10 instead gives a minimum certified margin `312014079/1276000000` in the corrected gate. All 245 checked completions satisfy the target, with zero, one and two swaps represented.

Tied weights matter. For two scalar embeddings W=(1,2) reused as the readout, predict label 1 after looking up ID 0. Divide each gradient by its positive wrong-class probability. Readout and lookup contributions are (1,−1) and (−1,0), so the squared full norm is 1 instead of the separate-block sum 3. Query ID 1 has true gradient (2,−3), yielding dot 3 on the candidate-unused row. Using a copied readout for that query projection gives 2. Thus the entire copied matrix can rank candidates, but the certified visible blocks must be actual common orthogonal projections, with the true full validation projection even on candidate-unused rows.

## Oracle limit and scope

At b=0 the feature-table gradients vanish and the derivative in the scalar b coordinate is the hidden entry times the common logistic factor. The base and each one-row alternative have identical observed transcripts until the altered ID is queried. Coupling all random bits works even with adaptive stopping. Summing `P(assure on base and omit j) ≤ α` gives the stated savings bound Nα, hence at most 10% coverage with at most N/2 probes at α=5%. Uniform sampling and thinning attain the coverage bound on this restricted family. This statement assumes a fixed assurance target and full fallback for all abstentions. Access to hidden parameters, free aggregate measurements or extra network structure changes the observation model.

I checked every one-row alternative at N=64,k=16. Every one preserves recall 15/16 and Kendall τ at least 15/16. All have negative centered dot and raw cosine magnitude below 4/5. The rank goals therefore cannot supply the update goal. Conversely, the two-entrant example certifies direction even with disjoint selections.

[LESSER §6](https://arxiv.org/html/2610.03702v1#S6) asks about predictions before selection. [Proposition 1](https://arxiv.org/html/2610.03702v1#S3) explicitly uses a readout-only copy. [Appendix F.1](https://arxiv.org/html/2610.03702v1#A6.SS1) studies native-parameter cosine ordering and Spearman, whereas these rank targets are recall and Kendall. [Appendix F.2, Eq. (5)](https://arxiv.org/html/2610.03702v1#A6.SS2) specializes to the proposed centered cosine for equal example weights, one full selected batch and the exact pool mean. The paper's measured token-averaged minibatches and estimated center differ. Neither gate establishes preserved training trajectories or fine-tuning accuracy. The prior T1c cohort-Gram result has a different deterministic information model. The new rank proofs give randomized guarantees, and the exact possible-miss result uses independent supports. I did not assess novelty or attempt the entire open question.

## Reproduction

From the project root set `review` to the directory containing this review and its adjacent checks. No network, model weights, Spark or repository edits are needed for these replays. The source-paper scope check used the public arXiv HTML v1 separately.

```sh
set -e
for name in pilot_rank pilot_direction pilot_kendall
do
    python3.11 -B "artifacts/tc-overnight/t/theory/$name.py" | cmp - "artifacts/tc-overnight/t/theory/$name.txt"
done
for name in audit hinge boundaries scales recheck
do
    python3.11 -B "$review/$name.py" | cmp - "$review/$name.txt"
done
```

