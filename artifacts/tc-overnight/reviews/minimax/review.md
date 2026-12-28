# Independent review of randomized top-set assurances

24 December 2026 UTC. Fresh mathematical and computational review by OpenAI Codex, GPT-6 family, using Python 3.11.15. The precise model variant and thinking setting were unavailable.

**Verdict.** I support the [minimax result](../../t/theory/minimax.md) for comparison queries and for unrestricted numerical keys on its free infinite domain. The supplied replay matched byte for byte. My [separate calculations](check.py) and [small exhaustive games](small.py) agree. The monotone frontier assumes monotonicity on the sampled order. The 32-probe bounds leave the unrestricted adaptive value undetermined.

## Which panels have to pass?

For 16 insiders and 48 outsiders, require at most 1/20 probability of issuing an assurance on **each fixed panel** with at least five misses. Freeze the head information and the panel before drawing private bits. Require the same full key, including the tie rule, in partial and direct evaluation.

* If every perfect panel must pass almost surely, the minimum cap is 31. The exact worst clean-sample probabilities on bad panels are 6697/131976 at 30 and 1683/39104 at 31. The former exceeds 1/20. Random abstention reduces the best uniform perfect-panel coverage at 30 to 32994/33485. The latter allows full coverage at the 9+22 split.
* If all panels with zero through four misses must pass almost surely, the minimum cap is 64. Even with 63 probes, the least possible worst bad-panel assurance probability is 5/48. At 32, the best uniform coverage for this broader class lies between 11/140 and 16634052811/148399680000. The printed upper bound 0.11210 is conservative. Rounding the exact fraction up to five decimals gives 0.11209.
* The [frozen 10+22 rule](../../plans/training.md) accepts at most one inversion. On the [corrected extremal word](../../t/theory/pilot-rank-revised.md) the three successive area thresholds 0, 1 and 2 give risks 48947/1231776, 1189/25662 and 231263/2360904. The middle threshold meets the risk budget. This rule already covers every perfect panel. The later optimization does not change the prospective test.

On a fixed bad panel every assurance is wrong by definition. Repeated attempts, combined gates and panel selection based on the probe draw require separate guarantees.

## Why the bounds survive adaptive choices

**Perfect panels.** On the random within-stratum permutations, fix the seed and a complete comparison history on a perfect panel. Any two choices of occupied rank subsets with those counts have equally many label completions. Replaying the coupled bad word changes no observation unless both groups of marked ranks are hit. Thus each assuring path contributes at least its split's clean probability times its mass to average bad risk. This also proves the necessary cost and risk constraints for variable budgets. The split lottery realizes those constraints with uniform perfect-panel assurance masses. Enumerating all pure budgets and two-budget mixtures crossing 1/20 gives maximum expected savings 1379022/40675, attained at budgets 30 and 31. A pure zero-reward, zero-risk choice is included at 64. These are candidate scores with reuse on fallback.

**Numerical keys.** For each precision, the Ramsey coloring includes the unconditional masses of all next actions at every ordered ID list and every permutation of replies. Histories are finite up to the cap. For each parent and child one can choose compatible representatives for that edge, with discrepancy at most one rounding bin per coordinate. Simultaneous convergence on all coordinates gives exact root and parent conservation, including zero-mass paths. Realizing every full order on each homogeneous grid passes all closed linear per-panel inequalities to the limit. The grid can depend on the rule and precision, never on the realized seed. An ex ante list can be retained for a nonadaptive design. This needs arbitrary distinct assignments from the same infinite set at fixed head information. With two IDs and known distinct values 0 and 1, one probe determines the winner. Thus finite precision or a known head-to-full relation calls for its own upper-bound analysis.

**Deletion program.** Conditional on the binary word of fixed queue prefixes, arrival labels are independent uniform permutations within each side. This remains the right averaging law when a choice of past actions is included as an event inside the average. Conditioning first on the policy having reached the counts could bias that law. Deleting the last label of the chosen side gives each occurrence equal weight, with multiplicity even for identical parents. Earlier actions depend only on the remaining labels. Conversely normalizing the four masses at a word and applying the same recursion reconstructs the action probabilities. The rectangular priors have only clean or rectangular descendants, so the restricted dual loses no observation on their support.

I checked the four dual certificates by a different calculation. Give the three words prior weights proportional to the absolute payoff coefficients. At each observation average over the hidden counts compatible with that word, including every clean possibility. Use the remaining marked fractions for the next draw. The old insertion history contributes the same conditional label factor for every compatible world. Backward optimization of these forward transitions with terminal payoff equal to the positive part of the posterior mean sign gives the same four exact fractions as [the source output](../../t/theory/minimax.txt). This verifies the certificates without solving the full 64-candidate game.

**Monotone tests.** The maximal good diagram is a union of strips and the minimal bad diagram is a rectangle. For a deterministic lower set, the two largest accepted full strips force acceptance of every rectangle thin enough in either coordinate. Any accepted union of strips must satisfy both limits. The corresponding pivot therefore weakly improves both extremes. Thresholding a randomized monotone sample test and mixing over splits gives the claimed frontier. I searched all budgets through 32, ignoring only pivots with risk one once their slope was bounded by one. The optimizing risks all allow thinning to 1/20. At four misses the 16+16 pivot with indices 4 and 0 has risk 12586/107019 and good coverage 1798/9729 before thinning, giving 11/140 after thinning.

The monotonicity hypothesis should refer explicitly to the **sampled** word conditional on the split. For example, probe three of four insiders and the only outsider. With zero through three sampled insiders ahead of the outsider, use pass probabilities 0, 3/5, 2/5, 1. This violates sample monotonicity. Averaging over the omitted ID gives increasing full-panel probabilities 0, 9/20, 1/2, 11/20, 1. This example distinguishes the hypotheses. It makes no claim of beating the frontier.

## Why the last probe matters

Appending unseen outsiders last and inserting unseen insiders first extends every sample with at most g misses to a good panel. Unit coverage therefore forces passage on every such terminal comparison history of positive mass. On the minimal bad rectangle the two independent positions of mark g+1 give necessary caps 37, 48, 57, 63 for g from 1 through 4. Fixed-split sufficiency gives 43, 53, 59, 64. At zero risk, starting both queues with the marked extremes of the maximal good order leaves a bad completion if either omitted group has at least r−g members. Limiting each group to r−g−1 suffices to witness a larger square on every bad panel.

For g = r−1, grant both prefixes missing one label apiece. Any earlier policy can be simulated until it would exhaust one queue, fixing the eventual omission after padding. The stationary head and tail chains are independent. Deleting both held-out labels in the head or both in the tail gives the same word law, with independent uniform arrival labels in both cases. Those two events require opposite final probes. Their smaller mass plus the probability both omissions are essential is r/max(k,n). If one population has exactly r members the latter term alone suffices. Uniform omission in the larger group attains this risk. I solved the finite stationary equations and minimized the omitted-side loss separately for each visible prefix in all 91 parameter triples with both group sizes from one to six.

For example, take two IDs per side, r = 1, and full word IOIO. Holding back both essential IDs forces failure to witness an inversion. Holding back both IDs of the first IO or both of the second IO leaves the identical visible word IO and requires opposite final draws. Each event has probability 1/4. Together they force risk at least 1/2.

## Small games and scope

The exhaustive checker allows either first stratum and separate actions at every insertion history. It also computes the same two adversarial values by the word-deletion recurrence. At seven IDs, testing all 144 queue pairs for each of 35 words gives 1/9, 17/144 and 11/90 in order of increasing policy freedom. At eight IDs, all 576 queue pairs on each of 17 bad words give minimum unit-coverage risks 1/2 for fixed designs and 5/12 adaptively.

For [LESSER §6 as recorded locally](../../../../catalog/investigation.json), this gives a randomized recall diagnostic after tentative head ranking and before committing to selection. I used the [earlier source comparison](../rank/review.md) and local plan. I did no separate literature review or model measurement. The [deterministic T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for individual cutoff decisions and exact treatment of ambiguity. [T1c](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md) concerns a named top set under specified gradient observations. The present oracle permits false assurances and recall loss. Its bounds do not establish deterministic score cutoffs, transfer to a specified checkpoint, direction preservation, fine-tuning quality or elapsed savings.

## Reproduction

From `artifacts/tc-overnight`, with assertions enabled and this review in `reviews/minimax`, run the following serially. [SHA-256 pins](SHA256SUMS) cover the evidence and review files. Both independent scripts use only the standard library and no randomness.

```sh
set -eo pipefail
shasum -a 256 -c reviews/minimax/SHA256SUMS
python3.11 -B t/theory/minimax.py | diff -u t/theory/minimax.txt -
python3.11 -B reviews/minimax/check.py | diff -u reviews/minimax/check.txt -
python3.11 -B reviews/minimax/small.py | diff -u reviews/minimax/small.txt -
```
