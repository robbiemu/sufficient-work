# A fixed-panel test for head top-k recall

**Correction, December 24 UTC.** The [archived note](pilot_rank.md) printed 27 trailing outsiders in the 64-row example. The correct number is 43 because five of the 48 outsiders are winners. The [counting code](pilot_rank.py), thresholds, scores and decisions are unchanged. This copy corrects that exponent.

This test addresses a single-checkpoint version of [LESSER §6](https://arxiv.org/html/2610.03702v1#S6). Two arbitrary fixed total orders of the same N candidate IDs are given implicitly. The output-layer score yields the head order. Full-model scores are accessible one candidate at a time after computing the validation direction. Key both orders by decreasing score, then increasing ID. The test also applies to two issued numerical rankings with a consistent tie rule. A sampled score must induce the same key as it would in the direct comparison. Otherwise there is no single fixed target for this argument. Tied input and output parameters cause no difficulty for this rank-only theorem.

Let S and F be the first k IDs in the head and full orders. There are h = |S \\ F| = |F \\ S| misses, so recall is 1 − h/k. For target recall ρ, set h₀ = floor(k(1 − ρ)) + 1, using exact arithmetic at the cutoff. If h₀ exceeds min(k,N−k), the target holds identically.

## Algorithm before committing to a selection

1. Compute the head order, partitioning the rows into k insiders S and N−k outsiders. No final training selection has yet been issued. A requirement to predict before *any* head scoring would exclude this design.
2. Sample s insiders and t outsiders uniformly without replacement, independently across strata. These counts, the target and risk level must be fixed before seeing pilot full scores. Use randomness independent of the panel. A fixed post hoc deterministic subset has no such guarantee.
3. Request only those s+t full keys. Sort the sampled outsiders in descending full-key order. Let bⱼ count sampled insiders outranked by the jth outsider. Compute A = maxⱼ j bⱼ, with empty maximum zero. One pass through the merged pilot order suffices.
4. Let X and Y be independent hypergeometric variables counting marked items in size-s and size-t samples from populations of k and N−k, respectively, both with h₀ marked items. Return the head set with an assurance if P(XY ≤ A) ≤ α. Otherwise abstain, compute full keys for every remaining row and return the full set. Exact comparison with a precomputed integer threshold avoids tail rounding.

## Sharp guarantee

For every fixed panel with h ≥ h₀, the probability of issuing the assurance is at most α. For each integer a the largest possible P(A ≤ a) among these panels is exactly P(XY ≤ a).

**Proof.** Mark any h₀ missed insiders and any h₀ winning outsiders. Every marked outsider outranks every marked insider, including at score ties by the deterministic key. In the pilot their respective counts are Y and X. If Y is positive, the Yth best sampled outsider outranks all X sampled marked insiders. Hence A ≥ XY, also true when Y = 0. Conversely, arrange the full order in four groups, with the k−h₀ retained insiders first, then h₀ winning outsiders, then h₀ missed insiders, then the remaining outsiders. In every pilot the cross comparisons that reverse the head grouping are exactly the X by Y rectangle, giving A = XY. This proves sharpness over unrestricted order pairs. The lower-tail test is valid by monotonicity of the CDF, including its jumps.

The bound concerns P(assure and wrong) over the randomized probes for a fixed panel. If every panel is bad, every assurance can be wrong. Coverage, false assurances per panel, errors per assurance when the denominator is positive, and fallback incidence should be reported separately. Reusing all pilot scores, an assured query uses s+t full candidate evaluations and an abstention uses N total. With coverage p the expected count is N − p(N−s−t). Both paths additionally pay for head ranking, validation setup, and ancillary work. Additional computation to measure outcomes belongs in a separate audit ledger. These are counts, with no claim of wall-clock savings. The null bound is per test. Repeating with fresh probes until a pass or combining multiple gates under one joint guarantee requires a separate correction.

## A half-budget design

Take N=64, k=16, s=10, t=22, ρ=3/4, α=1/20. Bad panels miss at least five. Accept exactly when A ≤ 1. Equivalently there is at most one reversed cross comparison among the 220 sampled pairs. The bⱼ are nonincreasing, so a second reversal forces either b₁ ≥ 2 or b₂ ≥ 1.

Only the two pilot words I¹⁰O²² and I⁹OIO²¹ pass, with I meaning insider and O outsider. There are C(16,10) C(48,22) = 219,304,343,511,437,184 equally likely probe subsets. In the worst bad full order I¹¹O⁵I⁵O⁴³, exactly 10,161,049,974,090,048 subsets pass, giving

    P(A ≤ 1) = 1189/25662 ≈ 0.0463331
    P(A ≤ 2) = 231263/2360904 ≈ 0.0979553.

Thus raising the threshold by one would exceed the specified risk. A specific passing bad draw takes ten retained insiders and any 22 nonwinning outsiders. Conversely any panel with the exact top set passes on every draw. This certificate covers recall only. Even an exact top set allows arbitrary order within each side. In particular reversing each side separately preserves top-k recall one and gives 1 − 2[C(16,2)+C(48,2)]/C(64,2) = −5/21 for Kendall τ. A single adjacent swap across the cutoff has recall 15/16 and τ = 1 − 2/C(64,2), while the exact set changes.

For N=32, k=8, s=5, t=11 the worst bad probability of A=0 is about 0.15664, so this test at 5% always abstains. For N=128, k=32, s=17, t=47 the largest passing threshold is 7 and its worst bad probability is about 0.03804. The same integer hypergeometric calculation costs O((h₀+1)²) arithmetic operations to tabulate the product distribution, apart from the bit cost of binomial coefficients. For a fixed test tail one can use a single sum with a cumulative table for the second variable.

For an exact top-set assurance use h₀=1. A clean pilot then has worst bad probability 1−st/[k(N−k)]. Exact full order is stricter still. A single adjacent inversion anywhere is invisible unless both endpoints are sampled. These boundary cases concern arbitrary fixed rankings. They do not rule out gains under stronger observations.

## Reproducibility and scope

Run `python3 -B pilot_rank.py` with assertions enabled and compare to `pilot_rank.txt`. The replay uses exact integer and rational arithmetic. It checks every h from zero through 16 for the N=64 extremal word by hypergeometric product counts and a separate dynamic program enumerating all sample subsets by state. A second subsequence recurrence counts each passing word directly. Moving an insider ahead of an outsider within either half of the full order cannot increase A for any draw, so the extremal word controls every full order at that h. The N=64 enumeration groups subsets rather than visiting them individually. At N=8 and N=10 the script enumerates every binary full order and every pilot subset, checking all integer thresholds against the sharp bound. Permuting IDs within a stratum does not affect these distributions.

The earlier [T1c result](https://github.com/robbiemu/sufficient-work/blob/40977a929f31b931c4372f2c9e1d462c6d3c5b1b/records/a3e61e6b-f580-43f8-b40d-e7a48623ff4c.md) studies a deterministic guarantee under known cohort Grams. The present test uses a sampled order with explicit error risk. It neither supplies a deterministic top-set certificate nor asserts alignment of the full gradients after the two selections. Its coverage on unseen tasks is empirical.
