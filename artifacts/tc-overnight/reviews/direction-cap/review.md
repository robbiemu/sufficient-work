# Independent review of the direction probe cap

24 December 2026 UTC. Internal mathematical and computational review by a fresh OpenAI Codex agent in the GPT-6 family. The exact variant and thinking setting were unavailable. I used Python 3.11.15 and local evidence.

**Verdict.** I support the [revised result](../../t/theory/direction-cap.md). Both the original and revised [checker](../../t/theory/check_direction_cap.py) reproduced the [saved output](../../t/theory/check_direction_cap.txt). A [separate exact calculation](check.py) bounds both cosines for **every** assignment of the revised example's keys to the IDs with a single exchange. I found no counterexample under the stated information and nonvanishing promises.

At risk 1/20 on each fixed bad panel with 16 insiders and 48 outsiders, the minimum cap for assuring every perfect set almost surely is 62 for either direction target at 0.8. At cap 32 the best uniform coverage is 3/40. These also hold for the conjunction or with a recall requirement up to one. A recall requirement of 12/16 alone has the smaller minimum cap 31.

## Quantifiers and access

The cap counts distinct candidate probes. The full query needed to score them is available outside that cap. Assume positive integer group sizes, integer cap from zero through the population size, risk from zero to one, and direction threshold strictly positive and at most one. The probability is over private draws after the panel is fixed. Worst coverage and risk are infimum and supremum over the indicated panels.

The upper bound concerns a uniform guarantee over the allowed inputs. A single fixed collection of heads, norms and query supports the hard orders. There is no claim that each fixed head is equally hard. For instance, if projected norms exhaust full norms and the head query is nonzero, the full order is known. A rule with additional information about inputs, parameters, pooled gradients or a fixed score alphabet can face a different problem. In the two-ID family with one known occurrence of each of two distinct key values, one probe suffices to determine the order.

With nonzero compared sums, equal selections imply both cosines are one. Any failure thus has a missed insider and a winning outsider. Independent uniform samples of sizes s and t expose this fixed pair with probability st/(kn). Every perfect panel is clean, and thinning clean approvals to the stated coverage proves attainment. A zero cap or a single probe has miss probability one. Full probing has miss probability zero even when the risk budget is zero. This argument uses consistent tie priority and identical partial and reference replies.

The promise about existence matters. Even with a strict order, let the head equal the full space, take the unit query (1/2, √3/2), and use the first coordinate unit vector, its negative and the negative query as candidates. At k = 2 the first two win both orders yet the raw sum vanishes. For the centered target an identical-gradient pool yields undefined directions. Counting undefined cases as failures while requiring coverage on these perfect panels changes the problem.

## Projection and realization

In the construction, the squared residual supplies exactly the remaining unit norm. The visible score is strictly increasing in the coordinate a because δ is positive, while the full dot with the query is τ. The residual lies in two planes orthogonal to both score coordinates. At the unperturbed, zero-key point a nonsingleton group contributes no residual to its group sum. After one exchange the residual has squared norm 2−4δ² for raw sums if the insiders cancel, and for centered sums if both groups cancel. The parallel terms are bounded by √3 kδ for raw and √2 kδ for centered when both groups have size at least two. Substituting δ = ρ/(4k) and 2−4δ² ≥ 7/4 makes both ratios strictly less than ρ.

For a singleton insider the raw dot is δ². If just one group has size one, the centered dots are −n(2δ²+A²)/N² or −k(2δ²+B²)/N² in the note's respective cases. At two singletons the centered sums are nonzero opposites. I checked both targets directly from the candidate Gram matrices for all k and n from one through three at thresholds 1/100, 4/5 and 1. This includes d = kn/N = 1 at two per side, where the exchanged centered sum lies entirely in the residual space.

The reference point with equal keys is used only to evaluate fixed subset sums. Each required strict inequality persists in an open neighborhood by continuity. Finitely many exchanges leave a common box. Strict head order gives a nonempty open subregion and each forbidden projected zero removes a proper hyperplane since 0 < k < N. After choosing one such head, a common interval of free distinct keys remains.

For a fixed table value M and fixed base feature h, the derivative of the logit with respect to (u, θ) is (h+Mθ, Mᵀu). The derivative in M is uθᵀ, zero here. The base features are inputs. For label zero the zero-logit loss derivative is 1/2, so doubling both h and M exactly realizes the specified gradients, including the query. The first three coordinates form a genuine parameter projection. A free read of the hidden table would defeat the access restriction.

## Direct numerical upper bound

Here is a short check of the [Ramsey argument](../../t/theory/minimax.md) using only terminal probabilities. For any ordered list L of distinct queried IDs, let w(L) be the unconditional probability of querying precisely that list and assuring there. Repeated exact probes can be simulated from memory. Each w depends only on the replies listed, and each vector reply is a fixed function of its ID and its own key. There are finitely many lists through the cap, say H including the empty list.

For precision 1/M, color each d-element subset of a countable grid in the common interval by the masses w rounded down in units of 1/M for every length-d list and every assignment of the d levels to the list. Successive infinite Ramsey thinning for the finitely many lengths gives a common grid. Thus for each list and relative order there is a lower bin endpoint L₀ such that all its masses lie between L₀ and L₀ + 1/M. This construction does not see the private draw.

Assign the same N ordered levels from this grid to the perfect and adjacent-crossing bad words, coupled by independent uniform permutations within the two groups. Fix a list with s insiders and t outsiders. Conditional only on their induced order on the perfect word, the occupied ranks are independent uniform subsets in the two strata. The order on the list persists with probability q = 1−st/(kn). On this event the bad-word mass is at least L₀, even if one numerical reply changed. Hence its expectation is at least q times the perfect-word expected mass minus 1/M. Summing over lists gives

$$
  \alpha \ge q_b p - H/M
$$

for uniform perfect coverage p. Let M grow. This avoids treating the numerical history as a fresh random sample. It also avoids any need for continuity of the algorithm. My checker enumerates all 2,194 labeled list and induced-order histories at k = 3 and n = 2 to check the coupling counts. A separate count by inclusion-exclusion verifies the cap transitions for one and five marked ranks per side.

## Exact check of the strict example

The initial note had SHA-256 `18a780abfd8fcc9a8b89aa49b09d49b5d093d65c52da8d0f86ae317b2d255d4f`. Its checker (`e4c47499622ff5b5660d67872fc637c3f5edbd6990f5fc1684599a7b67c7c5ce`) used integer head offsets from 64 to 1. Taking offsets 49 through 52 and 21 through 32 gives four insiders and twelve outsiders with offset sum 520, exactly one quarter of 2,080. Their visible centered projection vanishes. This subset lies outside the tested single exchanges. In the revised checker the offset sum is 2⁶⁴−1, so the total is odd and its quarter cannot be an integer. Every 16-set has nonzero centered visible projection.

The revised checker correctly swaps the specified IDs to the two crossing ranks, encloses the signed square roots, and handles negative dots by returning a valid upper bound of zero. The maximum of the endpoint products bounds each dot term, and the minimum squared coordinate on each interval bounds each squared norm from below. For positive integral r,s the reported integer 1 + ⌊√⌊(r−1)/s⌋⌋ is the ceiling of √(r/s).

For an independent bound put h = 1/(160 · 10¹³), δ = 1/80. Every revised perturbation of a and every key have magnitude at most h. The first hidden coordinate changes by at most 2h. Its squared contribution together with that of a changes by at most (6δ + 5h)h < h. Both residual lengths exceed 1/2, so their sum exceeds one and the difference of their squares bounds their absolute difference in magnitude by h. Each row changes in norm distance by less than 4h. A sum with coefficients 1−f on the selected rows and −f elsewhere changes by at most E = 4h[k(1−f)+nf], using f = 0 or 1/4.

At zero perturbation put x = (k−Nf)δ and y = k(1−f)δ. The two squared norms and their dot for any one exchange are

$$
 x^2 + 2y^2,\quad x^2+2(y-\delta)^2+2-4\delta^2,\quad x^2+2y(y-\delta).
$$

The starting norms are below two. Each of the three quantities therefore changes by at most E(4+E). Squaring with these rational margins places every resulting raw cosine strictly between 0.228558 and 0.228559 and every centered cosine strictly between 0.136239 and 0.136240. The margins work uniformly over the whole key interval. They do not require enumerating orders.

## Scope and reproduction

The [local LESSER framing](../../../../catalog/investigation.json), [earlier comparison to the paper](../rank/review.md) and [frozen plan](../../plans/training.md) distinguish this diagnostic, applied after head ranking and before committing to a selection, from a task-bank prediction. Centering here uses equal example weights, the entire selected batch and an exact finite-pool mean. The plan counts undefined outcomes as misses. The oracle proves no coverage frequency on the frozen checkpoint, runtime saving, training accuracy or trajectory preservation. The [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for deterministic individual cutoff decisions and exact handling of ambiguity. [T1c](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md) asks about a specified top set at a fixed checkpoint. This assurance result settles neither criterion. I did no external literature check or model measurement.

From `artifacts/tc-overnight`, run these checks serially. [Input and review pins](SHA256SUMS) identify the revised files. The independent script uses only the standard library with assertions enabled.

```sh
set -eo pipefail
shasum -a 256 -c reviews/direction-cap/SHA256SUMS
python3.11 -B t/theory/check_direction_cap.py | diff -u t/theory/check_direction_cap.txt -
python3.11 -B reviews/direction-cap/check.py | diff -u reviews/direction-cap/check.txt -
```
