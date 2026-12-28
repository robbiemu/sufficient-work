# Two secondary selection tests

Fixed before the withheld audit and final subjects, after inspecting two development panels (abstract_algebra and anatomy). Leave all primary endpoints, subjects, orders, draws, timings and limits in [the original plan](training.md) unchanged. Analyze each rule separately, with no switching to the best result. The rules below have no simultaneous risk claim.

## Two more single-task Kendall gates

Use the same definition and goal $\tau\ge1/2$ on the original 64 candidates.

* Before computing a provisional ranking use only the first 32 IDs in each saved priority permutation. Count discordances between the two restricted rankings. Assure if there are at most 48. The [convex hinge argument](../t/theory/pilot_kendall.md) on a uniform 32-subset gives a per-bad-panel pass bound of $1185067062696872321/(13\binom{64}{32})<0.05$ at radius 61. I explored radii through 95 using the combinatorics alone.
* Separately reuse the 10+22 pilot and test $646X+905Y+764Z\le26000$ as in the same note, after provisional head scoring and before releasing a selection. This has its own 0.05 bound.

Always charge full query, measured head work, probes, sampling, checks and fallback. The uniform gate can use head scores returned by the full scorer on the pilot and score only remaining heads on acceptance. On fallback it can complete the full reference directly. Apply that same optimization to the original 16-pair gate. Include partial batch padding and check the decisions on regrouped inputs. For the prospective paired timing subset use the first eight audit tasks, in order.

## Length balancing between two minibatches

This separate workload is a deterministic test of mixture selection. A data scheduler can vary the fraction of a short and a long batch while reusing the same examples. The weights are the candidates. Rank and direction here are about the gradient of the weighted loss. They do not measure the order of 64 unrelated examples.

Use all 57 subjects in development, audit and final order. Retain each original query. Sort each 64-example pool in increasing order by original token length before truncation, then candidate position. Let $A,B$ be the average losses over the first four and last four examples respectively. Use all 65 losses $(1-t)A+tB$ at $t=j/64$ for $j=0,\ldots,64$. Break ties in favor of smaller $j$. Pick 16. The primary precheck certifies the same complete weak order of query cosines on the **whole interval** of mixture weights, including ties. Also measure exact order on the 65-point grid, top-16 recall, Kendall and centered direction as in the primary plan, centering over the 65 mixtures. Separately check whether the two selected means of $t$ are on the same strict side of $1/2$ before computing either update. An absent direction or degenerate geometry must be identified, never silently counted as success.

Use the two endpoint batches and query, **nine** fresh full examples per task, within the allowance for additional examples. Form both Gram matrices and read their rounded entries as exact dyadics for the algebraic tests, checking positive definiteness of the endpoint block, positivity of the query norm and validity of the Gram matrix. Distinguish the finite numerical model from exact real backpropagation. Include the cost of those full probes even on a pass and charge for the full decision on failure. Compare against direct full scoring using the same endpoint Gram reduction. Reuse of common arithmetic is available to both. No runtime claim from comparing only with 65 separate backward passes.
