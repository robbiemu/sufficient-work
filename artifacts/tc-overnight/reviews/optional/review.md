# Independent check of optional Kendall assurance and selection reuse

**Verdict.** Both conditional mathematical claims hold for the specified score conventions. This review covers the proofs, source and synthetic checks listed in [inputs.sha256](inputs.sha256) against base `40977a9`. The final [optional replay](../../t/any_radius.py) starts with digest `17321c3d`. No measured panels, random draws or recorded times entered the review.

## One risk bound across all probe counts and nested requests

The [optional argument](../../t/theory/optional-radius.md) requires one uniform permutation independent of the 64 candidates, all their total orders and the chosen chain. A prefix must reproduce the restriction of each full order, including ID ties. Assign each family its set of inversion graphs. These images form a finite chain even for uncountably many requests. If any family is bad, pick a graph with at least 505 edges in the smallest bad image. It belongs to every bad image. Passing any bad family requires passing this one fixed graph.

Condition on the unordered prefix of size $m$ and its whole future. Each pair there has probability $\binom b2/\binom m2$ of inclusion in the $b$-prefix. Jensen gives the stated lower bound on the conditional hinge expectation. The event that $m$ is its last crossing depends only on these conditioning sets. The events are disjoint, so summing the conditional expectations on them charges the original hinge mean at most once per branch. This handles arbitrary stopping and even retrospective choice of a successful size.

In the [shift proof](../../t/theory/pilot_kendall.md), moving neighbors to the smaller ID preserves the paired sample counts' sum and increases their spread weakly. Convexity gives the needed inequality. Shifts terminate by decreasing endpoint sum, leaving an isolated or universal vertex. An independent tabulation indexed by omitted IDs recovered both hinge sums. Combining the two bounds gives

$$
\frac{2855713843004548856569}{57114342227189481522288}<\frac1{20}.
$$

The remaining branch is deterministic. At 60 probes the 246 unseen pairs can all disagree. In head order $0,\dots,63$, start the other order with $63,62,\dots,56,x$, then list the remaining IDs increasingly. Probe IDs increasingly. At $x=28$ the prefix has 258 disagreements and the full order has 504. At $x=29$ both counts rise by one. The latter order already passed at size 32 on this particular permutation. This illustrates the distinction between the per-task risk over random permutations and the error conditional on an observed pass. Choosing among unrelated families, redrawing until success and pooling tasks require separate analyses.

## Uniform membership and direction

The [selection argument](../../t/theory/selection-cell.md) is sharp for preserving both center sets over a scaled simplex with valid norms. A selected item must outrank each outsider. Each gap's minimum occurs at a vertex. A zero gap is admissible exactly for the lower ID. Thus intersection takes the earliest endpoint, open if any active comparison there loses priority. This includes a closed singleton at zero. Any excluded endpoint has a failing pair at a vertex. Beyond an included limiting root below one the gap becomes strictly negative on that ray. Other requests outside the scaled simplex can still preserve the sets.

The minimum-support proof for the symmetrized Gram also works with indefinite or singular matrices. A singular stationary system gives a nonzero tangent motion at constant objective, reaching a smaller face. Thus a minimum occurs among the tested nonsingular supports. The full simplex check matters. For references $e_1,-e_1,e_2,e_2$, every center-to-vertex ray has positive norm throughout, while the midpoint of the first two references has zero norm. Requiring positivity everywhere can withhold a valid smaller neighborhood. The exact membership claim assumes the norm precondition already holds.

Both endpoint tables use a single binary64 normalization then exact dyadic arithmetic. With coefficients $(1/4,2^{-57},-1/4,0)$ against a lower-ID zero row, the exact center gap is positive. Left-to-right binary64 addition loses it. Keep this scoring convention and compare both center sets against the paid audit. With fixed candidate gradients, population mean and within-set weights, the same sets preserve overlap and the audited centered update cosine. An undefined cosine gives no direction approval. Moving the checkpoint, changing reduction conventions or recomputing under a different scoring rule requires a new check. The common radius can be conservative for agreement itself.

## Replay and accounting limits

- The [optional plan](../../plans/optional-radius.md) charges all reached sweeps, four full queries and the remaining head rows on approval. Failure reuses 60 full probes and adds four. Sorting at most two events per pair per ray gives the stated arithmetic bound. Bit lengths, acquisitions and validation remain separate charges. The implementation holds the offline bank in memory. The decision arithmetic uses only disclosed IDs and the query Grams. Candidate validity is a premise for all orders. Malformed columns abort the replay.
- The initial timing format lacked a decision digest. The revised receipt checks the decision payload, code, permutation, plan and source hashes. A synthetic replay rejected a changed digest. The size-32 decision equals the earlier test conjoined with the new full-ray validity guard. Before reporting measurements, replay the saved receipt and check actual sources and acquisition costs. This review establishes no real timing, coverage or independence of recorded draws.
- The [selection plan](../../plans/selection-cell.md) pays for both audits. For 16 of 64 and four references, setup scans 1,536 pairs and solves up to 30 small systems across both modes. Direct fallback counts cover 64 cached full scores per refusal. Fresh head agreement or full-space update auditing can require further work. The full-only cache has a weakly larger radius. The packet counts exclude masks unless added separately, audit identity, gradients and fallback data. The common framing also charges two target flags that a dedicated full-only cache could omit. Verify actual center metrics independently via [four_report.py](../../t/four_report.py) before transferring them.

The results inform [T1c](../../../../records/7176d152-6714-4b3a-91ec-f008325c9add.md) when the two center memberships agree and all endpoint scores have already been acquired. They leave open [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)'s deterministic individual cutoff savings and [T1c1](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)'s partial-gradient bounds. A next question is how cheaply one can certify a smaller simplex when the full-simplex norm check fails.

## Reproduction

Run from the project root with assertions enabled. Python 3.11.15 matched the [saved replay](check.txt) and supplied constants transcript. The supplied tests passed 841 sweeps, 1,344 bank and cutoff cases, and six norm checks. The [independent probe](check.py) uses synthetic fixtures for the receipt and policy paths.

```sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
bundle=artifacts/tc-overnight/reviews/optional
source_dir=artifacts/tc-overnight/t
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$bundle/inputs.sha256"
python3.11 -B "$bundle/check.py" | diff -u "$bundle/check.txt" -
python3.11 -B "$source_dir/theory/optional_bound.py" | diff -u "$source_dir/theory/optional_bound.txt" -
python3.11 -B "$source_dir/test_any_radius.py"
python3.11 -B "$source_dir/test_selection_cell.py"
```
