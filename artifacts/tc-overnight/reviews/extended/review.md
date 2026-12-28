# Independent replay of the simplex extension

**The saved decisions reproduce.** This review of [the initial report](../../reports/simplex.json), [the extension](../../reports/extended.json) and [the later witness audit](../../reports/boundary.json) is tied to [80 input hashes](inputs.sha256). These are retrospective calculations on the same 26 subjects and draws. Each issued assurance had a passing 64-ID validation at the same radius. There were zero wrong and zero unverified issuances.

| Radius | Fixed 32 issued | Initial optional issued | Extended optional issued | Extended full / head-only candidates | Extended validation pass / fail / unresolved |
|---|---:|---:|---:|---:|---:|
| Center | 15 | 23 | 23 | 1,084 / 580 | 26 / 0 / 0 |
| Quarter | 1 | 11 | 16 | 1,492 / 172 | 24 / 2 / 0 |
| Whole simplex | 0 | 0 | 3 | 1,652 / 12 | 16 / 8 / 2 |

Every column of decisions uses 26 attempts per radius. Fixed 32, extended optional and direct full use the same four full queries per subject, 104 in total. The direct comparator uses 1,664 full candidates. The simulation reuses full probes on fallback and includes head information in every full probe. Full validation is a separate cost. The three whole-simplex successes, `formal_logic`, `college_computer_science` and `clinical_knowledge`, all stop at 60. Each certified upper bound is 258, leaving at most 2,016 − 1,770 = 246 additional discordances. Their guarantee is deterministic even without the sampling bound.

## What was checked

[check.py](check.py) uses Python 3.11.15 and the standard library without importing the production implementation. It checks joins, permutation contents, plan and source links, positive norms and all 52 center orders. Scores use one binary64 division by the square root of the saved squared candidate norm per query column, followed by exact integer arithmetic. Each table uses only the prefix IDs in increasing original ID order. Both the [driver](../../t/extend_simplex.py) and replay read full files for offline bookkeeping. No score outside a prefix enters its decision. Full-file hashes and 64-ID labels would be unavailable as prospective screening inputs.

All 52 symmetrized query Grams have nonnegative principal minors. The checker recovers each recorded positive minimum via an exact simplex point whose gradient is constant on its support and no smaller elsewhere. The two `moral_scenarios` Grams are singular because their first two rows coincide. Positive definiteness would be too restrictive.

For each pair the lower ID wins on a closed affine half-space. When all eight bits across two modes and four vertices coincide, the pair agrees everywhere by convexity, including ties. Counting every other pair yields an upper bound. The two children of an edge bisection cover their parent. The checker requires complete coverage for approval and directly recounts the explicit mixtures for violations. It checked all 702 [initial tests](../../plans/simplex-pilot.md) with caps 2,047 cells and depth 36. Exactly 65 cell stops and three depth stops received [the extension](../../plans/simplex-extension.md).

* Closed ray sweeps found 14 violations. The 165-point grids found another 18. The checker counts isolated ties and open intervals separately.
* All 36 ranked bisection traces matched their hashes, including edge selection, longest-edge tie break, first index pair, midpoint, counts and stopping reason. There were 27 approvals, five violations and four depth stops. No trace reached 262,143 cells. The depth cap was 44.
* In [the C++ code](../../t/rank_simplex.cpp), accepted coefficients have magnitude below 2^76, with 72 bits observed at most. Nonnegative weights sum to 2^48. Every partial dot product has magnitude below 2^124 and every squared edge length is at most 2^98, safe for signed 128-bit arithmetic. ID shifts range from 0 to 63. Starting coordinates are multiples of 2^44, enough for all midpoint divisions.
* The [saved controls](../../t/test_extend_simplex.py) reproduced the isolated tie and all 50 toy cases by aggregate status. In the two-block example the four rays have zero discordances. At weights (6,2,0,0)/8 the first block scores −1/2 on the head and ties at zero on the full score. Smaller IDs win the tie. All 32 × 32 cross pairs disagree.

All fixed, optional and audit summaries matched, including the work of earlier unsuccessful prefixes. The full extension bank adds 3,856 row pairs, 272 ray sweeps with 228,254 pair roots, 8,910 grid points and 117,878 split vertex evaluations in 235,350 cells. The [driver](../../t/extend_simplex.py) also rechecks 68 ray, 54 grid and 36 split witnesses. Include the initial 165,997 visits and 34,400 vertex order pairs, guard, permutation, acquisition and validation costs. [Replay output](check.txt) separates optional charges by radius. These counts do not measure live speed. I did not compile C++, reacquire data or verify the original one-CPU and 180-second limits from external logs.

## The four depth stops

The separate [boundary plan](../../plans/simplex-boundary.md) and [implementation](../../t/simplex_boundary.py) leave all prior statuses and costs intact. The replay reconstructed 63 segments and 23,441 pair roots. All three explicit rational weights were feasible and gave the reported counts.

| Subject | Radius | IDs | Limit | Segment result |
|---|---|---:|---:|---|
| college_chemistry | Quarter | 60 | 258 | 268 |
| high_school_macroeconomics | Whole | 64 | 504 | 507 |
| high_school_world_history | Whole | 64 | 504 | 505 |
| international_law | Quarter | 56 | 183 | Unresolved after 58 segments |

Thus the later evidence gives 16 good and 10 bad whole-simplex panels. The capped policy still reports 16, 8 and 2. Read the audit's `truth` for unresolved panels. Its `unknown` summary field counts issued assurances awaiting validation. The quarter result interprets a second incomplete test as a charged abstention at that prefix, consistent with the first-pass schedule. In particular `international_law` proceeds from 56 to a certified pass at 60. Ending the subject at 56 would lose that approval.

## Scope

Under the [optional proof](../../t/theory/optional-radius.md), fix the 64 candidates, score maps and nested families independently of one uniform permutation. A bad graph from the first bad radius is included at every larger radius. Any false approval implies a crossing for that graph. Using the stored hinge sums as premises, the replay verifies the two-term bound is below 1/20. It checks the draw files and sampler source, without establishing random independence from a realized permutation. The bound is per subject over the draw. It gives no posterior error rate among approvals or joint claim across subjects and other diagnostics.

This addresses the ranking part of LESSER §6 as framed by [T](../../../../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md) for the saved score contract. Kendall agreement leaves individual cutoff decisions, exact selections, update direction and training quality open. [T's deterministic cutoff criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) remains unsettled by this diagnostic.

## Reproduction

From the project root, with the review installed at the path below, run

```sh
d=artifacts/tc-overnight/reviews/extended
(cd "$d" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$d/inputs.sha256"
OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
```

Expect all hashes to match and an empty diff.
