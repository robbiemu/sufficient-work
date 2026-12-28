# Independent replay of Kendall pilots on the validation simplex

**Reproduced on the 26 scheduled subjects.** With optional stopping, 23 subjects pass at the center, 11 at radius 1/4 and none at radius 1. Stopping at 32 gives 15, one and none. Every approval in both policies also passed a complete 64-ID check. At radius 1 the observed error fraction among approvals is undefined.

This review covers the [retrospective plan](../../plans/simplex-pilot.md), [implementation](../../t/simplex_pilot.py) and [report](../../reports/simplex.json) pinned by [inputs.sha256](inputs.sha256) on base `40977a9`. The [independent replay](check.py) uses the Python standard library. It reconstructs every reported field from the stored panels, four-query files and permutations. For earlier results it takes the [optional inequality](../optional/review.md) and [four-ray maxima and intervals](../paths/review.md) under their stated assumptions. Both earlier review manifests and input lists verified.

## Why the certificate works

For each prefix, take only its candidate IDs. Divide entries 1 through 4 in each dot row by the binary64 square root of its positive squared norm and keep each quotient as an exact dyadic. The singleton control in entry 0 is excluded. Clearing denominators multiplies every key in a mode by a common positive constant. The scale may change with the prefix. Each comparison still agrees with its restriction from the full bank. [The scorer](../../t/four_profile.py) gathers the requested IDs and [the conversion](../../t/theory/query_sweep.py) uses only their entries. The offline program reads and hashes entire files and computes every prefix. Its decision arithmetic needs only those prefix keys and the query Grams. A live implementation would also need valid orders and stable scoring for unprobed rows.

Both query quadratic forms must be positive on the whole simplex. The replay checked all principal minors of each symmetrized Gram $G$ exactly. For each of the 52 matrices, a probability vector $x$ from a nonsingular support satisfies $Gx\ge c\mathbf1$ with equality on the support and $c>0$ equal to the recorded minimum. For any probability vector $y$, the expansion of $y^TGy$ about $x$ has nonnegative linear and quadratic increments. This includes both singular [moral_scenarios](../../t/four/four-14.json) matrices.

At a vertex, the larger ID in a pair wins only on a strictly higher affine score. If all eight decisions across four vertices and two modes agree, both modes give that decision on the closed tetrahedron. Convex averaging preserves both weak nonpositivity and strict positivity. Count every other pair as a possible disagreement. The replay compares scores pairwise and counts pairs whose decisions vary among the eight, independently of the production sort and bit layout. A changing comparison shared by identical modes can inflate this bound. A tie at a single vertex can also be the only violation. The [checks](check.txt) exercise both cases.

The scaled simplex consists exactly of probability vectors with every coordinate at least $(1-r)/4$. Replacing opposite ends of a longest edge by its midpoint in the two children covers the parent, splitting by the relative barycentric masses on those ends. Equal longest edges use the first index pair in lexicographic order. Denominator $2^{40}$ permits 36 exact halvings from the initial sixteenths. A pass covers every leaf. A violation names a vertex, also recounted by direct sorting. Exhausting 2,047 visits with work pending or needing a split at depth 36 leaves the test unknown. Across 702 tests the replay matched 83,170 splits, 82,406 certified leaves, 418 witnessed violations and three depth stops. Another 65 tests exhausted the visit allowance. A maximum over sampled vertices alone gives only a lower bound.

## Scope of the sampling bound

With increasing original ID resolving ties, Kendall $\tau\ge1/2$ means at most 504 of 2,016 pairs disagree. At sizes 32 through 60 by fours the [optional thresholds](../../t/theory/optional-radius.md) are 48, 60, 75, 91, 109, 128, 183 and 258. For the last threshold even 246 additional disagreements are safe. Unknowns never approve.

For fixed candidate orders at every weight and one independent uniform permutation per subject, the simplex family is a fixed nested chain. The smallest bad set of inversion graphs contains a bad graph common to all bad members. A false certified approval at any size requires that graph to pass at that size. The reviewed inequality therefore gives probability below 1/20 of any false assurance on this subject across the chain. This is a sampling-design statement for the specified rule. The [saved draws](../../plans/query-draws.json) verify as permutations and match the expected digests. Their independence cannot be inferred from these files. This retrospective comparison confers no joint guarantee with the ray policies, across subjects or conditional on approval.

## What the capped audit settles

| Radius | Full passes | Witnessed failures | Unknown | Failures with stored ray witnesses added | Still unresolved |
|---|---:|---:|---:|---:|---:|
| 0 | 26 | 0 | 0 | 0 | 0 |
| 1/4 | 22 | 1 | 3 | 2 | 2 |
| 1 | 4 | 2 | 20 | 4 | 18 |

The [reported](../../reports/simplex.json) `truth` field counts capped full audits. The last two columns separately use [prior ray witnesses](../../reports/paths.json), re-evaluated directly at their exact weights. A ray is inside the corresponding simplex. The capped search leaves computer_security unknown at both positive radii despite 610 inversions on a ray. At radius 1 high_school_government_and_politics has a similar witness with 580. These additional witnesses leave all pilot decisions unchanged.

Conversely, moral_scenarios has four-ray maximum 304 and reaches **525** at $(7,37,34,50)/128$, giving $\tau=23/48$. The [synthetic case](../../t/test_simplex_pilot.py) explains the mechanism. For two groups of 32 IDs the differences between groups in the two modes have coefficients $(-1,1,2,2)$ and $(-1,3,1,1)$. Both start at one and coincide along the first ray. Both stay positive on the other three rays. At $(5,3,0,0)/8$ their signs differ, reversing all 1,024 cross pairs.

Compared with the [optional ray intervals](../../reports/radius.json), six quarter-radius approvals and ten unrestricted approvals disappear. Every lost subject has a ray-passing prefix on which the simplex test ran out of proof budget. Among these subjects, five and eight respectively have only unknowns at their ray-passing prefixes. The rest have both unknowns and witnessed violations. The data leave open how many approvals a tighter proof could recover.

## Costs and limits

Each policy charges 104 full query examples. A full probe includes its head key. A refusal reuses all probes and completes the 64 full candidates. Direct scoring uses 1,664 full candidates and the same queries. The audit rows below additionally check head agreement over the entire family. That proof expense is separate from direct full scoring.

| Radius | Rule | Pass / refuse | Full / head only | Coefficient row pairs | Cells visited | Vertex order pairs |
|---|---|---:|---:|---:|---:|---:|
| 0 | Fixed | 15 / 11 | 1,184 / 480 | 832 | 26 | 26 |
| 0 | Optional | 23 / 3 | 1,084 / 580 | 3,636 | 86 | 86 |
| 0 | Audit | — | 1,664 / 0 | 1,664 | 26 | 26 |
| 1/4 | Fixed | 1 / 25 | 1,632 / 32 | 832 | 4,321 | 976 |
| 1/4 | Optional | 11 / 15 | 1,556 / 108 | 8,716 | 74,685 | 15,612 |
| 1/4 | Audit | — | 1,664 / 0 | 1,664 | 12,430 | 2,574 |
| 1 | Fixed | 0 / 26 | 1,664 / 0 | 832 | 34 | 64 |
| 1 | Optional | 0 / 26 | 1,664 / 0 | 9,568 | 29,339 | 6,352 |
| 1 | Audit | — | 1,664 / 0 | 1,664 | 46,467 | 8,807 |

Each reached prefix pays for rebuilding both modes. A row pair checks two candidate norms and normalizes eight coefficients. Whole-simplex norm setup checks 15 supports per mode per subject, 780 small systems. The diagnostic run shares the 11,232 row pairs across radii, compared with 33,696 if built separately. Across all prefixes and audits it visits 165,997 cells and evaluates 34,400 pairs of orders. Each evaluation sorts the two sets of keys and constructs their comparison masks. The cached vertices are local to each test.

The supplied program reproduced the JSON byte for byte in 1.718 seconds of elapsed time on this local replay. The report contains no clock for the original run. The [primary and supplementary acquisitions](../../plans/reuse.md), including the separate singleton control, remain [shared dependencies](../paths/review.md#cost-and-scope). The review timed no live partial scoring. A direct method can reuse an existing full table too.

For the ranking diagnostic in [LESSER §6 as framed here](../../plans/training.md), this gives a conditional preselection test at one checkpoint. Exact top sets, update directions, future checkpoints and training outcomes remain outside the guarantee. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md) asks for deterministic individual cutoff decisions. Even identical orders can put every score on opposite sides of zero. For $0<a_i<1$, take candidates $(a_i,\sqrt{1-a_i^2},-2)$ and query $(1,0,2)$. The first two coordinates give cosine $a_i$ and the full cosine is $(a_i-4)/5$. The two rankings coincide while every strict zero-cutoff decision changes.

## Reproduction

Run from the project root with assertions enabled. Python 3.11.15 produced [check.txt](check.txt). The supplied test also passed 5,400 comparisons against cell bounds.

```sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
bundle=artifacts/tc-overnight/reviews/simplex
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$bundle/inputs.sha256"
python3.11 -B "$bundle/check.py" | diff -u "$bundle/check.txt" -
(
  cd artifacts/tc-overnight
  python3.11 -B t/test_simplex_pilot.py
  python3.11 -B t/simplex_pilot.py | cmp reports/simplex.json -
)
```
