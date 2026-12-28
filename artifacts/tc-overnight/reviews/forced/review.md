# Independent check of the fixed-support loss

**Verdict.** The [revised argument](../../shared/theory/forced.md) is sound under its stated rowwise assumptions. The [saved report](../../reports/linear.json) reproduces byte for byte. I independently recovered the loss classifications, endpoints, expected frontiers and projection 83 hashes. The geometric conclusions for these data depend on the recorded zero tests, distance differences and response minors. The original weights and activations were unavailable for this review.

OpenAI Codex performed this independent model review on 24 December 2026 using Python 3.11.15. The checkout base was `40977a929f31b931c4372f2c9e1d462c6d3c5b1b`. The [input hashes](inputs.sha256) specify the additional evidence, including `forced.md` at `5ab85f9bb46eb50cce3a393cb1c66ea59f64f418754a44701d7b5ace8f237f63` and `linear.json` at `b668a7982dc9892aa6640705f4ad8c0eac4f516c6b154f69cedd8655f77ef8ad`.

## What forces the extra loss

For a marked row the change in preference is proportional to $A_{i,L}Z_{LR}H_{i,R}^{\top}$. Each sufficient condition in the proof kills that scalar for every allowed rectangle. The archived sign of the squared-distance difference therefore sets the bit, with zero on a tie. Full row rank on the complement lets a single eligible frame realize any prescribed strict margins there, by solving for a different coefficient matrix for each mask. This requires fixed reconstructed words, fixed activation decoding and no bound on shear size. Each loss sums over separate output rows. A fresh shear on each draw permits mixing the two endpoints of a supporting segment for an expected budget.

I checked the [first blocked comparisons](../../shared/shears/obstruction.json) against the [complete list](../../shared/shears/fixed-loss.json) and priced both bits directly from the retained integer tables. Among the 18 blocked projections, **13 first rows** are strictly worse on both products. Projection **66** adds the fourteenth when all rows are considered. Its first blocked row 96 is jointly best, while 354, 745 and 836 are jointly worse. Across all 34 blocked rows, 21 are jointly worse, 12 jointly best and one trades. [Replay output](check.txt) lists every row and bit.

Changing any jointly worse bit improves both losses simultaneously, including on every draw of a mixture. This excludes every free Pareto point on exactly 14 projections. The other four, 27, 90, 111 and 137, retain the whole free frontier. On 17 projections a translation by the joint penalties and toggling the strictly worse bits transfer free optima. I verified all 18 pairs of minima and all expected curves using the exact breakpoints of the row objectives $a+\lambda e$. Each table tick is `gcd` times two raised to `unit`.

**Comparator boundary.** The earlier wording at `b34b1493…` could be read as retaining $ZB=0$ while dropping only the rectangle. The revision specifies all binary masks. To see why this matters, let both products use the exactly decoded columns $127e_2,127(e_1+e_2)$, allowed entry $Z_{23}$, weight row $e_2^\top$ and fixed public words $2e_2^\top,(2e_2-e_1)^\top$. Their weight distances squared are 1 and 2. Their errors on each product in units of $127^2$ are 2 and 1. Every $ZB=0$ kills $e_1$, so removing the rectangle still forces word zero. Only the free menu attains error 1 here. This example uses the general two-word contract. The measured comparator has separate universal-family evidence.

## What the rank records establish

I checked the [linear-family proof](../../shared/theory/linear-rank.md) and the [implementation](../../shared/linear_rank.py). A dependence among comparison functionals forbids at least one of the opposite patterns on its support, even with one-sided ties. In the maximum-rank block argument, anticommutation and the vanishing enlarged minors force the displayed zero blocks. The trace condition makes the map from $(F,H)$ to $F-H^\top$ injective on the projected space. Simultaneous strict triangularization of the $D$ blocks and the trace pairing give the missing codimension for $C$. Thus $g\le r(k-r)$ for one common real linear space with maximum rank $r$.

For the seven [dense successes](../../shared/shears/linear-rank.json), $m=4864$, $k=896$ and the activation rank is at most 64. Rank five permits only 4455 dimensions. Six permits 5340. In position order 39, 47, 53, 54, 88, 89, 145 the recorded response determinants modulo 65521 are 2365, 7880, 8469, 29307, 32452, 37213, 11746. All seven had a forced bit even on the wider rectangle. The dense construction projects into the kernel of the right frame transpose, preserving square zero. Its success establishes minimum rank six under the linear-family contract. It gives no minimum for a single requested pattern or claim that dense support is necessary.

The replay checked pivot sets, dimensions, the positive-power Vandermonde determinants, products of the saved Schur block determinants and the links to source and input hashes. The fixed W4 words with binary16 scales have differences exactly representable in binary64. The residue dot-product bound $8192p^2+p<2^{46}$ fits both signed 64-bit arithmetic and ordinary binary64 integer accumulation. The stored determinants and residue hashes alone cannot reconstruct their matrices.

The original row test passed on 147 of 168. One activation basis repair and two new short frames raised coverage on the original support to 150. Eleven wider and seven dense witnesses complete the universal count on separately chosen supports. All 18 short-support residual checks passed. This preserves the original failures in the [post hoc analysis](../../plans/linear-rank.md). These projections share calibration inputs.

## Projection 83 and a replay limit

The [reduced solver](../../shared/fixed_loss.py) duplicates each held cost and restores the required bits in the witnesses. This is equivalent to fixing those rows in the [additive recurrence](../../shared/solver.md). I repriced all 4,563 retained masks against the original rows and checked the 110 lower-hull vertices. Row 620 holds bit 1. Its alternative saves `added_first` ticks of first loss and spends `added_second` ticks of second loss. Undoing six jointly worse choices and sorting both copies gives 9,126 candidates. Pruning produces 4,565 points and 111 hull vertices. Both historical hashes, including masks, match.

This checks recovery. Completeness of the restricted deterministic curve also uses the recurrence and its recorded completion. For example, take three rows with pairs $(1,0)/(0,2)$, $(5,0)/(0,3)$ and $(2,0)/(0,1)$. Hold the last bit at zero. The restricted Pareto point $(2,7)$ in **second, first** order lies above the lower hull. Upon release, $(1,6)$ dominates it and $(3,3)$ dominates its translated copy $(3,5)$. Omitting it leaves both free hashes and the restricted hull unchanged. The replay includes this regression. No measured optimization was rerun.

## Costs and scope

The two additional runs recorded 19.005 s and 27.473 s of wall time, including setup. Their peaks were 937,816 and 1,041,328 KiB. I reconciled the stage sums and checked the recorded durations against the plan limits. The [fixed-loss run](../../plans/fixed-loss.md) recorded 505,114 reduced search expansions. These files do not establish host scheduling or absolute stop times. These totals exclude prior input capture, loss tables, original searches and earlier rank trials. Constructing a requested numerical shear would also require a solve, application and verification. No speed comparison follows.

The [query tool](../../shared/fixed_query.py) passed 144 additional comparisons across both modes, one tick below the restricted floor, at that floor, halfway along the first hull segment and at a loose budget. There were 36 infeasible, 91 optimal and 17 unresolved replies. The unresolved deterministic interiors returned correct bounds and feasible witnesses. Their optional row rebuild stayed off.

This supports a sharp result for [two fixed clipping recipes](../../shared/theory/shear.md) and factor reuse. The broader [GF criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) requires other rate and transform models. The [C criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) requires comparing a sketch with full calibration including its costs. Both remain open on this evidence.

## Replay from the project root

The default [check](check.py) uses only the Python standard library. The optional `--query` comparison loads the supplied query tool. The final command separately reproduces the archived report.

```sh
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=artifacts/tc-overnight/reviews/forced
(cd "$d" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$d/inputs.sha256"
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
python3.11 -B "$d/check.py" --query
python3.11 -B artifacts/tc-overnight/shared/linear_report.py | cmp artifacts/tc-overnight/reports/linear.json -
```
