# Correction to the row replay

Use [observed.py](observed.py) for the policy in [After revealing every changed gradient](common.md) and the horizon counts in [the ordering result](order-law.md). The original checks are retained for reproduction. Two details of those programs need clarification.

1. **Scale.** The [first loader](common.py) converted a dyadic table to integers using the largest denominator in the entire Gram. The policy itself requested entries only among returned candidates, plus the original 330 observations. But that choice of units can reveal information from unseen dots through square-root rounding. In 17 of 22 panels with remaining requests the full table needed a finer grid than the initial paid entries. On the [preserved example](../reviews/common-replay/boundaries.py) two hidden residuals have squared norm 15 each. Changing just their mutual dot from zero to $1/4$ changes the original scale from 1 to 4. The verdict is forced failure in both cases. At the coarser scale the numerical test first abstains and buys an additional row. Do not use that full-table conversion in a prospective implementation.
2. **Resource cap.** The [initial search](annulus.py) checked its budget only after some pruning and early exits. At a limit of two it can visit a third cell. It can also abstain on a strict failure even though there is no equality. For example with orthogonal visible units, zero known hidden offsets and squared radius exactly 3, the cosine is always $3/4$. The initial Bernstein test remains inconclusive. Abstention and an extra observation are safe. Treating that outcome as a negative certificate would be unsound.

## Protocol used for the counts

Use a **public** multiplier $2^{64}$, fixed before requesting any entry, and require exact values on that grid. Off-grid readings cause an error. The new reader requires previously validated compatible observations, the public masks, and the [verified constant verdicts](rank.md) or [precomputed cutoffs](switch.md) as applicable. The precomputations use the entry boxes. The policy is never given the true label or unobserved dots. A probe receives only dots between this candidate and previously returned candidates. Each panel reads the 330 entries once. Repeated query columns are removed after their equality is checked on every row. The remaining query Gram must be positive definite. The one panel with a repeated query, `moral_scenarios`, uses only constant verdicts. No repeated candidate is assumed known.

The new search counts every visited cell, with a hard cap of 512 per scalar search and a depth limit of 48. A singleton squared radius with zero known hidden offsets, or no remaining uncertainty, is decided by the signed squared inequality directly, including equality. Other unresolved states buy another row. At the last positive length the answer is explicit. Nonzero visible updates are required at this stage.

All 2,040 verdicts, 648 ordered acquisition chains, 22,572 prefix outcomes, orders, stop indices and horizon counts agree with the prior evidence. The [transcript](observed.txt) records 88,638 scalar searches with at most 31 visits per search. Three fixed cases used explicit comparison. There were 406,234 cell visits. The earlier [fixed-grid replay](fixed-access.txt) retaining the old search used 406,299. The archived costs and geometric conclusions survive both changes.

| Stage where the test stops | Requests | Gradient returns | Pairwise dots in this replay |
|---|---:|---:|---:|
| Constant tests | 798 | 0 | 0 |
| Switch norm | 594 | 4,070 | 13,215 |
| After testing common rows, including prefix zero | 648 | 28,970 | 664,989 |
| Total | 2,040 | 33,040 | 678,204 |

The last column charges all $\binom r2$ pairwise contractions for each request returning $r$ vectors. This is how the simulated reader constructs its moments. Cheaper implementations can use running sums. The 8,580 original readings, prior proofs and verification, query setup, and any execution of updates are separate. This counts the information actually used, without a runtime claim.

Run `python3.11 -B artifacts/tc-followup/information/observed.py` and compare with the [transcript](observed.txt). The [first independent replay](../reviews/common-replay/review.md) recovered the prefix decisions with another geometric test and caught the original scale and cap issues. The [order audit](../reviews/order-law/review.md) uses rational projections and separate two-sided length bounds.
