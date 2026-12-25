# Certifying a centered update before choosing the full set

A rank guarantee alone cannot license a direction. There are two constructive ways to use more information. A model can expose bounded side features before any full candidate evaluation. Alternatively a prior validation request can have paid for an update comparison that can be transferred to a new request. Only the second approach here uses the stored language-model panels. For a measured prospective task-bank diagnostic see the [original selection study](selection.md).

## When unseen gradient lengths have a structural bound

Split each candidate gradient into a visible readout $H_i$ and body $b_i$, and the query into $(q,v)$. Check disjoint coordinates, nonzero visible norms, the query body length or an upper bound, and $L_i\le\|b_i\|\le U_i$ before relying on this test. A zero-initialized adapter attached to norm-limited record features is one setting where the limit can be known from construction. Buying the bounds by backpropagating every candidate would remove the intended saving. In particular no such bounds were established for Qwen.

For each possible full selection, the [exchange calculation](../t/theory/direction-general.md) bounds the body difference between the two centered updates under the actual winning score constraints. A quartic inequality then suffices. Its converse needs the separately stated freedom to move the common center. The [shell calculation](../t/theory/direction-shells.md) gives a stronger **necessary and sufficient** test over independent shells without that extra freedom. Independence here means that all allowed tuples are possible at a common fixed query. With further restrictions the safe direction remains sufficient. [First proof review](../reviews/direction-general/review.md) · [Shell review](../reviews/shells/review.md)

To see what makes the latter finite, choose a proposed full top set, its threshold and last winning ID. A positive common slack on the sides needing a strict comparison enforces the priority rule. A row enters the score only through its axial projection on the query body and its perpendicular length. Group rows by membership in the two sets. For perpendicular lengths $w_i$ in a group the possible length of the sum ranges from $\max(0,2\max w_i-\sum w_i)$ to $\sum w_i$ in a plane. A reduction in the proof shows three body coordinates suffice to witness any failure in dimension at least three. Test zero updates, wrong sign and squared cosine separately. Low dimensions have their own tests. General enumeration can still be expensive. Repeated types give a polynomial procedure at fixed type count and fixed affine head dimension.

**Example.** In the [binary adapter](../t/theory/direction-general.md#a-sharp-family-with-no-candidate-side-reads) with 64 records, groups of sizes 16, 16 and 32 have visible gradients proportional to $(1,0,3),(1,0,-3),(1,-24,0)$ and hidden lengths at most $1,10,2$ in the same units. The validation head is $(3,1,1/18)$ with hidden length $1/3$. The readout chooses the first group. Every one of the $\binom{32}{16}=601,080,390$ selections from the first two groups is possible, including a disjoint one. The infimum centered cosine is $1627/1973>0.82$. The proof needs the visible scan, the promised limits, validation information and two scalar endpoint checks. No candidate side feature is read. On one panel exact selection needs all 32 relevant side reads, because changing any skipped one can change the winners. The two tasks return different information. This result is compatible with the [62-probe worst case](../t/theory/direction-cap.md) without these structural checks.

## Transferring a comparison after membership changes

Start from two paid, centered full updates $a,b$, their inner products, and row lengths. A candidate entering or leaving a top 16 changes its update by plus or minus that gradient divided by 16. The population mean cancels. Bound each change by a ball, using the **same vector** for the same row on both sides. Drop other correlations with the rankings, the anchors and the other rows. Split changes into first only, second only, common and opposite. Each group fills the ball of summed radii. A common change may cancel in the difference.

The [exact angle theorem](../t/theory/edit-angles.md) applies to this enlarged model. If either total radius reaches its anchor length, a zero output is possible. Otherwise check the initial angle and one scalar support direction ranging over $[0,1]$. The worst opening occurs in a plane. The maximal sum of signed displacement angles is attained on the boundary parameterized in the theorem. In particular one must keep negative displacements. The [proof review](../reviews/edit-proof/review.md) checks this reduction, including opposite, degenerate and boundary configurations.

Take identical unit anchors. A common edit of radius 0.9 leaves identical nonzero updates. An opposite edit of radius $r<1$ has worst cosine $(1-r^2)/(1+r^2)$, achieved perpendicularly. At $r=1/3$ this is exactly 0.80. At $17/50$ the promise fails. A rounded sufficient test can abstain even at the exact equality.

## What the four-ray replay actually supports

[First plan](../plans/direction-transfer.md) · [Second plan](../plans/edit-angles.md) · [Initial results](direction-transfer.json) · [Angle results](edit-angles.json) · [Independent recomputation](../reviews/edit-data/review.md)

These are retrospective tests on the [four rays](paths.md). The numerical promises are hypothetical. Allow relative uncertainty $1/1024$ in each squared anchor length, additive uncertainty $1/1024$ times their mean in the cross term, and an extra $1/1024$ relative in each row squared length. Require a nonempty anchor class. These allowances have **no verified kernel envelope**. An outward test can license a pair or abstain. The exact theorem for balls does not make this implementation complete.

| Closed radius on all four rays | Unchanged and passing at center | Conditional including edits |
|---|---:|---:|
| 0 or 1/4096 | 25 | 25 |
| 1/1024 | 21 | 25 |
| 1/256 | 19 | 24 |
| 1/64 | 12 | 21 |
| 1/16 | 4 | 12 |
| 1/4 | 0 | 2 |
| 1 | 0 | 0 |

Of 2,040 distinct subject and selection pairs, 2,014 differed from their centers. The first screens licensed 161 changed pairs. The angle check added 14. All 14 involved movement on both sides with common edits. Two continuous certified ranges grew, with no additional success at the eight grid radii. Four isolated interior selections occurred on the shortened moral_scenarios panel. Ignoring ties would miss them.

At the first endpoint, six assurances were directly checked, including five changed pairs. All six met the target and all 20 abstentions also met it. **The other 170 approved changed pairs lack measured update comparisons.** No empirical error rate is available there. This is conditional transfer from a paid audit, separate from a first-request prediction.

The [acquisition](four.md) includes both coefficient banks and center comparisons. Each script charges 280,134 probes with two sorts per probe, giving 2,183 membership runs. The angle extension repeats the first sweep. Of 1,854 unresolved pairs, 420 reached 3,683 interval checks. The ordinary full ranker can use the same saved scores. The potential saving is avoiding a **new update comparison** after setup. On abstention pay for the full ranking and any requested fresh update check. Training itself still requires gradients.
