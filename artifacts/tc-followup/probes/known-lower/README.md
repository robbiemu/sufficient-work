# Thirteen probes can miss a bad order

In the [known-order problem](../../plans/known-order.md), at least **14 full
candidate probes** are necessary. Give the rule the query and all 64 projected
gradients in advance. Allow adaptive choices and complete numerical replies.
If every identical pair of orders passes with probability one, some fixed
panel with at least 505 inversions passes with probability at least
$$
 \frac{231449819300}{4611371862904} = 0.05019109848\ldots > 1/20
$$
whenever the rule uses at most 13 probes. This is a bound on the risk on a
fixed bad panel. It leaves the [deterministic cutoff question](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
open.

## Change a few full gradients

Number the rows in head order, best first. Start with any strictly decreasing
head and full keys in the open intervals of the [unit-gradient construction](../../../tc-overnight/t/theory/prehead.md#information-and-an-extension-principle).
Concretely use query $(1,0,1,0)/\sqrt2$, project onto the first two coordinates
and give each row the vector
$$
 (h,\sqrt{1-h^2},2f-h,\sqrt{1-(2f-h)^2})/\sqrt2,
 \qquad 0<h<1/4,\quad 1/4<f<3/8.
$$
The two cosines are $h$ and $f$. Keep all $h$ fixed. Choose some marked
rows. Change $f$ only on marked rows, moving the $b$ marked rows from the
last half to the front in reverse order and the $a$ marked rows from the first
half to the back in reverse order. There is room at each end of the open
interval. Unmarked rows keep their entire original vectors.

For row $i$ put $w_i=\max(i-1,64-i)$. Each marked first-half row inverts
its pair with every later row, and each marked last-half row inverts its pair
with every earlier row. These account for every inversion. Only marked pairs
across the halves appear twice. Thus the inversion count is
$$
 K=\sum_{i\ \mathrm{marked}} w_i-ab.
$$
For example, on eight rows mark $2,3,7$. The new order $7,1,4,5,6,8,3,2$
has $6+5+6-2=15$ inversions.

## Distribute the marks

Bin each row by $j=\lfloor(w_i-32)/4\rfloor$. Each of $j=0,\ldots,7$
contains eight rows. Use only marked subsets of size $t$ with bin indices
summing to $s$ as in the table. Assign each such subset the stated integer
weight, then normalize by total weight. Since $ab\le\lfloor t^2/4\rfloor$,
the last column bounds $K$ from below.

| $t$ | $s$ | Weight per subset | Eligible subsets | $32t+4s-\lfloor t^2/4\rfloor$ |
| ---: | ---: | ---: | ---: | ---: |
| 10 | 53 | 300 | 229303488 | 507 |
| 11 | 46 | 50 | 24149773448 | 506 |
| 12 | 40 | 14 | 172868284744 | 508 |
| 13 | 33 | 5 | 175816756504 | 506 |
| 14 | 27 | 1 | 35852375168 | 507 |

The smaller subsets concentrate on outer ranks. The larger ones can place
more marks near the middle. Mixing them limits the gain from probing just
one region. The weights are a feasible choice. No optimality is needed.

For any 13 distinct probes, let $n_j$ count the probes in bin $j$. The
number of eligible subsets in row $(t,s)$ of the table avoiding all probes is
$$
 [x^t y^s]\prod_{j=0}^7(1+xy^j)^{8-n_j}.
$$
Each unprobed row contributes the choice to include it or leave it out.
Sum these counts with the stated weights. Over all $0\le n_j\le8$ with
$\sum n_j=13$, the minimum is $231449819300$, attained at
$(5,0,0,0,0,0,0,8)$. Taking all $n_j=0$ gives the denominator above.

## Why adaptation is covered

Fix the random seed and run the rule on the starting perfect panel. Pad its
probe set to 13 distinct rows if necessary. Choose the marked subset
independently of the seed. Whenever the padded set avoids the marks, the
same seed makes the same choices and receives the same replies through the
decision on the changed panel. The starting panel passes outside a null set
of seeds. Averaging first over marks and then over seeds gives the stated
lower bound. At least one fixed choice of marks attains at least this risk.

At 14 uniformly sampled probes, mean avoidance for this distribution drops
to $0.03886718\ldots$, by averaging $\binom{64-t}{14}/\binom{64}{14}$ with
the total weights for each $t$. This particular avoidance argument ends at
13. Can a rule using the known head positions meet the risk budget at 14?

## Replay

Run `python3.11 -B check.py` here. The [integer check](check.py) starts with
the full product and divides by one factor per probe, keeping degrees in
$x$ through 14. It evaluates $y$ at $2^{65}$ so each coefficient in $y$
occupies a separate digit. Every coefficient counts at most $2^{64}$
subsets. The division uses the recurrence $Q_t=P_t-y^jQ_{t-1}$ for
$P=(1+xy^j)Q$. It checks the minimum over all
$\binom{20}{7}-8\binom{11}{7}=74880$ histograms.

Verify [inputs](inputs.sha256) with `shasum -a 256 -c artifacts/tc-followup/probes/known-lower/inputs.sha256`
from the repository root and run `shasum -a 256 -c SHA256SUMS` here.
