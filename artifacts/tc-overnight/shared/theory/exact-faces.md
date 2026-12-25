# The exact budget answer for every alphabet in the counterexample

Use the [finite positive-rate family](attainment.md) with $p,h\ge2$, $q\ge1$. The weight has $p$ possible scalar words, the private books have $h,q$, and the decoder multiplies the shared word into each private word. The targets are
$$
 (0,0),\quad(c,0),\quad(a_i b_j,a_i l)
$$
on the $N=2+(p-1)(h-1)q$ equiprobable states
$(0,b_0,0)$, $(1,c,0)$, $(a_i,b_j,l)$. Here
$$
 Q=2q+1,\quad a_i=4 Q^i,\quad b_j=q Q^j,\quad c=2b_{h-2}
$$
for $0\le i<p-1,\ 0\le j<h-1,\ 1\le l\le q$. All books are fixed real values before the draw, without an amplitude cap. Identity transforms and no clipping apply. The field lengths are the sums of the rounded-up binary logarithms of their sizes.

## Separate encoders

Let $T=(h-1)\sum_i a_i^2$, and let
$$
 B_*=\frac{a_0^2 T}{N(a_0^2+T)} .
$$
Use any three local maps of their own inputs. They may randomize privately or use common coins independent of the sample, still with the same decoder and books. The full answer is

| Second budget $B$ | First infimum | Attainment |
|---|---:|---|
| $B<0$ | infeasible | |
| $B=0$ | $c^2/N$ | yes |
| $0<B<B_*$ | $0$ | no |
| $B\ge B_*$ | $0$ | yes |

Thus **an arbitrarily small relaxation from zero can change the first infimum discontinuously**, and the new infimum can fail to be a minimum. This exact cut $B_*$ extends the interval used for the [cap bound](attainment.md).

At either exact face we can reason with deterministic local maps. For any fixed books, fix the random seeds in advance, drawing whole tables of choices if needed. A zero expected loss means a deterministic zero loss almost surely. A lower bound on the other loss for every such table passes to the expectation. Conversely the attaining constructions below are deterministic.

**Second loss zero.** On the high states the first fixed $a_i$ forces $q$ distinct nonzero second decodes, since the targets $a_i l$ are distinct and nonzero. Nothing is available for a zero second decode. The zero and low states therefore need zero weights. The low first loss costs $c^2/N$ by itself. Achieve equality by using zero on those two weights, true values on the high states, the true $b_j$ on those private observations, and any available second word at input zero.

**First loss zero.** All $b_j$ need nonzero decodes. Hence the zero state's weight is zero. Using all pairs $(a_i,b_j)$ forces
$$
 u(a_i)=s a_i,\qquad v(b_j)=b_j/s
$$
for a single $s\ne0$. These $p-1$ weights and the zero exhaust the weight alphabet. At $X=1$ the low state has to use $s a_r$ for some $r$. Give $c$ its own word $c/(s a_r)$.

The remaining second-input problem is a nearest-center problem on $0,1,\ldots,q$. In coordinates $s w(l)$, the weight of zero in the unnormalized loss is $a_r^2$, and the weight of each positive integer is $T$. At least one pair must share a center. For two numbers at distance $d$ with weights $A,D>0$ the minimum sum is $d^2AD/(A+D)$ by completing the square. The best possible pair cost is at least $a_0^2 T/(a_0^2+T)$ since $a_0^2\le T$, $a_r\ge a_0$, and distances are at least one. Set $r=0$, $s=1$, merge inputs 0 and 1 at $T/(a_0^2+T)$, and encode all other integers exactly. This attains the lower bound.

**Positive budgets.** The [uncapped sequence](attainment.md#the-family) drives both losses to zero. Equivalently choose $u(0)=u(1)=\epsilon$, $u(a_i)=a_i$, $v(c)=c/\epsilon$, $v(b_j)=b_j$, $w(0)=w(1)=1$, $w(l)=l$. This costs $(\epsilon^2 b_0^2/N,2\epsilon^2/N)$. Both infimum and attainment columns follow from the two exact-face calculations.

## Joint encoders with one bit per field

The four product pairs are $(0,0),(4,0),(8,4),(8,8)$ in state order. For independent local operation the table above gives first loss $4$ at $B=0$ and the attainment cutoff $2$. Letting one stochastic encoder see the state changes the two numbers to **$10/3$** and **$4/3$**, respectively. The table otherwise stays the same. This is a small example where information available to the encoders changes both endpoints at the same rates.

A zero face still allows restriction to deterministic assignments. First fix the second loss at zero.

* If there is no zero second private word, both zero second targets force zero weights, costing at least 4 on the first loss.
* Otherwise the two high states force weights in ratio $1:2$. Absorb their common scale in the two private books so that the weights are $1,2$ and the second private words are $0,4$. The first targets divided by their assigned weights, with squared weights as costs, are $0$, either $4$ or $2$, $8$ and $4$. At zero choose the smaller weight, which never increases the cost. With low weight 1, the three distinct values $0,4,8$ have costs $1,5,1$. Sharing 0 and 4 costs $40/3$ before division by 4. Sharing 4 and 8 has the same cost, and sharing 0 and 8 is more expensive. With low weight 2, the four values are $0,2,4,8$ with weights $1,4,4,1$. In one dimension a nearest-center optimum has contiguous clusters. Splitting after the first, second, or third point costs respectively $272/9$, $16$, or $16$ before normalization. Thus the first bound is achieved with weights $1,1,1,2$ in state order, first private words $10/3,8$ and second words $0,4$.

Now fix the first loss at zero.

* A zero weight forces one common nonzero weight on the three positive-first states. Fitting two second centers to $0,4,8$ costs at least 8 before normalization. The local solution attains this.
* Otherwise there must be a zero first word, leaving just one nonzero first word. Set it to 4 by rescaling. The low and high states then need weights 1 and 2 respectively. In the zero state choose weight 1 for the second objective. The scaled second targets are $0,2,4$ with costs $2,4,4$, where the first represents two states. Merging $0,2$ costs $16/3$ and merging $2,4$ costs 8, both before division by 4. Use second words $4/3,4$ and the lower word on the first three states to attain $4/3$.

These endpoints agree with [an independent assignment enumeration](../../reviews/attainment/check.py). Joint encoding still uses a shared scalar word and two product decodes. A receiver allowed arbitrary postprocessing can instead identify all four states at these same rates.

## What the distinction means

A fixed finite menu of possible books always attains any feasible minimum with these finite sources and compact encoder classes. Bounding just the number of **entries** still allows unbounded real words, and the exact face may be unstable. The apparent solution pair $(0,0)$ belongs only to the closure. For any finite nonnegative price $\lambda$, the infimum of $L_1+\lambda L_2$ is zero on this source family, so even taking the supremum of the budget-dual lower bounds at $B=0$ gives zero. This differs from the [unsupported finite-grid optima](../../reports/midpoint.md), which all have attaining masks.

The closed form uses one pass over the $p-1$ values $a_i$ to form $T$ or an equivalent geometric sum. Once the source formula is known, the construction stores $p+h+q$ words. Checking a supplied empirical law against the formula requires verifying all listed states and probabilities. One can sort the list and compare to the generated table in $O(N\log N)$ exact comparisons. The examples use growing integer bit lengths and exact arithmetic. The law identifies a failure mode for proposed converses. It gives no estimate of its empirical frequency in real checkpoints.

Run `python3.11 -B check_exact_faces.py` here for [the rational checks](check_exact_faces.txt).
