# Predicting rankings and updates for loss mixtures

[LESSER §6](https://arxiv.org/html/2610.03702v1#S6) asks for a diagnostic available before selection. Here is an exact one for a structured family, including an example where the two selected sets are disjoint yet induce the same centered direction. It needs probes of the **base losses**. Its savings concern reuse across many mixtures. An exact full-gradient comparator can exploit that reuse too.

## Workload and input

Fix the model, query loss, parameter convention and base losses. Consider selecting a minibatch objective by varying the weights of two data sources, two length strata, two label strata or two fixed teachers' cross-entropies. Mixing the **losses** with fixed nonnegative weights gives the same mixture of their gradients under both feature maps. This hypothesis also fits soft labels in linear cross-entropy. It can fail for gradients of a nonlinear function of a mixture, for example the log likelihood of a mixture density, or if differentiating through the mixing weights.

For each map separately take query gradient $q\ne0$, endpoint gradients $A,B$, difference $D=B-A$, and
$$
a=q^\top A,\quad b=q^\top D,\quad c=\|A\|^2,\quad d=A^\top D,\quad e=\|D\|^2 .
$$
Assume $ce-d^2>0$. This check uses the Gram matrix of only three vectors. If it fails, decline the test. Distinct minibatches at a large model can give linearly independent gradients even when some gradient contributions are shared. The empirical check is in the [length-balancing design](../../plans/selection-supplement.md). Independence here has its linear algebra meaning and has no probabilistic content. The two maps may have different dimensions, and the output-only feature need not be an orthogonal projection of the other.

The cosine for any weight $t\in[0,1]$, up to the same positive factor $1/\|q\|$ within a map, is
$$
f(t)=\frac{a+bt}{\sqrt{c+2dt+et^2}}.
$$
Comparing signed squared values $f|f|$ avoids square roots. On rational Gram entries all decisions below use rational arithmetic.

## The complete order test

Compute $L(t)=bc-ad+(bd-ae)t$. Record the following signature from $L(0),L(1)$.

* Both zero gives **constant**.
* Both nonnegative, with some positive, gives **increasing**. Both nonpositive, with some negative, gives **decreasing**.
* Otherwise record **peak** if $L(0)>0$, **valley** if $L(0)<0$, and the two numbers
$$
r=-\frac{bc-ad}{bd-ae},\qquad
\eta=\frac{d+er}{c+2dr+er^2}.
$$

**Theorem 1.** The two maps give exactly the same weak ordering, including every score tie, for **all** mixtures iff their signatures agree. This is stronger than agreement for any one finite candidate list. Both directions hold for arbitrary gradients satisfying the two input checks above.

**Proof.** The derivative has sign $L(t)$, with positive denominator. This proves the first three cases, including endpoint zeros. A unique interior extremum and its type are identifiable from the weak order. Write $s=t-r$, $G=A+rD$ and $\omega=\|D\|^2/\|G\|^2-\eta^2>0$. At an extremum $b=(a+br)\eta$, and $a+br\ne0$ since otherwise the score is constant. Thus

$$
f(r+s)=f(r)\frac{1+\eta s}{\sqrt{(1+\eta s)^2+\omega s^2}} .
$$

Here $f(r)$ is positive at a peak and negative at a valley. For $s\ne0$, comparison depends only on the type and $(1+\eta s)/|s|$, since $x/\sqrt{x^2+\omega}$ is strictly increasing. This handles negative scores on either branch. For $s<0<u$ the tie equation is $s+u+2\eta su=0$. For all sufficiently small negative $s$ it has partner $u=-s/(1+2\eta s)$ inside the interval. Hence the weak order determines $\eta$, and the displayed formula proves sufficiency. ∎

A useful special case has $q=A$ under both maps. Then $L(0)=0$ and the slope is $d^2-ce<0$, so both orders are decreasing. This requires no probe if nondegeneracy follows from the construction. Near the boundary, take $A=(1,0), B=(0,1), q=(1,1)$ for the first map and $A=(1,-1), B=(3,1), q=(1,0)$ for the second. Both peak at $1/2$. Their $\eta$ values are 0 and 1. The first prefers $1/5$ over 1, the second strictly reverses this comparison, and $1/4$ ties 1 only in the second. The turn alone is insufficient.

## A separate direction test using at most two comparisons per map

Take $n$ equally spaced weights $t_i=i/(n-1)$, $0\le i<n$, and select $0<k<n$ largest scores, with smaller index winning ties. Both updates use the **full** gradients of the selected losses. Center by the uniform population mean. If the selected indices are $S$, the result is
$$
\left(\frac{\sum_{i\in S}i}{k(n-1)}-\frac12\right)D_{\rm full}.
$$
The cosine is exactly $+1$ if both scalar signs agree and are nonzero, $-1$ if opposite, and undefined if either is zero. The signs can be found **before constructing either selection**.

**Theorem 2.** Use sign $-1$ in the constant and decreasing cases, $+1$ in the increasing case. At a peak set $m=k$. At a valley set $m=n-k$ and take the opposite of the output below. Write $f_i=f(t_i)$. For $0\le i<n-m$ define

* $P(i)$ by $f_{i+m}>f_i$ at a peak,
* $P(i)$ by $f_{i+m}\le f_i$ at a valley.

Let $p=\lfloor(n-m)/2\rfloor$. Return positive if $P(p)$, negative if that fails and either $n-m$ is odd or $P(p-1)$ fails, and zero otherwise. Skip the $p-1$ test for odd $n-m$.

**Proof.** At a peak, the first $m$ entries in rank order form a contiguous interval of grid indices. Any skipped interior point between two selected points would strictly beat at least one of them by strict unimodality. At a valley apply the same argument to the discarded entries with the opposite tie rule. The predicate $P$ is true on a prefix. Both endpoints of its window first move up the rising branch of the preferred objective, then straddle the maximum where the comparison strictly worsens, then move down the falling branch. This reasoning permits an extremum between grid points or at a grid point. The winning interval has start $j$ equal to the number of true comparisons. Indeed, if its start is positive, the last entry must beat the excluded predecessor, so $P(j-1)$ holds. If it does not end at the last grid point, the first entry beats the excluded successor, so $P(j)$ fails. The sign of its centered mean index is the sign of $2j-(n-m)$. The two tests give just this sign. For a valley the selected and discarded sums of centered indices cancel. ∎

For example take $n=65,k=16$ and $A,B$ the two coordinate vectors in both maps. A query proportional to $(1,1)$ selects the central interval $24,\ldots,39$ with the tie resolved downward. A full query $(1,0)$ selects $0,\ldots,15$. The sets are disjoint, yet both centered means are negative. A full query $(0,1)$ gives disjoint sets and **opposite** centered directions instead. A query $(-1,-1)$ selects two equal tails with zero centered direction. These are feature-map examples, without a claim that the measured model produces those vectors. Direction is insensitive to the difference in update magnitude.

## Cost, limits and replay

Each endpoint can be a batch. Charge the query and both endpoints in full, including any recomputation for cross terms. With those six symmetric Gram entries per map, the two signatures and the two direction tests take boundedly many field operations independent of the grid length. Producing an explicit size-$k$ selection costs at least $k$ writes. A binary search on $P$ takes $O(\log n)$ additional comparisons to locate the interval or its complement. For a complete ranking, merge the two sorted branches after locating the turn, using $O(n)$ comparisons and writes. These counts exclude growing integer bit costs.

The exact full baseline can take the same route with just its own Gram. The diagnostic is useful to certify agreement across all present and future mixtures of fixed batches, with no claim of an automatic speedup over that baseline. For $n$ unrelated examples this low-dimensional premise can disappear. The algebra concerns the named Gram matrices. Rounded entries without an envelope provide no certificate about exact derivatives before rounding.

Run `python3 -B t/test_mixture.py` from the overnight directory. [The implementation](../mixture.py) checks Gram conditions explicitly. [The tests](../test_mixture.py) compare exact vector-level signed squares with the polynomial comparison and compare all selected signs against direct sorting, including equalities and proper selection sizes, across 53,568 cases. [Recorded output](../test_mixture.txt).
