# Find the missing rows with a transposed estimate

Let $A$ be a raw sign Hadamard of order $d$. Suppose we have an integer vector $y$ in $[-d,d]^d$ wrong on at most $K$ coordinates of $A\mathbf1$, and a vector $v$ wrong on at most $K$ coordinates of $A^\top y$. The error locations on both sides are unknown, may differ, and may be chosen adversarially. Take $1\le K\le d$.

**Repair theorem.** With just these two replies and scalar access to $A$, recover all the exact row sums deterministically in $\widetilde O(d K^2)$ [charged work](../kh-sprint-2026-12-19/h1/scan.md#statement). In particular, two nearly exact products suffice when $K$ is polylogarithmic. Neither a circuit nor access to any further products is required.

The reduction to a sparse error resembles [repair from a circuit](../hs-actions/repair.md), but here there is no predicted table. We use a different observation rule. Read a row if it has substantial weight in a current prediction. Otherwise find several columns on which the prediction has small bias yet the measured response is large. Probing them gives a deterministic multiplicative weights update. The search itself, on a matrix available only by entries, is essential.

Write
$$
       x=A\mathbf1-y,\qquad g=d\mathbf1-v=A^\top x+e.
$$
Both $x$ and $e$ have support size at most $K$. We can learn any $x_i$ by reading row $i$ in full. Whenever we do, subtract its contribution from $g$ and set that component of $x$ to zero, saving the correction. This preserves the equation with the same $e$. We show how to cut the unknown energy by a constant factor in near-linear work times $K^2$.

Put $L=\lceil\log_2(16d)\rceil$. We may assume $d\ge 2^{26}K^2 L^6$, since otherwise a full scan fits the bound. Constants favor simple inequalities. Let $R(g)^2$ be $1/d$ times the sum of squares after omitting the largest $K$ magnitudes of $g$. At every stage,
$$
              (1-2K^2/d)\|x\|_2^2\le R(g)^2\le\|x\|_2^2.             \tag{1}
$$
The upper bound follows by omitting the errors. For the lower bound keep all correct entries that were not omitted. At most $2K$ clean-transform entries are lost and each has square at most $K\|x\|_2^2$.

## One stage

At its start write $x^0$ for the hidden residual, $R=R(g)$ and $a=2\sqrt K R$. If $R=0$ we are done. Continue this stage only while the **current** $R(g)>R/2$. In particular $|(A^\top x)_j|\le\sqrt K\|x^0\|_2\le a$.

Use experts indexed by the two signs of each row and one dummy. All weights start at one, and $p$ is their normalized distribution. For the analysis there is one fixed comparison distribution $p^*$ with mass $|x_i^0|/a$ at the appropriate sign of row $i$ and any remainder at the dummy. This fits by (1). The payoff on every already read row will be zero, so the comparison can stay fixed even as the residual changes.

At each iteration read in full every still unknown row with combined probability $p_{i,+}+p_{i,-}$ above
$$
                     \tau=1/(2^{20} K L^3).
$$
There are at most $1/\tau$ such rows. Process each only once. Check the stopping test again. If it fails, in the vector $g/a$ keep entries of magnitude at most one. Find a dyadic level $\beta=2^{-r}$, $r\ge0$, and a set $J$ of columns with
$$
        \beta\le |g_j|/a<2\beta,\qquad
        \beta\ge1/(16\sqrt K),\qquad
        |J|\ge d/(128 K L\beta^2).                                    \tag{2}
$$
Here and below column indices in level tests range over $J$. Indeed the correct entries alone have total normalized square at least $d/(16K)$ by (1) and the stopping test. To see this directly, discarding the $K$ corrupted slots leaves at least $(d-K^2)\|x\|_2^2$, and alternatively their clean sum bounds $dR(g)^2$ from above by optimal trimming. Discarding levels below the cutoff costs at most $d/(64K)$. There are at most $L$ levels left, giving (2).

Select $K$ columns from $J$ not used at this level in this stage, on each of which
$$
   |b_j|\le\beta/2,\qquad b_j=\sum_{i\ \mathrm{unknown}}
                            (p_{i,+}-p_{i,-})A_{ij}.                   \tag{3}
$$
The implementation and availability proof follow below. Read those columns, denoting their set by $C$. For an unknown row $i$ and sign $\sigma$ set
$$
             G_{i,\sigma}=\frac1K\sum_{j\in C}
                              \operatorname{sign}(g_j)\,\sigma A_{ij}.
$$
Give zero payoff on the dummy and known rows. Multiply each weight by $\exp(\eta G)$, $\eta=\beta/4$, and iterate. This is the only update of weights.

## Why there are few iterations

Payoffs are in $[-1,1]$. In an iteration with $b$ corrupted columns among those selected,
$$
    p\cdot G\le\beta/2,\qquad p^*\cdot G\ge\beta-2b/K.
$$
The second inequality holds because on an uncorrupted column the true residual dotted into the column gives exactly $g_j$. Even on a corrupted column the comparison contributes at least $-1$.

For every prefix of the stage, comparing total weight with the weighted geometric mean for $p^*$ gives
$$
   \sum\eta(p^*-p)\cdot G\le \ln(2d+1)+\sum\eta^2 .
$$
For the upper bound on total weight use $\exp(\eta G)\le1+\eta G+\eta^2$. Hence
$$
            \sum\beta^2/16\le\ln(2d+1)+\sum\beta b/(2K)\le L+1.       \tag{4}
$$
Indeed at each level at most $K$ erroneous columns can ever be used, and the dyadic levels sum to at most two. Thus $\sum\beta^2\le32L$ and there are $O(KL)$ iterations. Before any new selection at level $\beta$, at most $32KL/\beta^2$ columns are unavailable at that level by (4) on the preceding prefix. This is below half the guarantee in (2). This prefix argument does not assume future selections succeed.

## Find informative columns without reading the matrix

The unknown row weights $w_i=p_{i,+}+p_{i,-}$ are at most $\tau$ and sum to at most one. Ignore those at most $\beta/(8d)$, costing at most $\beta/8$ in (3). Use at most $2L$ successive dyadic groups $u/2<w_i\le u$ starting at $u=\tau$ and halving. For one group, let $b_{uj}$ be its contribution to $b_j$. Parseval gives
$$
       \sum_j b_{uj}^2=d\sum_{i\text{ in group}}(p_{i,+}-p_{i,-})^2
                           \le d u.
$$
So at most $D_u=\lceil64L^2 d u/\beta^2\rceil$ columns have contribution of magnitude above $\beta/(8L)$. We start with at least $K+\sum_u D_u$ available columns in $J$. Indeed $\sum D_u\le2L+128 L^2 d\tau/\beta^2$ and the size assumption covers the roundings. Retain just this many, in any deterministic order.

At group $u$, the list size is $K$ plus the sum of the remaining bounds including $D_u$. Read the rectangle of this group against the list, drop the offending columns and shorten arbitrarily to $K$ plus the later bounds. At the end $K$ columns survive and meet (3), since $2L\cdot\beta/(8L)+\beta/8<\beta/2$.

The cost of the $K$ base columns and the rounding terms over all groups is $O(d(K+L))$. Each group has at most $2/u$ rows, so its rectangle beyond those terms costs $O(dL^2/\beta^2)$. Including full reads and weight updates an iteration costs $\widetilde O(dK)$. Equation (4) bounds the whole stage by $\widetilde O(dK^2)$ even including a final heavy-row check. A new stage resets the weights and the used-column lists, retaining the actual row corrections. The trimmed norm halves each time and (1) bounds it away from zero for any nonzero integer residual. There are $O(\log d)$ stages, proving the charge.

## At small error and at the boundary

Take $d=16$ and $A=W_{16}$. If $y$ understates the sum at row 5 by two then $x=2e_5$. Without a second error, $g$ is twice that Walsh row. Changing $g_0$ to 300 leaves the trimmed squared norm $15/4$ and makes the untrimmed estimate useless. In this single-error case one can look for a matching row up to the corrupted coordinate. The algorithm above handles mixtures where no single row need agree. At this small order the size cutoff invokes a scan.

The equation alone can be ambiguous at $K=\sqrt d$. At a square Walsh order use the indicator of a subspace of size $\sqrt d$ as $x$. Its transform is supported on the annihilator, also of size $\sqrt d$. Taking $e=-A^\top x$ gives the same $g=0$ as the two zero vectors. This is an obstruction to inferring the residual from the equation alone. It says nothing against reading entries to recover the actual row sums.

Getting both estimates remains a separate cost. If an integer product routine misses at most $k$ coordinates without marking them, the two calls suffice with $K=k$. If the routine handles just raw row sums, compute the transposed integer product by $O(\log d)$ calls with column signs on the transposed table, using binary expansion and $1_S=(\mathbf1+\sigma_S)/2$. Round the first answer to integers and clip to $[-d,d]$. At most $K=O(k\log d)$ output indices are wrong in either call after reconstruction, by a union bound. This applies both in probes and in charged work, including the elementary reconstruction and bounded-size digit conversions.
