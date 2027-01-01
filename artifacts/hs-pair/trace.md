# A weak two-sided concentration test can already identify the table

The [component test](commute.md) uses exact information on one axis to sign a bank. What if one could always reach such a state cheaply on **either** orientation? Here is a limitation. Even an approximate version, relaxing the components to overlapping lists, would suffice for **exact labelled identification** in deterministic probes. The proof concerns scalar reads with free computation, and does not assume a fast algorithm for finding the lists.

## A general cost for a sign family

Let $\mathcal F\subseteq\{\pm1\}^N$ be finite and nonempty. For $x\ne y$ put $v_{xy}=(x-y)/\|x-y\|_2$. Define
$$
 K(\mathcal F)=\min\{\operatorname{tr}Q:Q\succeq0,\quad
                v_{xy}^\top Q v_{xy}\ge1\text{ for all distinct }x,y\in\mathcal F\}.
$$
This number is between one and $N$ for a nonsingleton. There is no operator norm constraint. Equivalently one can use any linear map $T$ that does not shrink distances on the family and pay its squared Frobenius norm. The exact difference space projector works, but a much weaker property will do.

**Claim.** Deterministic adaptive identification uses $O(K(\mathcal F)\log^2(2N))$ individual coordinates, in $O(\log(2N))$ batches.

We combine the [Gaussian packing estimate](../hs-transcripts/cubic.md#proof-of-the-row-bound) with the [local-count decision tree](../kh-sprint-2026-12-19/h1/local_tree.md). Here the Gaussian geometry is in the *image* of the differences. Singletons need no probes. Otherwise let $Q=T^\top T$ achieve the minimum, which exists by compactness at trace at most $N$. Give coordinate $j$ weight $w_j=(1+\lceil N Q_{jj}\rceil)/N$. The total $W$ is at most $K+2$ and at least one. Use the weighted Hamming distance, meaning the sum of $w_j$ over disagreements.

Consider any ball of weighted radius $r>0$ centered at a member. Inside it start with a Hamming radius $h=N$ and any center $a$ in the ball. More generally take any subfamily in the ball contained in an ordinary Hamming ball of radius $h$ about one of its members $a$. For $f=(x-a)/2$ we have $|\operatorname{supp} f|\le h$ and $\sum_{j\in\operatorname{supp} f} Q_{jj}\le2r$. For a standard Gaussian vector $g$ in the target space put
$$
             Z=\max_{j:Q_{jj}>0}|\langle g,T e_j\rangle|/\sqrt{Q_{jj}} .
$$
The elementary Gaussian tail bound gives $\mathbb E Z=O(\sqrt{\log(2N)})$. No independence among the coordinates is needed. Cauchy–Schwarz gives the pointwise bound
$$
           \max_f\langle g,Tf\rangle\le Z\sqrt{2rh}.
$$
In a packing of $M\ge2$ members separated by ordinary Hamming distance greater than $h/2$, the images of their $f$ vectors have pairwise Euclidean distances greater than $\sqrt{h/2}$. By the Gaussian comparison argument in the cited row bound, the same expected maximum is at least $c\sqrt{h\ln M}$ for an absolute $c>0$. Therefore $\ln M=O(r\log(2N))$.

Use a maximal packing to cover this subfamily by balls of radius $h/2$ with the packing members as centers, still staying in the original weighted ball. Iterate down to $h<1$. This proves a log count $O(r\log^2(2N))$ throughout the weighted ball. Duplicate every position $Nw_j$ times. Relative Hamming distance on the expanded strings is weighted distance divided by $W$, with minimum at least $1/(NW)$. The cited tree gives the claim since $W\le3K$ for nonsingletons and a probe to any copy costs one original probe. This is an existence proof of a decision tree. One could search for the tree directly by finite enumeration.

There is a necessary condition for high probe cost. By finite-dimensional minimax on the compact convex set of positive semidefinite matrices of trace one and the probability simplex on pairs,
$$
       1/K=\min_\pi \left\|\mathbb E_\pi v_{xy}v_{xy}^\top\right\|_{\rm op}
$$
for a nonsingleton. Indeed maximizing the minimum quadratic form on the trace-one set gives $1/K$ by scaling. For any fixed distribution on pairs the maximum trace pairing is the top eigenvalue. Thus a family needing $q$ probes has a distribution on normalized pair differences with largest second moment in any unit direction at most $O(\log^2(2N)/q)$. This is only a necessary condition.

## Coupling two orientations

Use the $N=d^2$ physical entries of a supplied Hadamard. At a transcript let $P$ project separately in each column $j$ onto a subspace $W_j\subseteq\mathbb R^d$. Let $R$ project separately in each row $i$ onto $V_i\subseteq\mathbb R^d$. Equip the matrix space with Frobenius norm. Put
$$
 a_{ij}=(P_{W_j})_{ii},\qquad b_{ij}=(P_{V_i})_{jj},
 \qquad E=\sum_{ij}a_{ij}b_{ij}.
$$
For each nonzero difference $X$ of compatible tables suppose
$$
 \|PX\|_F^2+\|RX\|_F^2\ge(1+\delta)\|X\|_F^2,\qquad 0<\delta\le1 .  \tag{1}
$$
Then **$O(E\delta^{-2}\log^2(2d))$ additional deterministic probes identify the table**. For exact inclusion on both sides at most $\lfloor E\rfloor$ suffice, all in one batch.

To see this, $\operatorname{tr}(PR)=E$. In the trace an entry can interact only with another entry in both its column and its row, hence only itself. For a unit-normalized difference $X$ put $u=\|PX\|_F^2$ and $v=\|RX\|_F^2$. Then
$$
 \|RPX\|_F\ge\sqrt v-\sqrt{1-u}
     =\frac{v+u-1}{\sqrt v+\sqrt{1-u}}\ge\delta/2.
$$
Thus $Q=4PRP/\delta^2$ qualifies in the preceding theorem. In the exact case the difference space lies in the intersection, of dimension at most $\operatorname{tr}(PR)$ by restriction of $PRP$. Taking that many pivot coordinates reads the affine space injectively. This uses two **lists** of subspaces, unlike the [common residual space](../hs-transcripts/residual.md#reapplying-the-bound-after-fixing-action).

## The consequence for universal preparation

Suppose a deterministic strategy can always buy the following column guarantee in $\widetilde O(d)$ scalar probes. A fixed raw sign Hadamard $F$ and sets of its column indices $S_j$ exist at the resulting transcript. Their average size is at most $s=\widetilde O(\sqrt d)$. For every pair $A,B$ of surviving tables require
$$
       \sum_j\sum_{k\in S_j}
          |\langle F_{:,k},(A-B)_{:,j}\rangle|^2
            \ge d(1/2+\gamma)\|A-B\|_F^2
$$
with $\gamma>0$ inverse-polylogarithmic. Neither the reference nor the lists have to be output. The sets may overlap in arbitrary ways. The retained energy is measured **in the difference**, not relative to the squared size of the whole table.

Apply this universal procedure from scratch to the table and its transpose. Earlier reads are retained, and each promise remains true on a subfamily. Take $W_j$ to be the span of the indicated columns of $F$, and take the row spaces from the second run, possibly with a different reference. Then $a_{ij}=|S_j|/d$, independent of $i$, by flatness. The analogous row leverage depends only on $i$. Hence $E$ is the product of the two average list sizes, at most $s^2$, and (1) holds with $\delta=2\gamma$. This proves **equivalence in near-linear probe feasibility to identification**. The other direction is immediate on singleton transcripts. In particular the result applies to exact components with $S_j$ the component of $j$ and $F$ any survivor. Even the size-biased mean $\sum_J |J|^2/d$ suffices in place of a maximum.

The proof works with any reference admitting the same leverage bounds, and the question does not require finding the decision tree fast. The first run applied to a flat input may have no use for the transpose. This is a consequence of a strategy available for *every* supplied table. The [one-batch mask](commute.md) remains meaningful on families where the transpose promise is unavailable. Neither direction says that a single robust mask or even exact row sums would suffice to identify arbitrary tables.

## Examples and boundaries

* On $d=st$ rows and columns take $A=W_s\otimes W_t$ for dyadic $s,t$. Use column groups $J=\{b\}\times[t]$ and row groups $I=[s]\times\{y\}$. In each $I\times J$ rectangle flip its sign independently. These tables are Hadamard by inner orthogonality and then outer orthogonality. The column group Grams are fixed since each rectangular row pattern has inner label $y$. The row group Grams are fixed by the same argument on the other axis. Here $E=st=d$. Exactly $d$ reads are necessary and sufficient, one per rectangle. Removing just the row restrictions would leave arbitrary unknown inner tables in the family of completions of the column Gram equations.
* For general coordinate projections the excess in (1) matters. Distinguish a fixed table from the one with its first two columns negated. Let $P$ retain the whole first column alone and $R$ retain just coordinate two of each row. Each gets half the difference energy but $E=0$.
* A large $K$ is compatible with cheap identification. Use one fixed table with arbitrary row and column signs. Two independent uniform signings have isotropic **normalized** differences conditional on being distinct. This follows by invariance under common row and column flips for the off-diagonal moments and by transitivity of row and column permutations on cells in the law of the disagreement pattern for the diagonals. Hence $K=d^2$ by minimax. Yet the first row and first column determine the entire table.
* One cannot ask for distance preservation just on pairs needing different **answers** in an arbitrary decision task. Take sign strings with sum at least $N/2$ or at most $-N/2$, and ask for the side. Twice the scalar projection on $\mathbf1/\sqrt N$ never shrinks a cross distance, costing trace four. Yet for $N$ divisible by four the first $N/4$ replies can all be plus while leaving either side possible. The proof used separation inside the ball as well. This example concerns an abstract sign family. It gives no HS lower bound.
