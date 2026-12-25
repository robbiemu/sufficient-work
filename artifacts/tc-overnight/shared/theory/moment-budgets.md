# Arbitrarily many moments still miss the optimum

Fix an integer $s\ge1$ and distinct $h_1,\ldots,h_t\in(0,1/2)$, $t\ge1$. Use the [joint product decoder and notation](forced-budgets.md#contract). The following family has one source law for **every subset** $J$ of the $t$ indices. Dimensions $9\times5,5\times7,5\times1$ are independent of $s,t$. The bit budget, book contract and number of source atoms are the same within the family. The source atoms and masses are specified below.

The family shares all of the following data.

* The three **separate marginal input laws** of $X,Y_1,Y_2$.
* All joint moments of total degree at most $s$ in the entries of $(X,Y_1,Y_2,F,G)$, where $F=XY_1,G=XY_2$. For first and second moments together take $s\ge2$.
* The joint distribution of the lists of singular values of $X,Y_1,Y_2,F,G$ and $[F,G]$. This includes every nuclear norm of the listed matrices, even observed jointly.
* With unrestricted real decoder entries, the entire first infimum function $L(B)$ from [the priced calculation](forced-budgets.md#every-budget-and-the-matching-lower-bound), and the infimum of every nonnegative linear combination of the two errors.

Nevertheless the unbounded real problem has **no minimizing code exactly at the budgets $h_i$ with $i\in J$**. The empty subset gives a law where every nonnegative budget has a minimizing code.

Moreover there is a **single fixed bounded uniform grid**, common to all the laws and to every entry of the three decoder books, where *all* the $h_i$ are feasible, every optimum exists and the vector of minimum values at the $h_i$ distinguishes **every subset**. Even the best first loss, and not only the existence question, can escape all the input statistics above. The shared linear-price and infimum claims concern the unbounded books only.

This is about correlated finite sources, arbitrary joint message selection and three finite books of product factors. The source law changes in its dependence structure. The result does not address moment sets that depend on the encoder itself, as in [the conditional-independence analysis](source-moments.md).

## Keeping the labels balanced

Use $N=6t+4$ and the same $2t$ signed triples and four extra main positions as in [the original source](forced-budgets.md#the-source). Let $R$ be the least odd integer strictly larger than $s$. Repeat each main position $R$ times and give each copy mass $1/(2NR)$. Take $p$ the least power of two at least $2t+1$, $q$ the least power of two at least $NR$, and split the final copy of the final $e_0$ into $q-NR+1$ equal parts. This gives $q$ main addresses. Use $p-1$ auxiliary rows as before, covering one designated copy of each of the $2t$ positions originally labeled $a_{i\sigma}$. Fix this assignment across all laws, cycling through the designated addresses. Each auxiliary row has mass $1/[2(p-1)]$ and signals $e_0,e_1$. Charge $\log_2(pq)$ bits.

To each address assign a distinct point of the unit circle from the $K$th roots of unity. Take $K=R$ times the least odd integer at least $q/R$. For each $i$ assign the $R$ copies of $a_{i,-}$ to one complete coset of the $R$th roots, and the $R$ copies of $d_{i,-}$ to another. Use disjoint cosets across these $2t$ groups. There are enough since $K/R\ge N$. Assign remaining addresses any remaining distinct points. Give the $p$ row labels distinct points from the same circle, allowing reuse between the two fields.

For a point $z$ replace the former tall block $E_l$ by
$$
             E(z)=\begin{pmatrix}\Re z\,I_3\\ \Im z\,I_3\end{pmatrix}.
$$
Use the original block factors with $M=16K^2$, the appropriate left and right address blocks and unchanged signal coordinates. For $i\notin J$, exchange the **signal vectors only** on the two negative-sign groups of $i$. Thus each address keeps its point, each auxiliary row keeps its designated address, but the auxiliary-linked negative position now carries $d_{i,-}=s_i e_1+c_i e_2$ on the main row. No change occurs on the auxiliary row itself.

## Indistinguishability

At the main row the list of $f$ values with multiplicities and weights is unchanged and $g$ is constant. This preserves the input marginals since $X$ there sees $f$ but not $j$ and $Y_1$ sees $j$ but not $f$. All address blocks have orthonormal columns. Block orthogonality implies that on the main row every listed singular spectrum depends on the signals but not on the address. This includes $[F,G]$, whose signal block is $[f,g]$. No auxiliary atom changes.

Consider now any monomial of total degree at most $s$ in the stated five matrices. At a main copy with a specified signal, every entry is affine in the two real coordinates of the right address. Thus the monomial on a coset is a linear combination of $z^l$ for $-s\le l\le s$, with coefficients depending on the signal. Each coset average kills every nonconstant term by the geometric sum since $s<R$. The same constant remains on both cosets for each specified signal. Equal-mass swaps preserve every required moment. This argument includes mixed products of inputs and targets.

## Why every lower bound and equality test survives

The smallest atom still has probability at least $1/(2q^2)$. For two distinct points $z,w$ of the odd polygon, $|\sin(\arg z-\arg w)|\ge\sin(\pi/K)\ge2/K$. The corresponding two by two address matrix has Frobenius norm $\sqrt2$ and least singular value at least $1/K$. Hence the two-address concatenation in [the separation argument](forced-budgets.md#why-the-assignment-is-forced) has least singular value at least $M/K>2\sqrt2 q$. The first three columns of an address block may now vanish in some coordinates. For the horizontal test **retain all six large columns of each product**. Right multiplication of the concatenation by the two separate orthonormal address matrices recovers $M[E(z),E(w)]$ without increasing the error or rank. Use all six rows and separate left contractions for the vertical test. The same count forces $(p,q,1)$ and the same pointwise bound handles joint randomized encoders.

After scaling by $2N$ the main address covariance has its three positive eigenvalues equal to $NM^2$. Replication and swaps leave both signal Grams exactly as before. Thus the identical lower bounds hold, including the tail. The original realizing codes work with the new address blocks. For $i\notin J$ both auxiliary-linked first vectors now have strictly positive $e_1,e_2$ coordinates. Their projections along the prescribed positive-sign $w$ are nonzero throughout the first regime. In the second regime each has a nonzero $e_2$ coordinate. Every auxiliary map therefore exists for these slots. For $i\in J$ both original signs remain linked. At $h_i$ at least one linked private last column is forced to zero for each possible orientation. Injectivity of the main shared word contradicts its required nonzero auxiliary image. In the prescribed positive-sign construction, changing just the unique vanishing linked copy by $\delta$ costs $\delta^2/(2NR)$ with no change of second loss. This proves the exact exception set. The infimum of $aD_1+bD_2$ for $a,b\ge0$ is $\inf_{B\ge0}(aL(B)+bB)$, by the lower bound and feasible approximation at each $B$.

## From missing minima to distinct values on one finite grid

First choose a finite positive integer $A$ large enough to contain the following finite collection of real codes, with **strict slack in every entry**.

1. For each law and each tested $h_i$, use the positive-sign construction above at $B=h_i$. On an exception replace the vanishing linked coordinate by $1$ and make the corresponding auxiliary map exact.
2. For each law include the construction at $B=0$ too.

With entries in $[-A,A]$ the feasible set at each $h_i$ is nonempty and compact. There are finitely many book splits and the sender probabilities lie in products of closed finite simplices. At every nonexceptional pair the minimum is $L(h_i)$. At each exceptional pair it is strictly larger, since unrestricted equality was impossible. Let $\Delta>0$ be the smallest of those positive differences across the finite family.

For every nonexceptional pair move $B$ down slightly from $h_i$, avoiding other exceptional values. The explicit positive-sign construction is continuous locally there, including the auxiliary inverses, so it stays inside the box and has first error less than $L(h_i)+\Delta/3$, with strict second slack. Use the $B=0$ codes for feasibility at the exceptional pairs. Round all entries to the common grid
$$
       \{l\,2^{-n}:l\in\mathbb Z,\ |l|\le A\,2^n\}
$$
for large enough $n$. Continuity of the finitely many products preserves feasibility at every test and bounds every nonexceptional first optimum strictly below $L(h_i)+\Delta/2$. Each exceptional optimum is at least $L(h_i)+\Delta$. These bounds also separate the deterministic separate-sender optima, since the upper codes are separate and the lower bound allows joint randomization.

This is a fixed alphabet of allowed reconstruction **entries** with the indicated endpoints. The encoder can select any index. It need not round each source entry to its nearest grid value. No clipping of the source changes the target. A scalar public decoder entry now costs $\lceil\log_2(2A\,2^n+1)\rceil$ bits before packing, besides the separately charged per-use indices and grid metadata.

## Effective version and limitations

For algebraic $h_i$ one can find a separating grid without knowing $\Delta$. Take the stated integer box by direct comparison. For $n=0,1,\ldots$ enumerate all splits, all entry arrays, and all deterministic joint assignments to source atoms. For each fixed set of books the attainable expected pairs with a stochastic joint sender are exactly the convex hull of its deterministic pairs. A product of per-atom distributions is a distribution on deterministic assignments, and mixing assignments gives the desired conditional probabilities. Test vertices and intersections of segments with each budget line, recording feasibility and the minimum. Take the minimum across books **without** mixing books. Test the separations across the laws at each $h_i$ and stop when all hold. The preceding proof ensures termination. For a separate deterministic comparison use the corresponding finite assignments. A fixed split with $p+q-1$ atoms and grid size $H$ costs $H^{45a+35d+5e}$ book trials and up to $(ade)^{p+q-1}$ joint assignments per trial before computing hulls. This is an existence argument and an exhaustive algorithm. It gives no efficient grid width bound.

The laws have $O(t(s+1))$ atoms each. A larger prescribed moment order may require a larger per-use rate, source and grid. The result excludes a **fixed** finite moment cutoff valid uniformly over these resources, even with the listed full marginal and spectral information. It does not exclude using the whole joint law, moment order growing with the message budget, or encoder-dependent summaries. No representative-workload prevalence or hardware speedup is inferred from these manufactured examples.

[Exact combinatorial and spectral checks](check_moment_budgets.py) · [Transcript](check_moment_budgets.txt)
