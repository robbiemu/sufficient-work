# Learning a tensor product with all factors and both permutations hidden

Let $A$ be a sign Hadamard of order $d$. A probe reads one sign. A tensor product here allows arbitrary row and column permutations and arbitrary sign changes of whole rows and columns **after** taking the product. Neither these operations, the number and orders of the factors, nor the factors themselves are supplied.

**Claim.** Fix a constant $B\ge2$. If every factor has order at most $B$, a deterministic algorithm recovers a fast linear circuit for $A$ from raw entries in $d\,\mathrm{poly}_B(\log(2d))$ time, including setup. It selects a common mask meeting [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and computes all transforms in $md\,\mathrm{poly}_B(\log(2md))$ exact-real time. At powers of two this includes arbitrarily many copies of any fixed non-Walsh factor.

The argument has two parts. First, polynomial interpolation tests whether **predicted rows are possible rows**. Then translations recover a product structure even when the unknown change of basis mixes all the row features. The first part of the proof is useful on its own and does not need a tensor promise. It builds on [collision pivots](probes.md), the [polynomial evaluation basis](structured.md) and [translation groups](parallel.md).

## A recovery lemma from equations of low degree

Convert negative signs to ones and dephase over the binary field, reading the anchors once. This subtracts the first column, first row and common corner in bits. Write $M$ for the result, let $r=\operatorname{rank}_2 M$, and take a **minimal** factorization
$$
 M_{ij}=\langle x_i,y_j\rangle,\qquad
 X=\{x_i\}\subseteq V,\qquad Y=\{y_j\}\subseteq V^*,\qquad
 V=\mathbb F_2^r .
$$
Both sets span and contain zero. Both have size $d$ since distinct rows or columns cannot become equal after sign changes. Such coordinates are unique up to a simultaneous invertible change of basis and its dual, by the column space of a full-rank factorization.

Suppose $X$ is the common zero set **in $V$** of some binary polynomials of degree at most $b$. Neither the polynomials nor the coordinate system are given. With $b$ fixed, recovery costs $d(1+r)^{O(b+1)}$ operations, including probes. An identical result holds from the column promise by transposing.

As in the [rank pivot algorithm](probes.md#adaptive-recovery-at-rank-at-most-one-above-walsh), keep an invertible $P=M[I,J]$ of size $s$, with these lines read. Begin at size zero. Put
$$
 Z=M[:,J]P^{-1},\qquad W=M[I,:].
$$
A nonzero entry of $M-ZW$ extends the minor by the Schur complement. When two rows of $Z$ coincide, read those two rows of $M$ and use a difference. Otherwise select a set $T$ of physical row indices whose evaluation vectors on the squarefree monomials of degree at most $b$ in the $s$ observed coordinates span all these evaluation vectors. Include the constant. This takes a scan and binary elimination, with at most $\sum_{i\le b}\binom si$ selected indices. Read these rows in full. On any disagreement with $ZW$ extend and repeat.

**Why a miss proves equality.** Restrict a true label $x$ to its pairings with the pivot columns and multiply by $P^{-1}$. This linear projection $\pi:V\to\mathbb F_2^s$ gives the observed labels $z_i$. The linear section $\ell(z)=\sum_{h=1}^s z_h x_{I_h}$ satisfies $\pi\ell=I$ and predicts the row $zW$. For a tested index, agreement on every column implies $\ell(z_i)=x_i$ since $Y$ spans. Thus for every defining polynomial $p$ of $X$, $p(\ell(z_i))=0$ on $T$. The composition is a polynomial of degree at most $b$ in $z$, reducing powers on binary inputs. By the choice of $T$ it vanishes on **all** observed labels. Consequently $\ell(z_i)\in X$ for each $i$. The projection is injective on $X$ by the collision test, so $\ell(z_i)=x_i$ for every $i$. The prediction is exact and $s=r$. No equations were learned or evaluated by the algorithm.

The degree promise is needed on only one side. The proof does **not** assume that the inverse of the projection has low degree. A condition requiring $X$ merely to lie inside a low-degree variety would be vacuous. For instance a nonlinear graph can project bijectively onto an entire cube while agreeing with the zero section at all the sampled points of an insufficient-degree test.

## Tensor coordinates

A tensor has such coordinates. Dephasing at a physical anchor dephases each factor at its corresponding anchor and sums the resulting bits. Take minimal coordinates of each factor. The row and column sets are Cartesian products in dual direct sums. These products span since each factor set spans and contains zero. Thus this is also a minimal factorization of the full matrix, $r\le B\log_2 d$ after removing factors of order one. Each factor set is defined by equations of degree at most $B$ since an indicator of a missing point on at most $B$ bits has that degree. Pull the equations back to the direct sum. Their degree survives any invertible linear substitution. Hence both $X,Y$ have the promised degree. From now on we work with their recovered coordinates, without knowledge of the hidden direct sum.

For a set $X$ with this promise one can determine its period space
$$
 K_X=\{v\in V:X+v=X\}
$$
by testing only translations $v\in X$, since zero belongs to $X$. Use a sample spanning all evaluations of degree at most $B$ on $X$. For each candidate $v$ test $x+v\in X$ for every sampled $x$, using a sorted dictionary. Passing implies $p(x+v)=0$ everywhere on $X$ for every defining equation $p$, so $X+v\subseteq X$, and equality follows by size. The valid translations form a linear subspace. This costs $d\,\mathrm{poly}_B(\log(2d))$ and works on either side.

## Compiling a nontrivial period

If $K=K_X$ has size $h>1$, write $x=x_u+a$ for one representative per coset in $X$ and $a\in K$. Group columns by $\eta=y|_K$. Each group has $d/h$ columns. Indeed for each nonzero $a\in K$ the sum of $(-1)^{\eta(a)}$ over columns vanishes by orthogonality of the rows $0,a$, so these counts are uniform by Fourier inversion. In these coordinates the signs are
$$
 (-1)^{\eta(a)} B_\eta[u,y],\qquad
 B_\eta[u,y]=(-1)^{\langle x_u,y\rangle}\quad(y|_K=\eta).
$$
Each inner table is square and Hadamard by column orthogonality on that group, cancelling the $h$ equal terms. Apply the inner transforms and then one Walsh transform of size $h$ per representative.

Each $B_\eta$ still belongs to the promised tensor family. In hidden coordinates the period is the product of the individual periods, since membership in a Cartesian product is coordinatewise. The group for a fixed functional on that product is the product of the corresponding individual groups. Taking product representatives first would give a product of smaller or unchanged Hadamards, one for each factor. Arbitrary actual representatives differ by a row sign depending on $\eta$ and a permutation. If $K_X$ is trivial and $K_Y$ is nontrivial, use the same argument on the transpose and transpose its **linear circuit** back. This costs linear work in circuit size by reversing each wire and accumulating outputs. A choice of an internal sign on a transposed circuit need not be realizable by a single input sign, so we use the general circuit selector below.

Recurse on the $h$ tables of order $d/h$. Their entries are available by evaluating recovered pairings of $O_B(\log(2d))$ bits. One may dephase and apply the recovery lemma again within a child. Every recursive level has total order at most $d$ and depth is at most $\log_2 d$. Local bit manipulations are polynomial in $\log(2d)$ for fixed $B$. One can use the current compact pairing to implement every child access directly. No call needs to regenerate all its ancestors.

## When neither axis has periods

Assume $d>1$. In a hidden direct sum every nontrivial factor now has trivial period on both axes. Find a sample $T\subset X$ spanning degree at most $2B$ evaluations. For each $v\in X$ compute
$$
 b(v)=|\{x\in T:x+v\notin X\}|.
$$
Inspect candidates in order of increasing $b(v)$, resolving ties by index. Take a greedy linear basis.

**Every chosen vector belongs to one factor.** A mixed vector $v$ is a sum of its nonzero single-factor parts $v_i$, themselves in $X$. Every failure for $v_i$ is a failure for $v$. To obtain strict inequality, take any other nonzero part $v_j$. The $i$ coordinate can be zero, so translation by $v_i$ succeeds. On the $j$ coordinate some value fails translation by $v_j$, by triviality of that period. The indicator specifying these two coordinates in hidden bases is a polynomial of degree at most $2B$ on $V$. Its restriction to $X$ is nonzero by the product property. Hence it is one somewhere on $T$. Thus $b(v_i)<b(v)$ for each part. By the time $v$ is encountered all its parts are in the span of previously inspected candidates and $v$ cannot enter the basis. The same construction on $Y$ gives a pure basis there. Exhaustive membership tests on every pair in $X$ would have cost quadratic work. The small test set controls the strict ordering instead.

It remains to group the basis coordinates. Express $X,Y$ in their own new bases. In each list the coordinates admit an unknown partition into blocks of at most $B$ coordinates, one per true factor. Uniform measure on the list is a product over these blocks. To recover an adequate partition, begin with singleton coordinate parts. For every subset $J$ of at most $B$ indices test whether its marginal is the product of the marginals on $J$ intersected with the current parts. Compute exact empirical counts by scanning the list. If a test fails, take a failing $J$ of least cardinality, join all parts meeting it and restart. The parts always refine the true blocks. Indeed if $J$ met multiple true blocks its marginal would factor across them. At least one smaller intersection would already fail the test, a contradiction. Each merge decreases the number of parts. At termination each true block itself passes the test, so the whole list has product distribution over the final parts. In particular its support is their Cartesian product.

Run this grouping separately on the two axes. Make a bipartite graph of the resulting parts, joining a row and column part whenever some pairing between their basis vectors is nonzero. Every connected component lies within one true factor. The pairing is nondegenerate, so no basis direction is left unpaired. The full sign table is the tensor product of the component tables because both label sets factor and the exponent is the sum of the component pairings. Fixing all other indices in two distinct rows of one component shows its rows are orthogonal by global orthogonality. The same holds for its columns, so it is square. Since each component support is a projection of one true factor, its order is at most $B$. All component tables can be materialized directly. Counting sublists and repeated merges uses $d\,\mathrm{poly}_B(\log(2d))$ work. The tensor transform applies each small matrix to its own coordinate, in $O_B(d\log(2d))$ work in total at this terminal node.

## Signing and limits

Order one is immediate. All transformations, including the permutations, sign decorations and transposes, now have exact linear circuits with generation cost and size $d\,\mathrm{poly}_B(\log(2d))$. The [linear circuit selector](circuit.md) gives one shared mask meeting the $\sqrt{2\log(4md)/d}$ norm factor. Apply the circuit on all masked inputs to return the transforms and check the peaks. This uses the [scan arithmetic model](scan.md#statement), including its large exact integer registers for selection. The recovery and compilation alone need just binary arithmetic, comparisons and ordinary indexing.

For example let $A$ be Walsh of order 16 with entries negated where the last row pair is 01 and the first column pair is 10. In bits the change is an outer product of nonlinear indicators. Its dephased binary rank is five since neither indicator is a linear form. The $t$-fold product has rank $5t$ at order $2^{4t}$. This exceeds $4t+O(1)$ and therefore eventually escapes both the fixed-additive-rank and [fixed-area](trade_rank.md) promises. The equations for each single-axis label set have degree at most two. The period step handles this product.

The no-period step is needed for other factors. For example if one nonzero part were a period, a mixed translation could fail on exactly the same tests as another of its parts. The strict inequality forcing a pure greedy basis would be lost. No bounded-size factorization of every Hadamard is assumed.

Run `python3 -B tensor_check.py` and `python3 -B tensor_power_check.py` here. Both compare every forward and transposed entry and an integer-vector application on scrambled inputs. They charge repeated scalar reads, which can exceed the cost of a scan for small sizes. The square of the switched order-16 factor costs 21,760 reads at order 256. The square of a period-free order-32 factor costs 345,088 at order 1,024. The latter has dephased rank 24 and exercises the no-period rule. The fixtures use smaller interpolation degrees justified by their particular evaluation spaces. A rank-four prediction misses all 16 switched signs after a column swap if only linear tests are used. With degree two the fifth pivot is found. The tests omit the general signing walk.
