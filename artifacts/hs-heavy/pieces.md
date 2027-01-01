# Recovering changed rows without assuming the switches work separately

The [location lower bound](cone-more.md) uses a Walsh table and a common column multiplier on one selected set of its rows. A switch can then be found by hitting a changed affine rectangle. Several sets are different. Individual changes need not preserve orthogonality, and the negative sites of a multiplier need not be a union of the expected column cosets.

Here is a charged way to locate **coupled** changes. The idea is to use one affine group of rows to read a restriction of a function on the columns. The restriction can alias many Fourier coefficients. A parity argument needs to isolate just one of them. After the first discovery the changed rows themselves can expose other changed rows.

## Statement

Use raw Walsh $W_{y,x}=(-1)^{y\cdot x}$ on $G=\mathbb F_2^m$, $n=2^m$. Its labels on both axes are given. Known signs and permutations may be undone. Take an arbitrary raw sign Hadamard $A$ at the same order. For each row put
$$
                  \sigma_y(x)=A_{y,x} W_{y,x}.
$$
Only scalar reads of $A$ are allowed. Suppose the changed rows, where $\sigma_y\ne\mathbf1$, are a union of at most $p$ disjoint affine flats of unknown sizes and positions, with one common multiplier on each flat. The multipliers can repeat. For fixed $p$ one can recover an exact linear circuit for $A$ in deterministic $\widetilde O(n)$ charged work. In particular this supplies the sharp [HS mask](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for **arbitrary real banks** in $\widetilde O(m_0n)$ total work for $m_0\ge1$ inputs, including setup. It also supplies the products for the whole table. There is no bound on the number of changes on a row or on the total distance from $W$.

The following version states the useful hypothesis more precisely. Let $p,L$ be at most polylogarithmic in $2n$, and $a$ a fixed nonnegative integer. Assume the set of changed rows has a partition $C_1,\ldots,C_p$ (or fewer parts) with

1. a common multiplier within each part,
2. for each part a binary polynomial of degree at most $a$ in the $m$ bits equal to its indicator **on the changed rows**,
3. each part containing a flat of size at least $1/L$ times the size of its affine hull.

No group, polynomial or multiplier is supplied. Upper bounds for $p,L,a$ suffice. The same cost conclusion holds. For disjoint affine flats take $L=1$, $a=\max(0,p-1)$, since two disjoint flats admit a binary affine form separating them. Indeed the difference of their origins is outside the sum of their directions. Multiply one separator per other flat. In particular a constant number of flats suffices, and a growing number is allowed if low-degree separators exist.

For comparison, [minimum rectangle tests](../hs-flags/hidden.md) concern switching at a supplied or recovered center, and [reconstruction near Walsh](../../drafts/reconstructing-hadamards-near-walsh.tex) permits arbitrary changes of total area $n\,\mathrm{polylog}(n)$ even with unknown labels. Here the labels matter. Large changes are possible, but the method will require a link between the geometry of the rows that change together and the spectrum seen from the other axis.

## A list that finds a change in a closed set

Call a subset $S$ of the changed rows closed if each actual row in it belongs to the span of the Walsh rows in $S$. Suppose $S$ is a nonempty closed union of entire parts. We give a fixed list of $\widetilde O(n)$ cells, independent of $S$ and $A$, containing a disagreement in a row of $S$. It can be generated in $\widetilde O(n)$ charged work.

Use the [lossless rank disperser theorem](../../drafts/rank-dispersers-and-hadamard-signing-v2.tex) over the binary field at dimension $2m$, target $b=m+\min(m,\lceil\log_2 L\rceil)$. Thus there is an explicitly generated polynomial-size list of maps
$$
             M(u,v)=M_1u+M_2v\ \in\mathbb F_2^b,\qquad (u,v)\in G^2,
$$
one injective on any given subspace of dimension at most $b$ (extend it to dimension $b$). For every listed map probe
$$
        (M_1^\top w,\ M_2^\top w+t)
        \qquad (w\in\mathbb F_2^b,\ t\in G,\ |t|_{\rm Ham}\le a).
$$

There are $O(nL)$ choices of $w$ and polynomially many in $m+1$ for $t$. Order one can be handled directly.

Take a part of $S$ with largest affine hull. Let $y_0+U$ be a contained flat of the guaranteed size in that part. Its rows share the sign multiplier $\sigma$. Write
$$
                f=(1-\sigma)/2,\qquad
                c_v=\sum_x f(x)(-1)^{v\cdot x}.
$$
It is closure that puts every nonzero $c_v$ in $y_0+S$. Indeed the difference on row $y_0$ is twice $\chi_{y_0} f$, and a Fourier coefficient outside $S$ on that row vanishes. The coefficients are integers, some nonzero. Divide the entire vector by the largest common power of two and choose an odd coefficient at $\xi$. Let $C_j$ contain $y_0+\xi$ and let $V$ be the direction space of its affine hull. Then
$$
                   \dim U^\perp+\dim V\le b .
$$
Take $M$ injective on $U^\perp\times V$. For probes with first coordinate in $y_0+U$, the parameters $w$ form a nonempty affine set $w_0+K$ where $K=(M_1 U^\perp)^\perp$. This follows from injectivity of $M_1$ on $U^\perp$.

If all these probes agreed, we would have $f(M_2^\top w+t)=0$ on this parameter set for every allowed $t$. Insert the inverse Walsh expansion and average after multiplying by $(-1)^{(M_2\xi)\cdot w}$. Only frequencies in the bucket
$$
                   H=\{v:M_2(v+\xi)\in M_1 U^\perp\}
$$
remain. Thus there would be integers $d_v$, the divided coefficients up to fixed signs, satisfying
$$
                \sum_{v\in H} d_v (-1)^{v\cdot t}=0
                       \qquad (|t|_{\rm Ham}\le a).
$$
The fixed signs are $(-1)^{M_2(v+\xi)\cdot w_0}$. Importantly $d_\xi$ is odd and $H$ intersects $y_0+C_j$ in just $\xi$, by the injectivity on $U^\perp\times V$.

The equalities imply $\sum_{v\in H}d_v\prod_{i\in J}v_i=0$ as **integers** for every $|J|\le a$. Expand $v_i=(1-(-1)^{v_i})/2$ and divide before passing to the binary field. Hence the same sums vanish modulo two against every binary polynomial of degree at most $a$. Use the polynomial singling out $C_j$, translated by $y_0$. It is one at $\xi$ and zero on the rest of the supported bucket. This contradicts oddness and proves the list property. A single map only had to preserve ranks for one part and the chosen flat.

## Turning discoveries into all the labels

First evaluate the whole list, keeping track of the differing cells. A single new changed cell suffices for the next step, even when it is found by another method.

* Read its column. Let $U'$ be all rows changing in that column. This is a union of entire parts. Take a row basis of the evaluation vectors of all squarefree monomials of degree at most $a$ on $U'$, over the binary field. In each part represented in $U'$ there is a basis representative. Otherwise the polynomial for that part would vanish on all basis rows and yet not on every row of $U'$.
* Read those representative rows fully. Their multipliers include every one in $U'$. For each pair of **distinct** recorded multipliers choose a column where they differ and read that column on $U'$. Every row in $U'$ now has a unique multiplier from the list, so we can store its complete rule. This learns all rows of each such multiplier, because the initial column changed everywhere with the same multiplier.

Let $K_0$ denote the known changed rows. If there is a remaining discrepancy in the list, repeat on it. Otherwise check whether the known actual rows span just the corresponding Walsh rows. For each recovered multiplier $\sigma$ with group of known indices $I$, compute
$$
                  1_I * 1_{\operatorname{supp}\widehat\sigma}
$$
by binary-group convolution, where $\widehat\sigma$ is its Walsh transform. Supports are exact. A positive count at $y$ says some known row has nonzero correlation with the Walsh row indexed by $y$. If $y\notin K_0$, that row **must** change by orthogonality of $A$. Read it and use any differing cell for the next step.

If all the tests above fail to locate another discrepancy, the known rows are in the corresponding Walsh span and have the same dimension. The remaining changed rows must be closed. They are perpendicular to that span and to the unchanged rows. A nonempty remainder would have a discrepancy in the original list by the lemma, which is impossible. This ends the algorithm.

There are at most $p$ successful steps, with only polynomially many in $m+1$ basis rows, columns, convolutions and full scans of the known data per step. The evaluation basis uses ordinary binary elimination. For each distinct multiplier including the trivial one, multiply the input by it, take a Walsh transform and keep the desired outputs. This gives a circuit of size $O((p+1)n(m+1))$ with the required [charged signing consequence](../kh-sprint-2026-12-19/h1/circuit.md#statement).

## Two useful boundaries

At order eight use the three pairs $\{0,1\}$, $\{2,3\}$, $\{4,5\}$ of binary frequencies. Map the first pair to the second, the second to the third and the third back to the first by adding $2,6,4$ respectively. Keep the last pair as given. This is a row permutation. Each changed group has one character multiplier. Any one of the three changes on its own duplicates two rows and fails orthogonality. A recovered first pair therefore forces another change, by exactly the convolution test. Here either the zero frequency or the added label can be chosen as the odd coefficient after division. For $\sigma\equiv-1$ only the zero frequency works.

There is no constant-degree separation conclusion just from having a small number of multipliers. For example let all the pairs $\{2j,2j+1\}$ be assigned signs $\pm1$ according to an arbitrary coloring of $j$, as row signs, and also exchange every pair. Both multipliers are nontrivial and all rows change. If $j$ is labeled by the product of its bits, the corresponding indicator on the full row set has binary degree $m-1$, by uniqueness of the squarefree expansion. These particular row permutations and signs are easy by other methods. The example concerns the separation hypothesis.

Conversely, in the single-switch case one need not have an affine **group** for the argument to be useful. If a nonempty set of Walsh rows $I$ is multiplied by one function $\sigma$, then orthogonality forces $I+v=I$ for each $v$ in its Walsh support. Thus $I$ is a union of cosets of their span $V$, and $\sigma$ is constant on cosets of $V^\perp$. Every nontrivial such change contains a rectangle of dimension $m$ in $2m$ bits, hit by the [affine-address corollary](../../drafts/rank-dispersers-and-hadamard-signing-v2.tex). One differing row and column then identify both factors. See the earlier [rank-one mechanism](../kh-sprint-2026-12-19/h1/rank2.md#2-the-hard-pivot-at-walsh). In the whole result the dephased binary rank is at most $m+p$, by adding at most $p$ outer products to the binary Walsh exponent table and dephasing by linear row and column operations. Thus for $p\le 2$ the [earlier charged theorem](../kh-sprint-2026-12-19/h1/rank2.md) already suffices. For polylogarithmic $p$ the [entropy argument](../kh-sprint-2026-12-19/h1/entropy.md) already gives near-linear probes with free search. Here the extra hypotheses give a charged algorithm even for larger $p$.

The unresolved issue for general tables is whether a cheap way of testing the residual spectrum survives when we have neither a reference group law nor a low-degree family separating the changed rows.
