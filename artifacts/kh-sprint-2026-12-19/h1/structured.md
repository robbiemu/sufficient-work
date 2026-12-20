# Deterministic peak selection from hidden affine blocks

This extends the [Walsh block invariant](../../../records/852b8a05-807e-4fe6-af7b-530d90115d07.md) and the [prefix comparison](../../../lean/WalshSigns/Prefix.lean). The Lean theorems cover the Walsh case. The target is [Sao et al., Theorem 7.1](https://arxiv.org/html/2609.05641v1#S7) and [Open Problem 2](https://arxiv.org/html/2609.05641v1#S10), as scoped by [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).

## Statement for dense random access

Let $d=2^k$, $m\ge1$, and $R=\sqrt d\,H$ for a supplied normalized real Hadamard matrix $H$. Read individual entries in unit time. Remove the row and column signs by writing
$$
R_{tj}=\rho_t\sigma_j(-1)^{M_{tj}},\qquad
\rho_t=R_{t0}R_{00},\qquad \sigma_j=R_{0j}.
$$
Here $M$ is binary, its first row and column are zero, and one read recovers one bit after the first row and column have been read. Orthogonality gives distinct columns even modulo negation. Let $S=\{M_{:j}\}\subseteq\mathbb F_2^d$.

Assume that $S$ is the disjoint union of at most a fixed $q$ affine subspaces. Their partition, directions, dimensions and locations are all unknown. This promise is invariant under signed permutations of both axes. Signs cancel on dephasing. Changing the reference column translates all bit vectors by a common column, and changing the reference row applies $v\mapsto v+v_t\mathbf1$. The latter map is injective on the old reference hyperplane, which excludes the all-ones vector. With coordinate permutations these operations preserve disjoint affine pieces. Then a deterministic algorithm reads $O_q(d(1+k)^q)$ entries and uses $O_q(md(1+k)^{2q^2+4})$ operations in the exact-real model with unit-cost bit operations and ordinary indexed access. It returns one mask and all $H\operatorname{diag}(s)x_i$ for any fixed bank, with
$$
\|H\operatorname{diag}(s)x_i\|_\infty
\le \|x_i\|_2\min\{1,\sqrt{2\log(2md)/d}\}.
$$
The exponent is conservative. All searches below can break ties by index. Verification of the $md$ computed outputs against the bound costs another $O(md)$ operations. The algorithm assumes the promise. Matching a recovered representation against every explicit input entry would cost a separate $O_q(d^2\operatorname{polylog} d)$ check. No full scan, supplied partition, precomputed transform, or randomness is required under this promise.

## 1. Recover a compact *linear* image of the true columns

Write the hidden flats as $A_b=a_b+U_b$. Their linear span has dimension at most $q(k+1)$, by summing dimension plus one for each. Starting with no sampled rows, label each column by its bits on the sampled rows. While two columns have the same label, read them both completely and find an output where they differ. Read this new row completely. It is independent of the old sampled rows over $\mathbb F_2$ as it separates a pair they do not. This takes at most $q(k+1)$ iterations. Equality and collisions of short labels can be checked with a binary trie or sorting. Write $p_j$ for the resulting label of column $j$.

The projection to these labels is injective on $S$ but might fail on its span. The projected flats are disjoint and retain their dimensions, because within each flat even one kernel direction would give a collision. Consequently each true row of $M$, viewed as a function on labels, is affine on each projected flat. The inverse projection on each projected flat is affine and an affine function there extends to the entire label space by extending a basis.

Two disjoint affine flats over $\mathbb F_2$ admit an affine separator equal to one on one flat and zero on the other. Indeed the difference of their offsets is outside the sum of their directions. Choose a linear functional vanishing on that sum and nonzero on the offset difference, then adjust its constant. For each flat multiply its at most $q-1$ separators by its affine row formula, then sum over flats. Thus every row function, restricted to the labels, is a multilinear polynomial of degree at most $q$, reducing $z^2$ to $z$.

Evaluate all degree-at-most-$q$ squarefree monomials, including the constant, at every label. This is an $L_0\times d$ binary array with $L_0=O_q((1+k)^q)$. Select a column basis of this array by elimination and express every evaluation column in that basis. Read only the corresponding original $M$ columns in full. By the polynomial representation the same coefficients express every original column using those read columns. Select independent output rows on the read columns. These rows span all output rows on all $d$ columns because the expressions above hold for every row. Project to them to obtain an injective linear image on the **whole** column span. Use these coordinates for the rest of the proof. Their number $r$ is at most $q(k+1)$. Store also the map $D:\mathbb F_2^r\to\mathbb F_2^d$ lifting a compact column to its original column, obtained by expressing every row in the selected row basis using the read columns. Rectangular binary elimination here costs $O(dL_0^2)$ up to a polynomial in $1+k$ for label handling.

## 2. Cover the compact set by a constant number of moderately larger flats

Continue writing $S,A_b,U_b$ for their true compact images. The smallest hidden flat has at least $d/2^{q-1}$ points. Indeed the powers of two summing to $2^k$ can be merged in equal pairs until one remains, since the least size has even multiplicity whenever more than one summand remains. Each leaf has depth at most $q-1$ in this binary tree.

Choose $T\subseteq S$ by taking a column basis for degree-at-most-$q$ monomial evaluations on the compact coordinates. In particular any such polynomial vanishing on $T$ vanishes on $S$. For each $b$, $T\cap A_b$ affinely spans $A_b$. Otherwise an affine form vanishes on that intersection and equals one at some missing point of $A_b$. Its product with the separators isolating $A_b$ contradicts the evaluation property.

Let
$$
\Delta=T+T,\qquad
V_x=\operatorname{span}\{\delta\in\Delta\mid x+\delta\in S\}.
$$
Compute $V_x$ for every $x\in S$ by deterministic dictionary membership and binary elimination. For every $x\in A_b$, $U_b\subseteq V_x$, since all pair sums within $T\cap A_b$ are accepted and span $U_b$. Thus $x+V_x$ contains the whole hidden flat containing $x$.

Set $L=\lceil\log_2(2q|\Delta|)\rceil$ and $K=k+q(L+q)$. For each $b$, at least half the points $x\in A_b$ have $\dim V_x\le K$. To see this, call $c$ far if $\dim U_b-\dim(U_b\cap U_c)>L$. For fixed $\delta$, the points in $A_b$ with $x+\delta\in A_c$ form either the empty set or a coset of $U_b\cap U_c$. A far $c$ therefore accounts for a fraction at most $2^{-L}$. Taking a union over $c,\delta$ costs at most half. For every remaining $x$, every accepted $\delta$ lies in
$$
U_b+\sum_{c\ {\rm not\ far}}(U_c+\operatorname{span}\{a_c+a_b\}).
$$
Each such $c$ adds at most $L+q$ dimensions since $\dim U_c-\dim U_b\le q-1$. This proves the assertion by counting, with no sampling in the algorithm.

Greedily choose any uncovered $x$ with $\dim V_x\le K$ and mark $S\cap(x+V_x)$ covered. At most $q$ steps occur since the entire original piece of $x$ is newly completed. When no such $x$ remains, at least half of each $A_b$ is covered. One chosen flat then meets $A_b$ on at least $1/(2q)$ of its points. Every coset of that same direction that meets $A_b$ has the same intersection size, at least $d/(q2^q)$. For each chosen direction group all points of $S$ by quotient coordinates and retain every coset with at least $d/(q2^q)$ observed points. There are at most $q2^q$ per direction. These cosets cover $S$ and have dimension at most $K$. Assign overlaps to the first containing coset and omit empty blocks. Computing $\Delta$ and all $V_x$ requires $O_q(d(1+k)^{2q+3})$ operations using a binary trie. The number of retained cosets is at most $q^2 2^q$. Since $|\Delta|=O_q((1+k)^{2q})$, we have $2^K=O_q(d(1+k)^{2q^2})$.

### Simpler second stage for two hidden blocks

If $q=2$, rank $r\le k+1$ needs just one padded block of length at most $2d$. Otherwise write $S=A\sqcup B$, $A=a+U$ and $B=b+V$, both of size $d/2$, choosing $a=0\in S$ by relabeling. Then $r=1+\dim(U+V)$ and $|U\cap V|\le d/8$. A basis selected from $S$ must contain some $\delta\in U\setminus V$ because $B$ and $U\cap V$ lie in $\operatorname{span}(B)$ of dimension $k<r$. For each basis vector compute $|S\cap(S+\delta)|$. For $\delta\in U\setminus V$ this is $d/2$, and the intersection is exactly $A$. For $\delta\in U\cap V$ it is $d$, and for $\delta\in B$ it is $2|U\cap V|$ since only cross-pairs are possible. Thus one test of size $d/2$ recovers the partition. This uses only $O(k)$ translations and allows $O(md(1+k))$ real operations after setup. Binary elimination on degree-two evaluations costs $O(d(1+k)^4)$ in a straightforward implementation.

## 3. Select signs with an exact cost for compact input

More generally, suppose columns partition into $B$ blocks and for each block $b$ the supplied signs have the form
$$
R_{tj}=\epsilon_{bt}\sigma_j(-1)^{\ell_{bt}\cdot v_j},\qquad j\in b,
$$
with $v_j,\ell_{bt}\in\mathbb F_2^{r_b}$ and $v_j$ distinct within each block. No uniformity or injectivity of the output labels $\ell_{bt}$ is needed. Put $N_b=2^{r_b}$. Each affine cover from step 2 supplies such a factorization. For a flat $a+W$ with basis matrix $F$ for $W$, express its assigned compact columns as $a+Fv_j$. Then $\ell_{bt}$ is row $t$ of $DF$ and $\epsilon_{bt}=\rho_t(-1)^{(Da)_t}$. Reading the description costs $O(\sum_b(d+|b|)(1+r_b))$ bit operations, and deriving it from the compact coordinates costs $O_q(d(1+k)^3)$ in step 2's setting.

Normalize once by the **entire** input row, $u_{ij}=x_{ij}/\|x_i\|_2$, taking zero on a zero row. Set $\lambda=\sqrt{2\log(2md)}$ and $C(z)=\cosh(\lambda z)$. Store normalized running sums $Z_{it}$ over completed blocks, initially zero. Maintain
$$
P=\sum_i \left(d^{-1}\sum_t C(Z_{it})\right)
\prod_{j\ {\rm unprocessed}} C(u_{ij}).
$$
Initially $P\le m\exp(\lambda^2/2)$ by $\log\cosh z\le z^2/2$ and row energy at most one.

For the next block write $F_i$ for the product over all columns still unprocessed *after* this block. Write $w_i=F_i\,d^{-1}\sum_t C(Z_{it})$. Place $u_{ij}$ at index $v_j$ of a length-$N_b$ array and pad by zero. Run the unnormalized-input Walsh block selector with weights $w_i$. It returns a shared sign $h_v$ and
$$
Q_i(a)=\sum_{j\in b} h_{v_j}(-1)^{a\cdot v_j}u_{ij},\qquad
\sum_i w_i N_b^{-1}\sum_a C(Q_i(a))\le
\sum_i w_i\prod_{j\in b} C(u_{ij})=P.
$$
This is the raw block inequality select_moment_le, before the full Walsh wrapper normalizes a row. For completeness each binary merge replaces child arrays $p,q$ by $p(t)\pm q(t+u)$ by modulating the second child's input signs by a character. Its mean $C$ is the mean of $C(p(t))C(q(t+u))$. Averaging over shifts gives the product of the two child means. With row weights times all outside child means, a shift no worse than this average preserves the product invariant. Positive products and divisions maintain the outside factors in constant work per row per merge.

For the new *outer* shift choose $a$ using the arrays
$$
A_i(v)=\sum_{t:\ell_{bt}=v} C(Z_{it}),\qquad B_i(v)=C(Q_i(v)).
$$
With weights $F_i$ choose $a$ so that the score
$$
\frac1d\sum_i F_i\sum_v A_i(v) B_i(v+a)
$$
is no larger than its average over $a$, which is exactly the left side of the preceding inequality. Both the inner and outer shift searches use the same prefix computation. For two arrays of length $2^r$, conditioning on the first $p$ shift bits $u$ gives mean correlation $2^{-p}\sum_c \bar A(c)\bar B(c+u)$, with the bars denoting means of prefix cells. The remaining suffix shift pairs suffixes uniformly. Cache the cell means bottom up, compare both next bits by weighted score and take the smaller. The total number of visited cells is geometric, giving $O(m2^r)$ operations per search. Fixed positive constants converting mean correlation to the displayed score do not affect comparisons.

Choose one global sign $g\in\{\pm1\}$ by evaluating
$$
d^{-1}\sum_i F_i\sum_t C(Z_{it}+g\epsilon_{bt}Q_i(\ell_{bt}+a))
$$
for the two signs. Their average is the preceding score by the cosh addition identity. Choose the smaller, update $Z$ by this increment and return $s_j=\sigma_j g h_{v_j}(-1)^{a\cdot v_j}$ on this block. This makes $P$ nonincreasing, including when the output labels repeat or some signs are negative. At the end $Z_{it}=\sum_j R_{tj}s_j u_{ij}$. An entry exceeding $\lambda$ in absolute value would contribute more than $e^{\lambda^2}/(2d)=m e^{\lambda^2/2}$ to $P$. Cauchy–Schwarz also gives $\sqrt d$. Multiplying by the original row norm divided by $\sqrt d$ returns the claimed outputs, including zeros.

The exact-real selection and transformation cost is $O(m[dB+\sum_b N_b(1+r_b)])$. The $dB$ term charges bucketing, both signs and actual updates. Suffix products cost $O(md)$ by a backward pass or running divisions. A streaming implementation needs $O(m[d+\max_b N_b])$ real slots plus the representation. Individual label operations, power-of-two array addressing and mask assembly cost at most a further polylogarithmic factor if charged by bit. A separately recomputed transform using the same factorization, followed by a peak test, also fits the operation bound. These are exact-real bounds with unit-cost elementary operations including cosh or exp, comparisons, logarithm and square root for setup, as in the Walsh model.

## Examples and boundaries

For $n=2^h$ and any permutation $P$ of the Walsh row labels, use $R$ with rows $(W_t,gW_{P(t)})$ for all $t\in\mathbb F_2^h$, $g=\pm1$. Here $W$ is the unnormalized Walsh matrix. Rows are orthogonal by direct inner products. Each half of the columns forms a full affine flat after dephasing. At $n=8$, swapping labels $1,2$ and fixing all others gives dephased binary rank five, exceeding the rank four of Walsh order 16. More explicitly the product of rows $(0,+),(1,+),(4,+)$ starts with $W_5$ and ends with $W_6$, so it is not a signed row. Walsh closure under triple products up to sign survives all signed permutations.

For $h\ge5$ one can force rank $2h+1=2k-1$. Reserve zero and all basis vectors. For each coordinate $j$ swap one unused pair $t,t+e_j$, leaving all other points fixed. There are $2^{h-1}$ disjoint candidate pairs per coordinate and at most $h+1+2(h-1)<2^{h-1}$ forbidden points. The vectors $(t,P(t))$ span both copies of $\mathbb F_2^h$, since they include all diagonal basis pairs and the swapped pairs give $(0,e_j)$ after subtracting the diagonal. The independent final sign $g$ adds one dimension. Indeed each binary row is the injective linear encoding $(t,P(t),b)\mapsto ((t\cdot x)_x,(P(t)\cdot y+b)_y)$ where $g=(-1)^b$. A single rank-based padding would take $2^{2k-1}=d^2/2$ slots here. The two-block algorithm avoids that cost.

The class is limited. A union of at most $q$ flats has rank at most $q(k+1)$. A concrete family above every such fixed bound is obtained by composing many independent Walsh pieces as follows. Take even $h\ge6$ and split $t\in\mathbb F_2^h$ into two halves $(a,b)$ of length $h/2$. For every pair $i<j$ of first-half coordinates choose a permutation $P_{ij}(a,b)=(a,b+e_1 a_i a_j)$, and include identity permutations to fill $p$ blocks, where $p$ is the least power of two strictly above the number of pairs. In block $l$ place $(-1)^{u\cdot l} W_{P_l(t)}$ in row $(t,u)$, $u\in\mathbb F_2^{\log_2 p}$. Distinct $t$ imply orthogonality within every block. For equal $t$ and distinct $u$ the outer Walsh sum is zero. With the first block the identity the matrix is already dephased. The column for the first coordinate of $b$ in block $ij$ encodes the Boolean function $b_1+a_i a_j+u\cdot l$. Those columns are linearly independent by the distinct quadratic monomials. The rank grows as $\Omega(h^2)$ while $\log_2 d=h+O(\log h)$. This separates the fixed-$q$ dense promise from the general question even though the supplied partition variant can still handle that example.

Nothing here proves the arbitrary-matrix H1 criterion or an actual low-bit H2 guarantee. The exact arithmetic model does not provide a finite-precision timing result.
