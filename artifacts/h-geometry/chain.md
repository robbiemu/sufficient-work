# Discovering hidden affine blocks by Fourier saturation

Let $d=2^k$ and write the physical signs as $A[y,x]=(-1)^{f(y,x)}$ on two copies of $\mathbb F_2^k$. Use $Y$ for the row space, $X$ for the column space and $X^*$ for the linear functionals on columns. For $R\le Y$ and $Z\le X^*$ call the pair **compatible** when
$$
 \Delta_u^y\Delta_v^x f(y,x)=0\qquad
 (u\in R,\ v\in Z^\perp,\ y\in Y,\ x\in X),                     \tag{1}
$$
where $\Delta_u$ adds the values at an argument and its translate by $u$ modulo two. Thus on every rectangle of cosets of $R$ and $Z^\perp$ the sign matrix has rank one. We call a compatible pair **tight** if $\dim R=\dim Z$. This is equality in the area bound below.

**Promise.** The supplied raw sign Hadamard admits a nested chain of tight pairs from $(0,0)$ to $(Y,X^*)$, with each dimension increase at most a given $b\ge1$. None of the subspaces is supplied. Equivalently, in independent hidden affine coordinates there is a [sequence of stages on fresh digits](routes.md) with at most $b$ bits per digit and arbitrary local Hadamards depending on the spectator labels. Whole-axis signs are free. The subspaces describe the flags of suffixes of the two coordinate lists. We prove the equivalence below.

**Result.** Exact recovery costs $d\,2^{O(b)}\,\mathrm{poly}(k+1)$ scalar probes and word operations and produces a circuit of size $O(d(k+1)2^b)$. Thus for $2^b$ polylogarithmic in $d$ the [HS peak and time target](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) holds including all discovery and preparation. For selection alone one can always switch to the full scan for costly parameters. This extends the [binary proof](flags.md) to local matrices with no usable one-bit split.

## Why equality closes under taking sums

For each row direction $u$ put
$$
 V(u)=\{v:\Delta_u^y\Delta_v^x f=0\text{ everywhere}\},\qquad
 W(u)=V(u)^\perp\le X^* .
$$
This is a subspace condition since $V(u)$ is the common period space of the column functions $\Delta_u^y f(y,\cdot)$ as $y$ varies. The corresponding set of row directions $U(v)$ at fixed $v$ is also a subspace. Condition (1) means $W(u)\subseteq Z$ for every $u\in R$.

Take the $d$ functions $g_u(x)=A[u,x]A[0,x]$. They are an orthonormal basis under the mean inner product. Since $g_u$ is invariant under $V(u)$, its Walsh coefficients
$$
 c_{u,s}=d^{-1}\sum_x g_u(x)(-1)^{s(x)}
$$
vanish for $s\notin W(u)$. The matrix of coefficients is orthogonal. In particular
$$
 \sum_s c_{u,s}^2=1,\qquad \sum_u c_{u,s}^2=1.                     \tag{2}
$$
For a compatible pair all mass from $R$ is inside $Z$, so $|R|\le|Z|$. Equivalently a rank-one rectangle of this form has area at most $d$. At equality, **every row contributing to any frequency of $Z$ lies in $R$**. This reverse implication is the key to finding a split.

For two compatible pairs their componentwise intersection and their componentwise sum are compatible. For intersection use $W(u)$ on the common rows. For sum use the row subspaces $U(v)$ at every common period. If both pairs were tight, the dimension sum identity and the two area bounds force both new pairs to be tight as well.

## The information in a chain

In a basis adapted to the nested subspaces, order the blocks so that row directions of each suffix span $R$ and column functionals of that suffix span $Z$. One can choose these two bases independently because the dimension sequences agree. A fresh-digit network has (1) on every such suffix. Local stages before the suffix cannot see those row digits. The stages in the suffix cannot see column digits earlier than that suffix.

Conversely, write $F(y,x)$ for the exponent in these adapted coordinates. Starting with the zero row, change the row blocks one at a time in order. The change for block $(j+1,\ldots,l)$ depends only on
$$
 (y_{\le l},x_{>j}),\qquad l-j\le b,                              \tag{3}
$$
by (1) for the suffix starting at $j+1$. The changes telescope to $F(y,x)+F(0,x)$. This gives the form needed for the probe test. The actual construction of Hadamard stages from the chain follows from the split below. At known cuts one may take representatives with the deleted row bits zero. The arbitrary choices of coordinates or phases at a cut never need to be tested by enumerating bases.

## Learning every small $W(u)$ at once

Use [the project's affine addresses](../kh-sprint-2026-12-19/h1/dispersers.md). For $0\le i\le k$ generate a list $T_i$ hitting every consistent binary affine system of rank at most $i$ in $2^i\,\mathrm{poly}(k+1)$ operations. To test a proposed pair of directions $u,v$ it suffices to evaluate its double difference on
$$
 \bigcup_{i=0}^k T_i\times T_{k-\max(0,i-b)}.                       \tag{4}
$$
The cost including generation is $d\,2^b\,\mathrm{poly}(k+1)$. Indeed a double difference preserves the dependence lists (3). If the resulting function is nonzero and row-independent use $i=0$. Otherwise let $i$ be its last essential hidden row bit. Toggling that bit produces a nonzero difference independent of later row bits. Terms ending before $i$ cancel and any other term starts after a cut $j\ge i-b$, so the difference uses only column coordinates strictly after $\max(0,i-b)$. Realize the two witnessing row prefixes and the common column suffix on the indicated rectangle as in [the binary test](flags.md#hitting-an-unknown-sequence-of-cuts). This argument applies in the unknown affine coordinates.

For one fixed $v$, start with the whole candidate row space. Test its basis using (4). At a failure on column $x$ read the entire function $y\mapsto(-1)^{f(y,x)+f(y,x+v)}$ and intersect the candidate space with its periods. These are the row directions orthogonal to every frequency with a nonzero Walsh coefficient of that function. One fast Walsh transform and binary elimination suffice. Each failure strictly reduces dimension and preserves $U(v)$. If the basis passes, linearity gives all of $U(v)$. This costs at most a polynomial in $k+1$ times the cost of (4).

Do this only for $v\in T_{\min(k,b+1)}$. For every $u$ form
$$
 V_0(u)=\operatorname{span}\{v\text{ in that list}:u\in U(v)\}.
$$
It is contained in $V(u)$. If $\dim W(u)\le b$, every linear functional nonzero on $V(u)$ takes value one on a sampled member of $V(u)$, by adjoining one affine equation to the at most $b$ defining equations. Hence $V_0(u)=V(u)$ in this case. Retain just the rows with $\operatorname{codim}V_0(u)\le b$. These are exactly the rows with small $W(u)$ and their computed spaces are exact. This step avoids separately testing $d$ directions on $d$ whole columns.

For each retained $u$, evaluate $g_u$ on a linear transversal of $V(u)$ and perform a Walsh transform on the quotient, of size at most $2^b$. Map its frequencies back to $W(u)$ by the chosen quotient coordinates. The normalized coefficients agree with the original $c_{u,s}$, since each coset contributes its size times the representative value. Store lists of nonzero contributing rows for each frequency and the total squared mass contributed by retained rows there. The total list size is at most $d2^b$. Squared masses can all be stored with denominator $2^{2b}$, taking $O(k+1)$ bits when $b$ is capped at $k$.

## Finding a tight pair

Try each nonzero retained direction $u$ as a seed.

Start with $R=\langle u\rangle$.

1. Stop this seed if $\dim R>b$ or if any of its rows is unretained.
2. Compute $Z=\operatorname{span}\bigcup_{a\in R}W(a)$. Stop this seed if $\dim Z>b$.
3. At every $s\in Z$ require the recorded mass to be one. If it falls short or if any contributing list has more than $2^b$ entries, stop this seed. Otherwise add all contributing rows to the span $R$.
4. On any enlargement retain the new $R$ and repeat steps 1–4. If stable, return $(R,Z)$.

At stability the pair is compatible by construction. Equation (2) puts all mass of $R$ inside $Z$ and all mass of $Z$ inside $R$, hence $|R|=|Z|$. Conversely, if the seed belongs to a tight pair $(R_*,Z_*)$ of dimension at most $b$, every computed $R,Z$ stays inside $R_*,Z_*$ respectively. The reverse implication of (2) prevents any new contributor from leaving $R_*$. All its rows are retained. None of the stops can fire. The first positive step of the promised chain supplies a successful seed.

List lengths can be tested before scanning. Each seed therefore costs $2^{O(b)}\,\mathrm{poly}(k+1)$ operations including the spans, with at most $b$ strict dimension increases. Together with (4) and all the period cuts the bound at this node is $d\,2^{O(b)}\,\mathrm{poly}(k+1)$.

## Splitting and recursing

Take the tight pair just found, with $q=|R|=|Z|>1$. Choose any linear complement $C$ to $R$ in $Y$. Split the columns into the $q$ cosets $D$ of $Z^\perp$ and fix one $x_D$ in each. For each $y\in C$ read the order-$q$ sign matrix
$$
 L_y[u,D]= A[y+u,x_D]\,A[y,x_D],\qquad u\in R .
$$
The ratio is the same on the whole coset by (1). Each $L_y$ is Hadamard since two distinct original rows in this coset of $R$ are orthogonal and each $D$ contributes $d/q$ times the product of their ratio signs. Each $A[C,D]$ is an order-$d/q$ Hadamard too. For two columns in $D$ their products agree throughout each row coset, so their full inner product is $q$ times the restricted one. The original transform applies the children independently to the column pieces and then applies $L_y$ to the child outputs at each $y$. This also proves the stage interpretation when using the original chain, since the same suffix coordinates can be used in every child.

For a **different** tight pair found by the algorithm, take the componentwise sum of that pair with each member $(R_i,Z_i)$ of the hidden chain. The new chain starts at $(R,Z)$ and is tight by the dimension argument. Its dimension increments are at most the original increments. In each child take row directions $(R_i+R)\cap C$ and restrict the functionals $Z_i+Z$ to $Z^\perp$. Both dimensions drop by exactly $\dim R=\dim Z$. Their mixed differences vanish on the child by (1), also after choosing an affine origin in $D$. This gives the promised chain with the same gap bound on every child. In particular a successful seed need not recover any of the original hidden blocks.

At width one read the sign. Each nontrivial split costs $O(dq)$ extra probes and circuit size locally, and the child widths sum to the parent width. There are at most $k$ levels. The resulting circuit and [the circuit selector](../kh-sprint-2026-12-19/h1/circuit.md) give the stated charged time. Switching to the scan for selection gives up the compact recovery claim on that branch.

## A smallest gap in the binary argument

Let $y=(a,r)$ and $x=(c,t)$ with one bit $a,c$ and two-bit $r,t$. Let $P$ cycle the three nonzero two-bit vectors. It is linear and $I+P$ is invertible. Use
$$
 f((a,r),(c,t))=ac+\langle P^a r,t\rangle .
$$
This is two Walsh stages with a change of labels. For $u=(0,r')$ nonzero, $W(u)$ is spanned by $(0,r')$ and $(0,Pr')$, hence is the full two-bit frequency space on $t$. For a direction changing $a$, the dependence on $r$ through $I+P$ and the term $c$ force $W(u)=X^*$. Thus no dimension-one tight pair exists. With $b=2$, starting from one $(0,r')$ the Fourier step adds all the other $(0,r'')$ because their functions are precisely the characters at $(0,r'')$. This finds the two-bit split. The order-eight table itself is a row permutation of Walsh. The example shows how even an easy matrix can fail a one-bit test in its **physical** coordinates.

## Finite validation

Run `python3 -B artifacts/h-geometry/chain.py`. The width-eight example rules out a one-bit split and grows seed 2 to $\{0,2,4,6\}$ with gap bound two. At seed 37 the first four block-width lists $(2,2)$, $(2,2,2)$, $(3,3)$ and $(1,2,3)$ give 3, 3, 7 and 7 successful root seeds, respectively, with one distinct minimal split in each case. A fifth case $(2,1,1)$ has three successful seeds giving two distinct splits, of dimensions one and two. Both recurse successfully. The test applies independent affine relabelings and local signed permutations of Walsh. At each visited node it checks the learned spaces against all shifts, the Fourier masses against full sums, and the closures against an enumeration of tight pairs. It compares every reconstructed entry without calling the learning oracle again. It uses the finite Hamming-ball substitute from [the binary replay](flags.md#checks-and-limits) and explicit enumeration. Neither the large affine-address generator nor the asymptotic work bound is tested this way.
