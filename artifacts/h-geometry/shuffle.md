# A binary network with arbitrary column order

In [the affine recovery problem](flags.md), keep unknown affine coordinates $Y$ for the physical rows but allow $X$ to be **any bijection** of the physical columns with the $k$-bit strings. Thus the order is $d=2^k$ and the negative-sign bit is
$$
 f(y,x)=r(y)+c(x)+Y\cdot X+\sum_{i=1}^{k-1}g_i(Y_{\le i},X_{>i}).
$$
Suppose the occupied cuts lie in some interval $[a,b]$ with $b-a\le h$. Only the bound $h$ is supplied. Deterministic reconstruction costs $d\,2^h\,\mathrm{poly}(k+1)$ probes and word operations. In particular if $2^h$ is polylogarithmic in $d$, the [HS target](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) holds for any bank with setup charged. A fixed nonadaptive probe set can require quadratic size even just to find one usable physical row direction with a single occupied cut.

The two conclusions concern **discovery**. The nonadaptive obstruction below uses matrices with exactly the same feasible masks. The [two-](../kh-sprint-2026-12-19/h1/two-walsh.md) and [three-stage results](../kh-sprint-2026-12-19/h1/three-walsh.md) allow arbitrary signed permutations on both sides. Two occupied cuts, regardless of their distance, fit the latter by grouping the coordinates before, between and after the cuts. Here the intermediate bits can interact at every cut inside the interval. We make no assertion of strict separation from every alternative presentation.

## Using the observed labels

Dephase at the two physical origins as in [the binary algorithm](flags.md#finding-a-split), writing $M(y,x)$ for the resulting bit. We may translate both hidden origins to zero. The new $Y$ is linear, $X$ is a bijection fixing zero, and the mixed part of each cut survives on its old coordinates. We take each cut to vanish when either argument is zero. Compute for **every column** the physical linear form $\lambda_x$ with
$$
 \lambda_x(e_j)=M(e_j,x)
$$
on the $k$ row unit vectors. This interpolation costs $kd$ probes after the anchors. It need not predict other entries. The labels can even repeat.

Fix a true interval $[a,b]$. For any one class of columns with $X_{>a}$ fixed, the differences of their dephased columns are exactly the functions $Y_{\le a}\cdot z$ for the $2^a$ choices of $z$. Consequently their labels fill one affine coset of the span of the first $a$ hidden row forms. This conclusion is within a class. Labels from different classes may occupy the very same coset.

Use the [project's lists](../kh-sprint-2026-12-19/h1/dispersers.md) $T_i$ of size and construction cost $2^i\mathrm{poly}(k+1)$ meeting every consistent affine system of rank at most $i$, now also on the dual of the physical row space. For a proposed $a$, take a translate of $T_{k-a}$ on that dual. Every translate meets each of the true cosets just described for the correct $a$. Keep **all** physical columns with labels in the translate. The average number kept over translations is $|T_{k-a}|$, by counting each physical column separately. Choose a minimizing translation. All counts are the binary group convolution of the label multiplicities and the set indicator, found in $O(d(k+1))$ word operations by Walsh transforms. The unnormalized integer intermediates have $O(k+1)$ bits. Deduplicate the list before this step.

For a proposed row shift $v$ test
$$
 D_v(y,x)=M(y+v,x)+M(y,x)+M(v,x)=0
$$
on those columns and all $y$ in $T_b$. The bilinear term cancels, leaving a function only of $Y_{\le b},X_{>a}$. The row list realizes every such prefix and the retained columns every such suffix. Thus the test is exact. Use the union of tests over all $0\le a\le b\le k$ with $b-a\le h$ when the interval is unknown. No valid shift can be lost by an extra test. Trivial end cuts cover the case of no interactions. The bound per test before polynomial factors is $2^b 2^{k-a}=d2^{b-a}$.

As in [the affine case](flags.md#finding-a-split), start with all row directions. Test a basis, and at any failure read the witnessing column in full and intersect with its space of shifts having constant difference. Take the annihilator of differences from one supported Walsh frequency to all others. Each failure lowers dimension, and a surviving basis generates exactly the true shift space by composition. The preimage of the last hidden unit always survives. **Omit the column-linearity test** in the affine algorithm.

## Recursion

For any nonzero surviving $v$ let $j$ be the first nonzero position of $Y(v)$. Then
$$
 M(v,x)=X_j+H(X_{>j}).
$$
The function $H$ may be nonlinear. Read this entire row and split the columns by its value $\tau$. Each half has size $d/2$, with the remaining hidden bits giving a bijection in whatever physical order the algorithm keeps. Take a linear complement of $v$ for row representatives. Replacing that complement by the theoretical representatives $Y_j=0$ is a linear change of labels and a row sign on each half, by $D_v=0$ and the anchor signs. Delete $Y_j$ and substitute $X_j=\tau+H(X_{>j})$. Earlier cuts still involve only column bits after their cut. Each index $i$ becomes $i-1_{\{i\ge j\}}$. Combining coincident cuts and absorbing end terms cannot increase the width of the interval. It is important here that the ordered hidden bits need only exist.

Recurse on both raw submatrices, reading the single sign at width one. One addition and subtraction per output pair, with the stored signs, recover the original action. At each depth the widths sum to $d$. This gives the stated total discovery bound and a circuit of size $O(d(k+1))$. The [weighted composition](../kh-sprint-2026-12-19/h1/compact.md) gives shared signs and all outputs in a further $O(md(k+1))$ exact-real operations.

## A fixed set of probes can miss the only direction

For each fixed $0\le c<1/5$ and all sufficiently large powers of two $d$, let $Q$ be any fixed set of at most $cd^2$ sign probes. There exist two tables as above agreeing on $Q$, each with one occupied cut, whose only nonzero valid shifts differ.

Let $L$ be the rows with at most $d/4$ probes each. There are at least $(1-4c)d$ of them and their mean probe count is at most $cd$. Draw three rows $a,b,b'$ independently uniformly from $L$. Let $P,P'$ be the sets of columns hit in at least one row of the respective pairs $(a,b),(a,b')$. Each contains at most $d/2$ columns and their union contains at most $3d/4$. At a column queried in a fraction $u$ of $L$, the probability it lies in both sets is $u+(1-u)u^2\le 5u/4$. Hence
$$
 \mathbb E|P\cap P'|\le 5cd/4 <d/4.
$$
By Markov the probability of intersection at most $d/4$ is bounded below by a positive constant. Collisions of the three rows cost at most $3/|L|$, so take a distinct triple satisfying all the bounds.

The complements of $P,P'$ each have size at least $d/2$, their intersection at least $d/4$ and their union at least $3d/4$. Choose a common quarter from the intersection and then a disjoint private quarter from each remaining set. For this last choice take elements outside the other set first. Each set has at least a quarter left and together they have at least a half. The resulting halves $C,C'$ intersect in exactly a quarter.

Set $v=a+b$ and $w=a+b'$ in physical binary labels. These directions are independent. Choose a single permutation $X$ of the columns so that $C$ is $v\cdot X=1$ and $C'$ is $w\cdot X=1$, possible from the four equal counts. In the baseline $y\cdot X$ transpose the two rows $a,b$ for the first table and $a,b'$ for the second. The first change adds
$$
 1_{\{a,b\}}(y)\,(v\cdot X)
$$
and is invisible on $Q$. Use row coordinates with last direction $v$ and contragredient column coordinates. Then the indicator depends only on the first $k-1$ row bits and the second factor is the last column bit. This is a single cut. The same reasoning holds for $w$.

The nonzero shift $v$ works in the first table. Any other nonzero shift changes the pair indicator at exactly four rows, giving a nonconstant row difference for $d>4$. The column factor takes both values, so dephasing cannot erase the defect on every column. The second table has only $w$. Thus no common output direction exists. This also obstructs exact nonadaptive reconstruction, even though swapping rows preserves the peak of **every** mask. It gives no such lower bound on HS.

## Three finite checks

Run `python3 -B artifacts/h-geometry/shuffle.py`. The replay uses Hamming balls, enumerates shifts and translates, and checks all entries independently of the probes. Seed 37 gives 114 successful root splits over 20 fixtures of two to five bits. The following small checks isolate the assumptions.

* At four bits take the columns of the row map to be $1,2,4,15$ in low-bit-first notation and add $Y_1Y_2X_4$ at cut two. Each even-weight label occurs twice. The untranslated radius-two set costs 14 physical columns. A cheapest translate costs eight.
* At eight bits take $Y=y$, add $y_1 y_2 y_3 y_4 X_5 X_6 X_7 X_8$, and put all 16 suffix-$1111$ columns on the first 16 physical labels of weight at least six. The old physical rectangles from [the binary replay](flags.py) all miss the defect for $v=e_1$. Its witness needs at least three row bits and six physical column bits. The new set catches it. One witness is $(y,x)=(14,63)$.
* At three bits transpose rows $(2,3)$ or $(4,6)$ of Walsh. The two tables agree on 48 specified probes, yet their only nonzero shifts are 1 and 2 respectively. This illustrates the mechanism for one probe set. The counting argument above concerns **every** sufficiently small fixed set.

The full recovery checks include all three splits of the first example and the two transposition splits. Children use only the gap bound. At eight bits the test checks detection alone. The script does not implement the asymptotic list generator, Walsh convolution or Fourier cuts.
