# Two cyclic words for the two extension problems

Work on the group $D$ of nonzero squares, of odd order $(q-1)/2$ for a field of order $q\equiv3\bmod4$. The search costs below concern the [marked prime promise](ratio-levels.md). Write
$$
 g(u)=\chi(1+u),\qquad h(u)=\chi(u-1)\quad(u\ne1),\qquad h(1)=-1,
 \qquad C_f(S)=\sum_{u\in D}\prod_{a\in S}f(u/a).
$$
Here $g$ is defined also at 1. For $S\subset D$ write $P(S)=W(S)$ and $M(S)=W(\{0\}\cup S)$ for restored row products. Odd moments can always be made even by adjoining the border. For nonempty $S$,
$$
 P(S)+M(S)=2(1+C_h(S)),\qquad
 P(S)-M(S)=2(-1)^{|S|}(1+C_g(S)).                              \tag{1}
$$
The first sum keeps the border and the square columns. At a column $u$ in $D$, row $a$ has value $h(u/a)$ including the diagonal. The difference keeps column zero, where all these rows are negative, and columns $-u$, where row $a$ has value $-g(u/a)$. This proves (1) exactly.

## A complementary pair

Both words sum to $-1$ by (1) on a singleton. For a distinct pair $S$, orthogonality gives $C_g(S)+C_h(S)=-2$, and $M(S)=2(1+C_h(S))$. With $\widehat f(\psi)=\sum_{u\in D}f(u)\psi(u)$, the two squared Fourier magnitudes therefore sum to $q+1$ on every nontrivial character. Indeed sum the autocorrelations over the ratio against $\psi$, using the diagonal value $2|D|$. Inversion fixes $g$ and negates $h$ away from 1. Thus $G=\widehat g$ is real, $\widehat h=-1+iH$ for real $H$, and
$$
                            G^2+H^2=q
$$
on each such character. This is a periodic pair with constant off-peak **sum** of $-2$. The zero off-peak identity of Golay pairs is stronger.

## Signed ties are a condition on the symmetric word alone

Consider a [signed child collision](ratio-levels.md#the-collision-being-counted) with $s$ common finite anchors and the common border, with children $z,w$ ordered by $T_{zw}=1$. At any common mark $i$, $T_{zi}=T_{wi}$. Send $(z,w,i)$ to $(\infty,0,1)$ by [square-determinant transport](border.md#changing-which-row-plays-infinity). This is allowed because $T_{zw}T_{zi}T_{wi}=1$. The row signs at $z,w$ are both $+1$ and every common mark becomes a nonzero square. All even tests comparing the children are preserved. The remaining common freedom when $i$ is unspecified is multiplication by a square.

Consequently ties through four are **exactly**
$$
                      C_g(S)=-1 \quad\text{for each common triple } S.
$$
Full ties require this for **every odd** common subset. Equivalently the rows $a$ on the columns $\{0\}\cup(-D)$ have a pattern histogram invariant under negating all bits, by Walsh inversion. These conditions characterize the ties. They impose no particular prescribed values on the moments of one branch. Conversely any distinct common squares meeting the tests give a signed tie after returning any one common mark to the border. The switches on the children agree and a further square-affine normalization can put the two designated finite anchors in the required order.

For a transitive triple of common squares (ordered by square differences), call it admissible if $C_g=-1$. Count admissible triples up to common square scaling. Normalize the ordered triple to $(\infty,0,1)$ by a square-determinant projectivity. The two distinguished marks become exactly an oriented pair $x,y$ in [one positive list](supported.md). Conversely every such pair gives an admissible triple by exchanging frames. These are bijections since a transitive triple has a unique order, and specifying the images of three points fixes a projectivity. Scale the triple to $(1,a,b)$ in transitive order. The map
$$
 F(u)=\frac{(u-a)(b-1)}{(u-1)(b-a)}
$$
gives $x=(b-1)/(b-a)$ and $y=ax$. The switches are positive on the ordered triple and negative on both children, so $t=-P(S)=-1-C_h(S)$. Conversely $a=y/x$ and $b=(y-1)/(x-1)$, with $a-1,b-1,b-a$ all squares. In particular **the three ratios are simply $a,b,b/a$**.

For an admissible triple let $w$ be the number of further squares, distinct from these three, making **all four triples** admissible in the sense of the $C_g$ test alone, without a transitivity requirement on the added triples. This is exactly the [individual witness count](supported.md#a-smaller-quantity). The three new equalities are the other three triples, and membership in $D$ is precisely the sign condition. Put
$$
                 R_j=\sum_{\text{admissible transitive triples}/D}(w)_j,\qquad
                 (w)_j=w(w-1)\cdots(w-j+1).
$$
For each fixed signed history and position names choose just one transitive triple of common marks, which exists on four or more marks. Its orientation is known from the guess. There are at most $(w)_{s-2}$ choices of the remaining named marks even before testing them together. Thus $B_4\le R_2$ and $B_5\le R_3$. Under full identification on $k=7$ or $8$ finite rows the initial work is at most
$$
             \widetilde O(q+R_2+[k=8]R_3).
$$
Equivalently $d_{t,j}(a)$ counts just those possible $b$ at level $t$ with at least $j$ further squares. The ratio method takes powers of a count at fixed $a$. The present bound takes falling factorials of the number of further squares at fixed $(a,b)$. One may restrict each sum to the appropriate transported level or take the better of this and the [ratio bound](supported.md). A near-linear upper bound on the unrestricted sums would need only a property of the single symmetric word $g$.

## The other sign of the test

For the four-square condition in [the six-cycle reduction](orbits/many.md), write $v$ for its common triple moment away from zero. Its equations on four distinct squares read
$$
 C_h(ij)=t/2-1,\qquad C_h(ijk)=-1,\qquad C_g(ijk)=-1-v
$$
on all pairs and triples, by (1), with $(t,v)\ne(0,0)$. Transitivity, distinct directed ratios and distinct projective orbits are still required. The two problems pick **different words** for the triple test. When $v=0$ the four common squares would give a signed tie as well, now on three finite anchors plus the border. The two-moment Fourier identity alone gives no estimate here for simultaneous triple equalities.

## Counting unordered complements

For $s=4$ the remaining two marks have a known order in the tournament. Each unordered pair of witnesses therefore gives at most one assignment. For $s=5$ the tournament on six common marks has at least twelve transitive triples, by summing $\binom{d_i}2$ on outdegrees of sum 15 and minimizing by balancing them. There are only ten pairs of complementary triples. Thus one can choose a transitive triple with transitive complement. Their orders are specified in advance by the guess.

Encode the first triple up to scaling and the unordered set of remaining witnesses. This recovers the second triple by its transitive order. Interchanging the roles of the two triples gives a second encoding, even in the union over all collisions for the fixed guess. These images are disjoint. The direction between the first elements of the two ordered triples is reversed, while the normalized configuration determines that direction. This proves
$$
               2 B_4\le R_2,\qquad 12 B_5\le R_3.
$$
Writing $R_j(t)$ for the corresponding restricted sum, one has $2B_4\le R_2(t)$ at the chosen level and $6B_5\le\min\{R_3(t),R_3(t')\}$ for the two levels, with $12B_5\le R_3(t)$ when they coincide.

For a sufficient estimate in terms of $g$ alone, omit the transitivity condition and sum over all ordered $a,b$ with $1,a,b$ distinct squares and $C_g(1,a,b)=-1$. This sum of $(w)_j$ dominates $6R_j$. Each transitive triple supplies six normalized orders, distinct because a scaling preserving the triple must preserve its unique order. This does not assume the same property for cyclic triples.

## How to measure it

Index the cyclic square group by exponents. Let $S_i$ be the mask of exponents $j$ making the triple at exponents $0,i,j$ distinct with $C_g=-1$. The further squares for this triple have mask
$$
               S_i\cap S_j\cap(i+S_{j-i}).
$$
The first two factors check triples using the first square. The third translates the remaining triple to start at exponent zero. This gives [a direct independent calculation](cyclic.py) from shifts. It recovers every column of the [ratio table](supported.txt) at the six smaller fields, without a Legendre trace lookup. Values below are sums over levels.

| $p$ | $R_2$ | $R_3$ | Largest $w$ |
|---:|---:|---:|---:|
| 31 | 10 | 0 | 2 |
| 127 | 120 | 96 | 4 |
| 191 | 460 | 696 | 5 |
| 1031 | 2160 | 1788 | 5 |
| 4091 | 7764 | 4872 | 5 |
| 8191 | 7756 | 2868 | 5 |
| 524287 | 86286 | 5052 | 4 |

The last line follows from the full table. On each level let $A_i$ count oriented pairs with $w\ge i$, and let $E=\sum w-A_1-A_2-A_3$. This counts witnesses beyond the third, with multiplicity. At 524287 each level has $E=0$ or $1$. The latter occurs at $\pm232,\pm632,\pm824,\pm1112,\pm1128$. Thus exactly ten pairs have four witnesses, and none have more. The two sums on a level are $2A_2+4A_3+6E$ and $6A_3+18E$. Both maxima occur at $\pm232$ with 1832 and 102, giving bounds 916 and 17 on the two collision widths before joint tests. At 131071 some excesses exceed one, so these formulas cannot be inferred directly from the retained table.

At 31, $(1,10,19)$ corresponds to the [two individually successful marks](supported.md#what-the-filter-removes) for $(x,y)=(2,20)$. Their simultaneous failure is why a small but nonzero moment need not correspond to even one collision. Run `python3 -B cyclic.py --large` here for the six smaller fields and the check of the last line.
