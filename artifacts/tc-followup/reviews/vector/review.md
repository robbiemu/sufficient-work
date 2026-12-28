# Exact vector rounding and a sharp bound for matrix products

**Verdict.** I support the vector formula, the matrix inequalities and the sharpness family in [part A of the PR #22 review](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428), credited there to ChatGPT 6.3 Pro. For the equality corollary, “scaled orthogonal columns” must mean $V^\top V=\alpha I$ with one $\alpha>0$. The sharpness example itself rules out allowing different column lengths. I also find that for positive menu loss and condition number greater than one the sharp ratio is a supremum. The strict inequality, the rank example and the hard-budget variant below are additional arguments from this audit.

I used the supplied transcription, lines 143–184 including the trailing blank line (SHA-256 `cbf052b04071b1038758ffe2c66a079fe9cab98e914a08eefb5316d9b9f047ed`), and [tracked inputs](inputs.sha256) at `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. This is an internal OpenAI Codex AI proof review and independent rational check. I did not verify the live comment, reproduce its reported counts, run Lean or check priority.

## Model and exact orbit

The joint encoder knows both factors, chooses any invertible real inner map $G$, and rounds $AG$ and $G^{-1}B$ separately to fixed, independent, nonempty finite books. Each map chooses a nearest word in Frobenius distance with a fixed deterministic rule on ties. For vectors this is Euclidean distance. The decoder multiplies the words. There are no outer transforms. A fixed-length index per public book costs $\lceil\log_2 N\rceil$ bits for $N$ words. The results assume free real basis changes and fixed books. They price neither finding the transform nor supplying source-dependent books.

The [scalar orbit construction](../../../tc-overnight/c4/C4-any-finite-books.md), the [rectangular construction](../../../tc-overnight/shared/theory/rectangular-cells.md#realizing-a-pair-of-factors) and [Appendix B](../../../../drafts/gauge-floors.tex) agree. A pair $(X,Y)$ lies on the orbit precisely when
$$
XY=AB,\qquad \operatorname{im}X=\operatorname{im}A,\qquad \ker Y=\ker B.
$$
Necessity follows from invertibility. For sufficiency, $Yz\mapsto Bz$ is a well-defined isomorphism on column spans. It intertwines $X$ with $A$ there, identifying their kernel intersections through $\ker(AB)$. Extend this identification to the two kernels, which have equal dimension. This defines an isomorphism on each column span plus kernel. To finish, lift the same basis of a complement of $\operatorname{im}(AB)$ in $\operatorname{im}A$ through $X$ and $A$, matching corresponding lifts. The resulting $G$ has $GY=B$ and $AG=X$.

## Arbitrary vector books

Take $A=a^\top,B=b$ for $a,b\in\mathbb R^k$, $k\ge1$, and put $c=a^\top b$. For books $\mathcal U,\mathcal V$, set $\mathcal U_a=\mathcal U$ unless $a=0$, when $\mathcal U_a=\{Q_{\mathcal U}(0)\}$. Define $\mathcal V_b$ likewise. The minimum squared error is
$$
\min_{G\in GL(k,\mathbb R)}
\left(Q_{\mathcal U}(G^\top a)^\top Q_{\mathcal V}(G^{-1}b)-c\right)^2
=\min_{u\in\mathcal U_a,\ v\in\mathcal V_b}(u^\top v-c)^2.
$$
Every decode belongs to these menus. To attain the bound, the orbit test requires only $x^\top y=c$ and the original two zero indicators, where $x=G^\top a$ and $y=G^{-1}b$.

* If both inputs vanish, use the identity. With one zero input put the other at its chosen optimal center. If that center is zero, any sufficiently small nonzero vector still rounds uniquely to zero because the book is finite.
* For two nonzero inputs a singleton zero book makes every transform optimal. Otherwise choose a minimizing pair. If both words vanish, replace the right one by a nonzero word, preserving the product. Exchange sides if necessary to make $v\ne0$.
* Take $y=v$ and $x=u+(c-u^\top v)v/\|v\|^2$. The center $v$ wins strictly. For every nearest $w$ to $x$,
  $$
  |w^\top v-c|\le\|w-x\|\|v\|\le\|u-x\|\|v\|=|u^\top v-c|.
  $$
  If $x\ne0$ the orbit test now applies. If $x=0$ then $c=0$, $u$ is parallel to $v$ and the orthogonal nonzero inputs force $k\ge2$. Replace $x$ by a small nonzero multiple of a vector perpendicular to $v$. Every nearest word sufficiently close to the origin has minimum norm, since the finitely many larger norms have a strict distance gap there. Thus $|w^\top v|\le\|u\|\|v\|=|u^\top v|$. This also covers $u=0$.

In each case the lower bound forces equality. The scan costs $O(k|\mathcal U||\mathcal V|)$ arithmetic operations before basis construction, taking any required tie choices at zero as given. To choose an explicit perturbation $ts$ near zero, fix a least-norm word $r$. Require $2t|s^\top(w-r)|<\|w\|^2-\|r\|^2$ for every larger-norm word $w$. A single scan suffices.

With $a=0,b=e_1$, the two choices at zero in $\{e_1,e_2\}$ give losses 1 and 0 against $\{e_1\}$. The forced word matters. Even with two nonzero inputs, attaining the minimum need not realize a prescribed minimizing pair. In one dimension with both books $\{-1,0,1\}$ and $c=1/3$, the two zero words minimize the menu loss. Their simultaneous preimages have $|xy|\le1/4$.

For [C4](../../../../records/c6996cc8-c36b-422c-881b-dab42beecb1e.md), take Cartesian powers of the two scalar books and one scalar tie map per book applied entrywise. This gives the sumset formula in the supplement. A vanishing input rounds to a constant vector whose entry has fixed magnitude, so squaring removes its tie sign. The books, dimension, $c$ and zero indicators then suffice. They fail for positive diagonal transforms already at $k=1$ with both books $\{0,1\}$. Inputs $(1,1)$ and $(-1,-1)$ have the same summaries and respective diagonal minima 0 and 1, since positive scalings preserve both signs. This addresses the written scalar criterion under the supplement's assumptions.

## Matrix bound, rank repair and strictness

Let $A$ be $m\times k$ of full row rank and $B$ be $k\times n$ of full column rank, with positive dimensions. Write $M=AB$. Minimize $\|M-UV\|_F^2$ over **all** pairs of words, including rank-deficient pairs. Call this value $L$ and assume some minimizer $(U,V)$ has $V$ of full column rank. For this pair let $E=M-UV$ and $V^\dagger=(V^\top V)^{-1}V^\top$. Let $D^*$ be the least total squared Frobenius loss over gauges. A minimum exists because the set of decoded products is finite and nonempty. Then
$$
L\ \le\ D^*\ \le\ C:=\|V\|_2^2\|EV^\dagger\|_F^2\ \le\ \kappa_2(V)^2L.
$$
The first inequality is menu inclusion. The last uses $\|EV^\dagger\|_F\le\|E\|_F/\sigma_{\min}(V)$.

At $X=U+EV^\dagger$ we have $XV=M$. Choose $G_0$ invertible with $G_0V=B$ by extending column bases. The line $X_t=(1-t)X+tAG_0$ satisfies $X_tV=M$. Some maximal minor is a nonzero polynomial since it is nonzero at 1. Thus arbitrarily small positive $t$ give full row rank and a realizing gauge $G_t$ for $(X_t,V)$. For sufficiently small $t$, every nearest word $W$ at $X_t$ is also nearest at $X$, by the finite strict gaps to all other words. Hence
$$
\|M-WV\|_F^2=\|(X-W)V\|_F^2\le\|V\|_2^2\|X-W\|_F^2
\le\|V\|_2^2\|X-U\|_F^2=C.
$$
This justifies the review's subsequence argument even if the deterministic winner changes at the limit.

**Additional strictness check.** Any nearest word $T$ at $X_t$ can be made a strict winner together with $V$. Perturb $G_t$ to $G_t+sA^\dagger(T-X_t)$ for small $s>0$, where $AA^\dagger=I_m$. Invertibility and the strict private center persist by continuity. The weight preimage moves along the segment toward $T$. Every squared-distance comparison against a rival is affine along this segment, weak at the start and strict at $T$.

If a winner $W$ in the display attains $C$, both inequalities there are equalities. Thus $U$ is nearest at $X$, and the rows of $W-X$ lie in the column space of $V$ after transposition. Indeed, projecting those rows onto that space preserves their product with $V$, and discarding a nonzero component would make the first inequality strict. The rows of $U-X=-EV^\dagger$ lie there too. Since $(X_t-X)V=0$, the distances squared to $U$ and $W$ increase by the same $\|X_t-X\|_F^2$. Therefore $U$ is nearest at $X_t$, and the perturbation realizes $(U,V)$ strictly. Otherwise the displayed bound is already strict for the chosen winner.

It follows that **$D^*<C$ whenever $C>L$**. If $C=L$, the chosen pair itself is strictly attainable. This covers $V^\top V=\alpha I$ with $\alpha>0$, including a single nonzero private vector. In particular when $L>0$ and $\kappa_2(V)>1$, the ratio $D^*/L$ is strictly less than $\kappa_2(V)^2$.

For a small tie example, take $A=B=I_2$, $V=\operatorname{diag}(1,2)$, the private alternative $2I_2$, and weights $U=\operatorname{diag}(0,1/2)$ and $W=U+e_1(1,1)$. At $G=X=\operatorname{diag}(1,1/2)$ the two weights tie and $W$ costs $C=4$. At $G=\operatorname{diag}(3/4,1/2)$ the pair $(U,V)$ wins strictly and costs $L=1$.

## Sharpness and a budget boundary

For $\kappa>1$ take $1/\kappa<h<1$, $\epsilon=(1-h^2)/16$ and $R=(\kappa+1)/\epsilon$. The proposed example has
$$
A=I_2,\quad B=\operatorname{diag}(1,R\kappa),\quad V=\operatorname{diag}(1,\kappa),\quad
U_0=\operatorname{diag}(0,R),\quad U_1=U_0+e_1(1,h).
$$
Use the two weights and the private center $V$ with single-column moves $\pm\epsilon e_2$ or $\pm\epsilon(e_1+e_2)$ in either column. The same proof works for the Cartesian product of two five-word column books. Every noncentral word incurs at least $(R\epsilon)^2>\kappa^2$ from the second row alone. At the center the two menu losses are 1 and $h^2\kappa^2$, so $L=1$.

If $V$ wins at $Y$, put $T=Y-V$. The paired comparisons imply $|T_{2j}|\le\epsilon/2$ and $|T_{1j}+T_{2j}|\le\epsilon$ for each column. Hence $\|T\|_F\le\sqrt5\epsilon$. Since $\sigma_{\min}(V)=1$, the first row $p$ of $X=BY^{-1}$ satisfies
$$
\|p-e_1^\top\|\le\frac{\sqrt5\epsilon}{1-\sqrt5\epsilon}
<\frac{3(1-h^2)}{13}<\frac{1-h^2}{2\sqrt{1+h^2}}.
$$
Here $p-e_1^\top=-e_1^\top T Y^{-1}$ and $\sqrt5<3$. Thus $2p(1,h)^\top>1+h^2$, forcing $U_1$ strictly even on the private cell boundary. The gauge $\operatorname{diag}(1,R)$ attains $D^*=h^2\kappa^2$. Taking $h\uparrow1$ proves sharpness for every fixed $\kappa>1$.

**Hard second-column cap.** Instead set $\kappa=1$, $h=3/4$, keep $\epsilon=7/256$ and take $R\epsilon\ge2$. The same strict comparison gives $L=D^*=9/16$ at $(U_1,I_2)$. Requiring zero loss on column two forces that column to stay at its center and forces $U_0$. The menu first-column optimum is 1 at $(U_0,I_2)$. The center excludes $U_0$, so every feasible gauge uses a first-column neighbor and pays $1+(R\epsilon)^2$. This is attained at $G=\operatorname{diag}(1/2,R)$, where the first column of $Y$ is $2e_1$ and the unique move is $+\epsilon(e_1+e_2)$. Thus even with a common scale the constrained gap is unbounded.

## Rank tests

Each rank hypothesis matters to the displayed matrix bound.

* With $A=(0,0)$, $B=e_1$, weights $e_1^\top,2e_2^\top$ and private singleton $e_1$, we get $L=C=0$ but $D^*=1$. The weight preimage is always zero. Transposing and exchanging sides gives the same failure for deficient $B$ with full-rank private minimizer $2e_2$.
* With $A=B=I_2$ and singleton words $U=I_2,V=\operatorname{diag}(1,0)$ the Moore–Penrose inverse is $V$. Then $EV^\dagger=0$ despite $L=D^*=1$.

**A deficient repair under all the stated hypotheses.** Take $R=64,\epsilon=1/16$ and
$$
A=\begin{pmatrix}R&0&0\\0&0&1\end{pmatrix},\qquad B=V=[e_1,\ 2e_2].
$$
The three weights share first row $(R,0,0)$ and have second rows $e_1^\top$ and $(0,4/5,\pm3/5)$. Use the center $V$ with single-column moves $\pm\epsilon d$ for $d\in\{e_1,e_1+e_2,e_1+e_3\}$. Noncentral private words incur at least 16 in the first row. At $V$ the menu losses are $1,64/25,64/25$. Repairing the first weight gives $X$ with first row unchanged and second row zero. All three weights tie there.

Whenever $V$ wins, $|T_{1j}|\le\epsilon/2$ and $|T_{2j}|,|T_{3j}|\le3\epsilon/2$ for $T=Y-V$. The second row $z$ of $AG$ is nonzero and satisfies $zY=0$, whence $|z_1|+|z_2|\le(9\epsilon/4)\|z\|_1$. Consequently
$$
4z_2/5+3|z_3|/5-z_1\ \ge\ (3/5)(55/64)\|z\|_1-(9/64)\|z\|_1>0.
$$
All three second rows have unit norm, so one of the last two weights strictly beats the first. Every $G=\operatorname{diag}(1,1,t)$ with $t>0$ gives $Y=V$ and selects the positive sign. This proves $L=1$, $D^*=64/25$, $C=4$. The unique minimizing pair is inaccessible even though its weight is nearest at the formal repair.

## Verification and scope

[The script](check.py) uses only Python 3.11.15 standard-library exact arithmetic. It enumerates every one- or two-word book on five planar points, seven input pairs, all choices at forced zero inputs and all minimizing pairs. It explicitly constructs and inverts 2,695 gauges and checks every nearest choice on the free inputs. The [transcript](check.txt) counts overlapping branches. These are small independent checks.

For the square example the script independently verifies $\det Y>0$ and $2(Y_{22}-hY_{12})-(1+h^2)\det Y>0$ at all 16 vertices in the variables $T_{2j},T_{1j}+T_{2j}$. For the rectangular example it uses the cross product $(i,j,l)$ of the two columns of $Y$ and checks $l>0$ and $3l\pm(4j-5i)>0$ at all 64 vertices in $T_{1j},T_{1j}+T_{2j},T_{1j}+T_{3j}$. All these expressions are affine in each variable separately, so their vertex signs certify the entire closed cell. Both single-column moves and their Cartesian products are checked.

Run from the repository root.

```sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/vector
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$r/check.py" | diff -u "$r/check.txt" -
```

These are partial results for [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). Concatenating columns uses one common full-column-rank input and one common gauge. The results concern deterministic nearest decoding and total squared loss. They leave general correlated rounding, clipping laws, nested lattices with side information and charged or restricted transforms open. A next question is which private cell geometries allow *every* menu-optimal pair under a second-loss cap to be realized.
