# A singular threshold paid by rows and columns together

Internal Codex AI calculation for the [column question](../../plans/column-price.md). Independent review pending.

**Claim.** Inequality (S) holds at every spectrum and every angle. A column that mixes two singular values can fail the scalar test (T). The entries in its pivot row carry some of the missing cost. Splitting the available entrywise slack in proportions $3/5$ for columns and $2/5$ for rows suffices.

For the [shared-factor support problem](../../plans/weighted-planes.md) this gives all prices when **each reducing plane has at least one amplitude at the minimum of its own list**. This includes a flat partner against any number of amplitudes. It gives the conditional randomized polygon and its deterministic contacts in the stated ternary model.

## A stronger form of (S)

Let $M=U\operatorname{diag}(a)R^\top$ be a real thin singular decomposition at positive scales. Let $P$ be an orthogonal projector such that $U^\top P U=\operatorname{diag}(c_i^2)$ for $0\le c_i\le1$. Put
$$
 s_i=\sqrt{1-c_i^2},\qquad w_i=c_i+s_i-1,\qquad d=\sqrt2-1,
 \qquad Y=UR^\top,\qquad G=(V+Z)R^\top ,
$$
where $v_i=Pu_i/c_i$, $z_i=(I-P)u_i/s_i$ and a zero denominator gives a zero column. Within each frame the nonzero columns are orthonormal and the frames have orthogonal images. In particular
$$
 \|G\|_{\rm op}\le\sqrt2,\qquad
 Y^\top G=R\operatorname{diag}(1+w_i)R^\top,\qquad
 \|G-Y\|_{\rm op}\le1.
$$
The last square is bounded by the maximum of $1-2w_i$, using $G^\top G\preceq2RR^\top$. Write $e(M)=\|M\|_{1,e}-\|M\|_*$ for the entrywise absolute sum less the nuclear norm. We prove
$$
 \boxed{\quad
 \sum_i\min(a_i,1) w_i
 \ \le\ e(M)+\sum_{jk}(|G_{jk}|-1)_+
 \ \le\ e(M)+D(P),\qquad
 D(P)=\sum_j\sqrt{P_{jj}}-\operatorname{rank}P .
 \quad}                                                        \tag{1}
$$

For the second step use the [matching argument](../../reviews/dual-price/matching.md). Entries of $G$ with magnitude above one lie in distinct rows and columns by its operator norm. Let $S$ place their signs at those positions and zeros elsewhere. Write $J$ for the selected rows and $P_J=SS^\top$. Since $PG,(I-P)G$ are contractions,
$$
 \sum_{jk}(|G_{jk}|-1)_+=\langle G,S\rangle-|J|
 \le\|PS\|_*+\|(I-P)S\|_*-|J|\le D(P).
$$
Indeed the middle expression sums $\sqrt x+\sqrt{1-x}-1$ over the compression of $P$ to the selected rows. Compressing $P_J$ to $\operatorname{im}P$ gives the same sum by equality of the nonzero spectra. This last sum is the sum of the two nuclear norms from splitting an orthonormal frame of $\operatorname{im}P$ on $J,J^c$, less its rank. The total row lengths bound these nuclear norms.

## The local estimate

Put $W=R\operatorname{diag}((a_i-1)_+ w_i)R^\top$. Since $\langle G,M\rangle=\sum_i a_i(1+w_i)$, the first step of (1) is equivalent to
$$
 \langle G,M\rangle-\|M\|_{1,e}
 \le\operatorname{tr}W+\sum_{jk}(|G_{jk}|-1)_+ .                   \tag{2}
$$
Call the entries with $|G_{jk}|>1$ exceptional. At every other entry the slack $|M_{jk}|-G_{jk}M_{jk}$ is nonnegative. An exceptional entry can contribute more than its own $|G_{jk}|-1$ only if the signs agree and $|M_{jk}|>1$.

At such an entry take the column axis $e$ and sign the row axis $f$ so that
$$
 L=f^\top M e>1,\quad g=f^\top G e>1,\quad
 x=Me-Lf,\quad y=M^\top f-Le,\quad t=\|x\|_2,\quad r=\|y\|_2 .
$$
Here $L$ denotes the pivot magnitude. With $\theta=3/5$ we show
$$
 (L-1)(g-1)-e^\top W e
 \le \theta(t-\langle x,Ge\rangle)
       +(1-\theta)(r-\langle y,G^\top f\rangle).                    \tag{3}
$$
Each tail is free of other exceptional entries. Its Euclidean length is at most its absolute sum. Thus the right side uses at most $\theta$ of the available slack in the column and $1-\theta$ in the row. Summing proves (2) because the exceptional entries form a matching and $W$ has nonnegative diagonal.

Each dual tail has length at most $\sqrt{2-g^2}<2-g$. Thus (3) holds if $\theta t+(1-\theta)r\ge L-1$, strictly if either tail is nonzero. Assume henceforth
$$
                        \theta t+(1-\theta)r<L-1.                   \tag{4}
$$

### Moving a spectral term to the pivot row

Write $p=f^\top Ye$, $\epsilon=1-1/L$, $\alpha=R^\top e$ and $m_i=\min(a_i,1)$. Here $g-1\le p\le1$ by $\|G-Y\|_{\rm op}\le1$. Expanding $\langle Me,(G-Y)e\rangle=\sum_i\alpha_i^2 a_i w_i$ gives
$$
 (L-1)(g-1)-e^\top W e
 =-(L-1)(1-p)+\epsilon\langle x,(Y-G)e\rangle
       +\sum_i\alpha_i^2(m_i-a_i/L)w_i .                            \tag{5}
$$
Use the positive semidefinite matrix $B=R\operatorname{diag}(b_i)R^\top$ with
$$
 b_i=\begin{cases}
 w_i(Lm_i-a_i)/(L^2-a_i^2) & a_i<L,\\
 0 & a_i\ge L .
 \end{cases}
$$
Then $0\le b_i\le w_i/(L+1)$ and $a_i b_i\le w_i/2$. Indeed below one the formula is $w_i a_i(L-1)/(L^2-a_i^2)$ and from one up to $L$ it is $w_i/(L+a_i)$. Consequently
$$
 \begin{aligned}
 L\sum_i\alpha_i^2(m_i-a_i/L)w_i
 &\le L^2 e^\top B e-\langle Me,MBe\rangle\\
 &=-L\langle y,Be\rangle-\langle x,MBe\rangle .
 \end{aligned}                                                       \tag{6}
$$
This identity uses the off-diagonal column inner products. In (5) move the two negative pairings on the right of (3) to the left and apply (6). It suffices to bound the resulting vectors
$$
 H=Ge+\frac\epsilon\theta(Y-G)e-\frac{MBe}{L\theta},
 \qquad K=G^\top f-\frac{Be}{1-\theta}
$$
by
$$
          \|(I-ff^\top)H\|_2<2-p,\qquad
          \|(I-ee^\top)K\|_2<2-p.                                   \tag{7}
$$
Indeed $x\perp f$, $y\perp e$. The additional $(1-p)(\theta t+(1-\theta)r)$ fits under $(1-p)(L-1)$ by (4). This proves (3) with strictness whenever either tail is nonzero.

### The row bound in (7)

For this calculation we may complete $R$ to a square orthogonal matrix, adding zero scales and zero charges. Extend both $Y$ and $G$ by mapping the new right directions onto the same orthonormal family in fresh output coordinates. Pad $f$ by zeros. This keeps every pairing and both tails unchanged, preserves all the stated operator bounds, and gives $Y^\top Y=I$ and $G^\top Y=I+R\operatorname{diag}(w_i)R^\top$ in the completed space.

Write $G^\top f=G^\top(f-pYe)+pG^\top Ye$. The first term has norm at most $\sqrt2\sqrt{1-p^2}$. After removing $pe$ the other term together with the correction in $K$ is $R\operatorname{diag}(p w_i-5b_i/2)R^\top e$. Its eigenvalue coefficients lie in $[(p-5/4)d,pd]$. Subtracting the midpoint times $e$ leaves norm at most $5d/8$ and leaves the tail unchanged. Thus
$$
 p+\|(I-ee^\top)K\|_2\le\sqrt3+5d/8<2.
$$

### The column bound in (7)

Write $u=Ye$, $v=(G-Y)e$, $q=MBe/\theta$. Then
$$
 H=(1-\epsilon)(Ge-q)+\epsilon(u-2v/3).
$$
We have $q=U\operatorname{diag}(a_i b_i/\theta)\alpha$ with $0\le a_i b_i/\theta\le5w_i/6$. Hence $\langle v,q\rangle\ge\|q\|_2^2$. From $-z^2\le1-2z$ at $z=f^\top(Ge-q)$ and $g>1$,
$$
 \begin{aligned}
 \|(I-ff^\top)(Ge-q)\|_2^2
 &\le 1+2\langle f-u,q\rangle-\|q\|_2^2\\
 &\le 1+\|f-u\|_2^2
 \le 1+2(1-p)\le(2-p)^2.
 \end{aligned}
$$
For the other endpoint $\|u\|_2,\|v\|_2\le1$ and $\langle u,v\rangle\ge0$. The two-column matrix $[u,\ u-2v/3]$ has squared Frobenius norm at most $2+4/9$ and product of singular values at most $2/3$, by the area formula. Nuclear duality, testing with $f$ and a unit vector along the projected tail, gives
$$
 p+\|(I-ff^\top)(u-2v/3)\|_2
 \le\|[u,\ u-2v/3]\|_*\le\sqrt{34}/3<2 .
$$
Use a zero second test column for a vanishing tail. Since $\epsilon>0$, this proves (7) and finishes (1).

## Prices and deterministic contact

Consider $N=V\operatorname{diag}(h)T^\top$ with $h_i\ge1$, $T$ a rectangular orthonormal frame, $P=VV^\top$, $V^\top U=\operatorname{diag}(c_i)$ and all $0<c_i<1$. The row-length estimate gives $e(N)\ge D(P)$. In a row $j$ with $p_j=P_{jj}>0$ its length is at least $\sum_i h_i V_{ji}^2/\sqrt{p_j}$ by Cauchy. Subtract $\sum_i h_i V_{ji}^2$ before lowering each $h_i$ to one.

Suppose $\min(a_i,h_i)=\min(a_i,1)$ for every $i$. Now (1) gives
$$
                      e(M)+e(N)\ge\sum_i\min(a_i,h_i)w_i .            \tag{8}
$$
At equality $e(N)=D(P)=\sum_{jk}(|G_{jk}|-1)_+$, and all inequalities in the matching argument are equalities. Every exceptional entry has matching signs and $|M_{jk}|\ge1$. When its magnitude exceeds one, (3) forces both tails to vanish. Thus no slack is used at any other entry. For exceptional positions of magnitude exactly one, all other entries of $G$ in their row or column have magnitude strictly below one. Equality forces the corresponding entries of $M$ to vanish as well. Further, the diagonal of $W$ vanishes outside columns with exceptional pivot magnitude above one, since those are the only diagonal terms used in (3).

At each exceptional position use $e,f$ as before. The isolated pivot of magnitude $L\ge1$ gives a singular pair, so $\alpha=R^\top e=U^\top f$ is unit and supported on $a_i=L$. The vectors $\alpha$ for different exceptional positions are orthonormal. They span all indices with $a_i>1$ among the pivots above one, since $w_i>0$ and the other diagonal entries of $W$ vanish.

Equality $e(N)=D(P)$ forces at most one nonzero per row. Its normalized nonzero columns thus form an orthonormal frame of $\operatorname{im}P$ with disjoint supports. By the row estimate every column on multiple rows has scale one, since all these rows have $0<p_j<1$. Equality of the two block nuclear bounds in the matching argument forces at most one entry of each column in each of $J,J^c$. Indeed within each block the columns remain orthogonal. For an exceptional row,
$$
 p_j=\sum_i\alpha_i^2 c_i^2\in(0,1),\qquad
 g=\sum_i\alpha_i^2(c_i+s_i)\le\sqrt{p_j}+\sqrt{1-p_j}.
$$
These rows therefore meet exactly the two-entry columns of the frame, one row per such column. The right sides minus one sum to $D(P)$. Consequently strict concavity of the square root gives a common cosine on the support of each $\alpha$. Hence $Pf/\sqrt{p_j}=V\alpha$ is the corresponding normalized column up to sign, with $h_i=1$ on that support. Each $\alpha$ belongs to one common group of the two scales and cosine. Counting orthonormal vectors in each group gives an actual subset of plane indices charging $e(N)$, including every $a_i>1$ and any selected ties at $a_i=h_i=1$. The remaining cost belongs to $M$. An empty matching gives the same description with $e(N)=0$.

For original lists $A_i,B_i>0$ assume $A_i=\min A$ or $B_i=\min B$ on every plane. Give the second list price $\lambda>0$ and divide both priced lists by $\max(\min A,\lambda\min B)$. Call the list with the larger priced minimum $h$ and the other $a$, breaking equal minima arbitrarily. The hypothesis gives $\min(a_i,h_i)=\min(a_i,1)$, so (8) gives [weighted support (P)](../../plans/weighted-planes.md) at every price. At any positive switch, the contact description is exactly whole-plane assignments ordered by decreasing $A_i/B_i$, allowing any subset within the current tie.

In the [free-axis model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), take contracted products $C_t=AB_t$ of operator norm at most one, shared $m\times k$ weight and private input widths $n_1,n_2$. The reducing planes account for all active directions. Allow common orthogonal output, private orthogonal input and common invertible inner transforms, all free. Use adjacent in-range ternary rounding, one reused weight draw, correct scalar and product means conditional on every supplied mode, and any coupling under these requirements. Integer outputs have second moments at least the absolute means. Thus the expected squared Frobenius errors less the separate floors $\|C_t\|_*-\|C_t\|_F^2$ dominate the corresponding entrywise excesses.

In second, first excess coordinates begin at $(0,\sum_i A_iw_i)$. Add $(B_iw_i,-A_iw_i)$ in the indicated order. Interpolate linearly at the unconditional second excess budget and continue at zero after the last point. A negative second excess budget is infeasible. The supporting prices prove the lower bound. Align one task per plane and isolate each private singular direction in its own column to attain every whole-plane point. The [partial identity construction](../../../tc-overnight/shared/theory/nuclear-axes.md#simultaneous-nuclear-minima-in-all-dimensions) extends the output axes inside the shared image first and scales the common kernel basis for range, so adjacent private rounding suffices. Charge $2k(m+n_1+n_2)$ scalar bits and one supplied mode bit for mixtures of adjacent points. Deterministic axes can touch the declining polygon only at the stated assignments. A limiting contact would also force equality of both entrywise bounds at limiting orthogonal axes by compactness and the positive price. This leaves the exact deterministic cost between contacts open.

## A failed scalar test and an exact polygon

Use three planes with
$$
 (c_i,s_i)=(99,20)/101,\ (3,4)/5,\ (5,12)/13,\qquad
 A=(40/63,1/2,1/4),\qquad B=(1/2,1/2,1/2).
$$
At price one the normalized first list is $(80/63,1,1/2)$. Use $R$ rotating the first two coordinates with first row $(3,4)/5$, and $U$ the same frame in the first three of six coordinates. For the first column the length is $116/105$, while the pivot is $192/175$. The left side of [(T)](../../plans/column-price.md) is $-429532/27838125$. The first pivot needs $4352/315625$ beyond its own diagonal of $W$. The other entry in that column has magnitude $68/525$ and the same holds in the corresponding row. Already the direct tail test pays for this pivot. The second pivot has magnitude $1847/1575$ and both tails again have length $68/525$, so (4) applies. The off-diagonal calculation covers it.

The physical excess vertices are
$$
 (0,17926/45955),\qquad(9/101,18/65),\qquad
 (146/505,1/13),\qquad(2908/6565,0).
$$
The midpoint of the middle edge needs randomization. Here the proof covers a failed scalar test and all orientations. Can the pivot row calculation accommodate plane-dependent thresholds when both lists rise above their minima on the same plane? General (P) and the [full finite-rate criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) remain open here.

## Replay

From the repository root, use Python 3.11 and assertions. The rational replay checks the example, the local algebra and tail bounds on additional orientations, and the finite endpoint prices. The proof above supplies the general inequalities.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/column-coupling
python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
