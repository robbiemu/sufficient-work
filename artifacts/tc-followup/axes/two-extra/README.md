# More output axes than inner slots

Internal exploratory result for [shared ternary rounding](../../papers/shared.md#4-every-ceiling-at-the-supplied-width), pending independent review. With two extra output rows the entrywise lower bound is attainable in **every orientation** at the original width when both product operator norms are at most $1/2$. In general $d$ extra rows admit $1/d$. A family of pairs needs all $d$ extra axes even at the best private rotations. A separate test below uses unequal probabilities and can pass above this norm threshold.

## All budgets

Use the [conditional model](../hyperplane/README.md#contract-and-conclusion). Write $A$ for the $m\times k$ shared weight, $B=[B_1\ B_2]$ with $n=n_1+n_2$ columns, $C=[C_1\ C_2]=AB$, and $(a,b,r)$ for their three ranks. Put $s=\max_i\|C_i\|_{\rm op}\le1$. Fix one orthogonal output change $L$, orthogonal private changes $R_i$ and one invertible inner change before the draw. The sender sees both inputs. The same rounded weight serves both products. Scalar means must be correct with adjacent ternary draws in range. Both products must have their correct means at these axes. Transforms are supplied free. All $2k(m+n)$ scalar bits are charged.

For $T_i=LC_iR_i^\top$ let
$$
 F_i=\|T_i\|_{1,e}-\|C_i\|_F^2,\qquad
 N_i=\|C_i\|_*-\|C_i\|_F^2 .
$$
Here $\|\cdot\|_{1,e}$ sums absolute entries. For any $p$ sufficient for the common rows in the [entrywise frame minimum](../finite-width.md#data-and-precheck), including $p=m$, set $d=(p-a)_+$. **If $ds\le1$**, every ceiling $H\ge N_2$ has the attained deterministic-axis optimum
$$
          D_1^*(H)=\min_{L,R_1,R_2}\{ F_1:F_2\le H\}.               \tag{1}
$$
The same holds when $(n-b)\|C\|_{\rm op}\le1$. At $k=r$, both exterior ranks equal $r$. For $p=m=r+2$ this gives the first assertion. For $a\ge p-1$ the separate original norm bounds always suffice.

Indeed, integer outputs of mean $t$ have second moment at least $|t|$, with equality at adjacent draws. This gives $D_i\ge F_i\ge N_i$ by the nuclear triangle inequality. Below $N_2$ the ceiling is impossible. Otherwise singular axes for task two ensure feasibility, and compactness gives a minimum. It remains to realize the prescribed entrywise costs. Formula (1) leaves the axes optimization to be solved.

## Select one extra row inside the rounding law

First take an $h$-dimensional image space in $h+d$ rows containing the columns of the target $T=[T_1\ T_2]$. For a basis matrix choose $h$ rows of largest absolute determinant and normalize those pivots to identity by a basis change. After a permutation the basis and target have the form
$$
 F=\begin{pmatrix}I_h\\ M\end{pmatrix},\qquad T=FT_0,\qquad |M_{j\ell}|\le1 .
$$
The bound follows by replacing a single pivot. $T_0$ consists of the pivot rows of $T$. The zero image uses no core and $d=0$ uses the ordinary identity lift.

For $d\ge1$, set the fixed centers to $X=F/d$, $Y=dT_0$. Suppose every column of $T$ has length at most $1/d$. Choose one of the $d$ extra rows uniformly. Given choice $j$, apply the [one-row law](../hyperplane/cuts.md) to $M_{j,:}$ and **all** columns of $Y$. For every column $t$ of $T_0$ the needed condition holds because
$$
              \|dt\|^2+(dM_{j,:}t)^2\le d^2\|Ft\|^2\le1 .
$$
Thus the selected row of the rounded weight has mean $M_{j,:}$ and every private scalar still has its prescribed mean in $Y$. Its product entry has mean $dM_{j,:}t$ and is zero or a unit of the required sign. Set all unselected extra rows to zero. Independently switch the entire identity block on with probability $1/d$, using zeros otherwise.

Averaging over these choices gives weight mean $X$, private mean $Y$, and product mean $T$. Every scalar and every output entry has adjacent support, including exact zeros. All choices are internal to a single joint law at fixed centers. Only the two decoded factors are needed. There is no index to select between different transforms or policies.

**Embedding.** At fixed axes take $p=m$, $h=a$ and the space $\operatorname{im}(LA)$. For a shortened minimizing frame on $p$ active coordinates take $h=\min(a,p)$ and extend its joint image within those coordinates to dimension $h$. Extend $L$ off the original joint image so $\operatorname{im}(LA)$ contains that space. This is possible by matching orthonormal complements. Append $a-h$ weight directions in the remaining image paired with zero input and $b-r$ input rows completing $\operatorname{row}T$ in $\operatorname{row}[B_1R_1^\top\ B_2R_2^\top]$ paired with zero weight. Orthonormal choices stay in range. The count $a+b-r\le k$ follows since $b-r=\dim(\operatorname{im}B\cap\ker A)$. Pad with zeros. The product, weight image and concatenated row space now agree, so the [rectangular orbit argument](../network-width/README.md#contract-and-orbit) supplies the single common gauge.

**Transpose.** Use all $n$ rows of $T^\top$, the $b$-dimensional rotated input row space, and $d=n-b$. When $d>0$ require every whole row of $T$ to have length at most $1/d$. The joint operator bound above guarantees this for every orientation. Separate task bounds need not do so, as two copies of a unit column show. At $d=0$ the entry bound suffices. Transpose the factors back and split the private columns afterwards. Alternatively, using only $w$ active private columns in total, take the rank-$r$ core of the transpose in these $w$ rows and use $d=w-r$. The completions again fit. No private rotation has mixed the tasks.

## Unequal probabilities

Use any identity-pivot basis as above. Give each extra row probability $p_j>0$ with $\sum p_j=1$. For $0<\alpha_\ell\le1$ put $Q=\operatorname{diag}(\alpha_\ell)$, $X=FQ$ and $Y=Q^{-1}T_0$. Sufficient tests on each extra row $j$ and each $t$ are
$$
     |M_{j\ell}|\alpha_\ell\le p_j\quad(\text{all }\ell),\qquad
     \|Q^{-1}t\|^2+(M_{j,:}t/p_j)^2\le1 .                         \tag{2}
$$
Use the same construction with selected row center $M_{j,:}Q/p_j$. Switch each pivot on with probability $\alpha_\ell$ independently of the selected row and private labels. For given probabilities take each $\alpha_\ell$ as large as the linear bounds allow. Equivalently, set $u_\ell=1/\alpha_\ell$ and impose $u_\ell\ge1$, $p_ju_\ell\ge |M_{j\ell}|$. The resulting feasibility test is convex in $u,p$ since each bound is an epigraph of a reciprocal or a sum of convex terms. One qualifying minimizing orientation suffices at a given ceiling.

For $k=r=2$, take $A=F$, $B=T_0$, splitting after two columns, and
$$
 M=\begin{pmatrix}3/4&-1/2\\1/4&1/8\end{pmatrix},\qquad
 T_0=\begin{pmatrix}7/10&1/10&0&1/10\\0&3/20&7/10&-1/5\end{pmatrix}.
$$
Both operator norms exceed $1/2$ by individual columns. The squared task Frobenius norms are $4253/5120$ and $897/1280$. Choose $\alpha=(1,1)$ and $p=(3/4,1/4)$. The largest left side of the second test in (2) is $49/50$. This attains $(4419/5120,1167/1280)$ at these axes for 32 bits. Row three has an entry $21/40$ so any adjacent-output rule turning it off at least half the time fails. Rows three and four each also require exact cancellation in one column.

A smaller calculation shows how rescaling repairs the [failed two-row pivots](../hyperplane/README.md#two-extensions-and-one-failure-of-a-shortcut). Take $M$ with rows $(1,1),(1,-1)$ and $T=FF^\top/5$ in two equal blocks. The operator norms are $\sqrt3/5$ and $\sqrt6/5$. For deterministic $F$ the third column needs equal pivot draws and their sum at most one. Both therefore vanish, contradicting their prescribed means. With $X=F/2,Y=2F^\top/5$, one extra row at a time gives losses $(24/25,28/25)$ for 32 bits. This is a boundary for the deterministic choice.

## Every extra coordinate can be necessary

For any integer $d\ge1$ let $D$ have the ten columns $e_i-e_j$ for $1\le i<j\le5$, and let $D_d$ consist of $d$ diagonal copies. Set $u=1/(2d)$, $v=1/(128d^2)$ and
$$
 C_1=\binom{uI_{10d}}{vD_d},\qquad
 C_2=\binom{\operatorname{diag}(1,\ldots,10d)/(10d^2)}{0_{5d\times10d}} .
$$
Use any basis of the joint image for $A$ and take the corresponding input coordinates. Since $DD^\top=5I-\mathbf1\mathbf1^\top$, the joint rank and minimum inner width are $14d$ in $15d$ rows. The squared operator norms are $u^2+5v^2$ and $1/d^2$. Thus (1) holds at every budget with $980d^2$ bits. At the second floor the first optimum is
$$
            10d(u-u^2)+20d(v-v^2).
$$
Using fewer than $15d$ common output coordinates costs at least **$v/20$ more**. In particular at $d=2$ the pair is $(125435/32768,553/160)$ at 3920 bits. Even 29 active axes cost at least another $1/10240$.

**Private mixing.** By [matching at the nuclear floor](../../papers/shared.md#2-an-exact-test-for-zero-price), the distinct positive singular values of task two pin its $10d$ lines. Write $H=JD_d$ with $J$ the remaining isometry on the direct sum of centered five-spaces and $R$ the private orthogonal map of task one. Its entrywise cost is $u\|R\|_{1,e}+v\|HR\|_{1,e}$. Each column of $HR$ has absolute sum at most $\sqrt{5d}\|D_d\|_{\rm op}=5\sqrt d$. Expanding $H=(HR)R^\top$ as in the [simplex audit](../../reviews/simplex-price/review.md#prices-under-conditional-product-means) gives
$$
       \|H\|_{1,e}\le\|HR\|_{1,e}+5\sqrt d\,(\|R\|_{1,e}-10d).
$$
Since $u>5\sqrt d\,v$, identity private axes minimize at each $J$. The [simplex bound (33)](../simplex-price.md#a-length-minimum-in-arbitrary-dimension) applied to each copy gives $\|H\|_{1,e}\ge20d$, attained at inclusion. This proves the claimed optimum after subtracting the squared target norm.

**Counting large rows.** Each copy costing less than $20.05$ needs five rows of its restricted isometry of lengths $>1/\sqrt2$. To prove this, remove zero rows and call the remaining count $q$. The lengths have squares summing to four and sum $<20.05/\sqrt{20}<4.5$ by the row bound in (33). For $q\ge6$ the smallest length $l$ satisfies $l<1/(2q-9)$, by summing $x^2\le(1+l)x-l$ over all lengths $x$. Use the [deletion reflection](../simplex-price.md#a-length-minimum-in-arbitrary-dimension) at that row with normal component $c=\sqrt{1-l^2}$. The sum of absolute coefficients added from the deleted row to other rows is at most
$$
        \frac{\sqrt{q-1}\,l}{1+c}<\frac12 ,
$$
since $\sqrt{q-1}/(2q-9)$ decreases from $\sqrt5/3$ and $c\ge\sqrt{8/9}$. Hence the total movement of the surviving row vectors is at most $l/2$ and the edge cost drops by at least $\sqrt{20}\,l/2$. Repeat until five rows remain. By (33) the total movement is $<0.05/\sqrt{20}$. At five rows every length must exceed $4/5$, since otherwise the same deletion is nonincreasing and [the four-row bound (32)](../two-product-obstruction.md#a-simplex-inequality-for-the-sum-of-edge-lengths) would give $20.05$. Four rows from the outset are excluded for the same reason. Thus those five original lengths exceeded $4/5-0.05/\sqrt{20}>1/\sqrt2$.

At each output row the squared lengths from all copies sum to at most one by isometry. The five large rows per copy must therefore be disjoint. With fewer than $5d$ remaining axes some copy costs at least $20.05$, proving the gap. Compactness of the restricted orientations also makes the separation persist for some interval immediately above $N_2$.

## Replay and limits

The [Python 3.11 replay](check.py) checks scalar and product means, supports and losses for every listed draw in the two small cases. It uses [the one-row sampler](../hyperplane/law.py) on rational-mass inputs. For the two simplex copies the extra coefficients on their own pivots are all $-1$ or zero. One common threshold on $Y$ keeps the incidence signs paired. The replay checks the 84 resulting draws directly. The proof uses the [one-row audit](../../reviews/hyperplane-cuts/review.md) and [decoder audit](../../reviews/hyperplane-decode/review.md). No search for minimizing axes is timed. General sampling may require exponentially many states, exact real probabilities and dense transforms.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/two-extra
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~

The construction leaves open the general unit-scale case with two extra rows at rank width. Can activating both rows in a single draw handle all the orientations where (2) fails? Clipping, pricing transforms and other quantizers in [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) are outside this model.
