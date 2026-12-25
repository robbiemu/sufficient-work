# The deterministic budget for two scaled partial isometries

For two nonzero products proportional to partial isometries, an optimum exists that assigns whole principal planes to the two tasks and splits at most one plane. This holds for every feasible budget and every list of positive folded principal angles. Mixing coordinates from distinct planes cannot lower the deterministic loss.

The converse has two parts. [Frame reduction](frame-reduction.md) approximates the image of each transformed product by lines on disjoint coordinate pairs. It pays separately for the rotations of those lines, the angular error of the approximation and the dimensions left out. [The matching argument](matching-budget.md) converts the two lists of disjoint rotations, which may use quite different pairs of coordinates, into an allocation of the actual folded angles. Both parts are needed because two arbitrary lists satisfying the clipped inequalities in the earlier note need not admit the allocation.

## Model

Use the product-unbiased model of `artifacts/tc-overnight/shared/theory/principal-angles.md` at SHA-256 `50cdb619eedd793f5bd60b3ec9319e25dcbc32884952280cdf022e44e5799cbb`, checked in `artifacts/tc-overnight/reviews/principal/review.md`. Its gauge construction is also in `nuclear-axes.md` at SHA-256 `2512aac4d8a47abe1cc993accc0d7ba6cdf0202774aebca95c2cee8b0a07a00f`, checked in `artifacts/tc-overnight/reviews/axes/review.md`.

Let $C_t=AB_t$ with $A$ of size $m\times k$ and $B_t$ of size $k\times n_t$ for $t=1,2$. Assume $C_t C_t^\top=s_t^2 P_{S_t}$ where $S_t=\operatorname{im}C_t$ has positive rank $r_t$, $P$ denotes orthogonal projection and $0<s_t\le1$. Take common orthogonal left axes $L$, private orthogonal right axes $R_t$ and a common $G\in GL(k)$, all fixed deterministically. The entries of $LAG$ and $G^{-1}B_t R_t^\top$ must lie in $[-1,1]$. Use adjacent mean-preserving rounding to $\{-1,0,1\}$ with a single shared weight decode $U$ and private input decodes $V_t$. Require
$$
 \mathbb E UV_t=T_t=LC_t R_t^\top,\qquad
 D_t=\mathbb E\|UV_t-T_t\|_F^2 .
$$
Any coupling meeting the assumptions is allowed. The scalar format uses $2k(m+n_1+n_2)$ bits. Real axes are free side information. This theorem gives neither a finite charge for those axes nor a running time for applying the transforms.

Write
$$
 N_t=r_t(s_t-s_t^2),\qquad E_t=(D_t-N_t)/s_t,\qquad
 \ell=\pi/4,\quad f(x)=\cos x+\sin x-1\ \ (0\le x\le\ell),\quad d=f(\ell)=\sqrt2-1.
$$
Fold each principal angle $u$ of $S_1,S_2$ to $\min(u,\pi/2-u)$. Denote the resulting positive angles by $p_1,\ldots,p_h$, with zeros omitted. Put $w_i=f(p_i)$, $F=\sum_i w_i$, and
$$
 I(y)=f^{-1}(y)=\ell-\arccos((1+y)/\sqrt2),\qquad 0\le y\le d.
$$

## Formula

For budget $D_2\le b$ put $B=(b-N_2)/s_2$. Negative $B$ is infeasible. For $B\ge F$ the minimum on task 1 is $N_1$. For $0\le B<F$ it is
$$
 \boxed{N_1+s_1\min_{J,i}
  \left[\sum_{j\notin J\cup\{i\}} w_j + f\big(p_i-I(B-W_J)\big)\right]},
 \qquad W_J=\sum_{j\in J}w_j ,
$$
where $J\subseteq\{1,\ldots,h\}$, $i\notin J$ and $0\le B-W_J\le w_i$. Any ordering of the planes yields at least one candidate by taking a prefix. The formula uses a finite search and makes no claim that enumerating subsets is efficient.

For two angles $q\le p$, the central interval $f(q)\le B\le f(p)$ has normalized optimum
$$
 \min\{f(p-I(B-f(q))),\ f(q)+f(p-I(B))\}.
$$
As a check, when all positive folds are equal the choice of subset depends only on its size, giving the equal-fold formula of the earlier note.

## Allocation and attainment

An allocation of two costs $a_1,a_2$ to a list $p$ means numbers $x_{1i},x_{2i}\ge0$ with
$$
 x_{1i}+x_{2i}=p_i,\qquad \sum_i f(x_{ti})\le a_t.
$$
The proof below gives an allocation at costs $E_1,E_2$ for every allowed policy. Conversely, every such allocation yields a policy with normalized costs exactly $\sum_i f(x_{ti})$.

To realize such an allocation, in each principal plane take common axes along a shortest arc modulo $\pi/2$ between the preferred coordinate line pairs, at distances $x_{ti}$ from them. On the remaining space the two projections commute, so use a common eigenbasis. Place the active directions first and extend through $\operatorname{im}A$ before its orthogonal complement. Choose private right axes putting each task's singular vectors on separate columns. The sum of absolute entries of $T_t/s_t$ is then $r_t+\sum_i f(x_{ti})$. As in the pinned construction, take lifts of the first $\operatorname{rank}A$ axes through $LA$ as columns of $G$ and complete with a sufficiently large finite multiple of a basis of $\ker A$. The rounded weight is a deterministic partial identity. The active input rows equal the corresponding target rows, in range by $s_t\le1$, and scaling the kernel makes all other rows of both inputs in range. Adjacent input rounding attains those costs.

To minimize at $0\le B<F$, one may spend all of $B$ since increasing any remaining share of task 2 can only help task 1. In the variables $y_i=f(x_{2i})\in[0,w_i]$, each term $f(p_i-I(y_i))$ is concave since $f$ is concave increasing and $I$ convex increasing. If two variables are interior, fix their sum and move them to an endpoint in a direction that does not increase the objective. Repetition leaves at most one interior variable and proves the finite formula once the converse is established.

## Transport of folded angles

Two facts allow us to use approximations. In both, lists of folds are sorted decreasingly and padded with zeros when needed.

* If one subspace moves to another of the same dimension, the sum of absolute changes of the sorted folds is at most the sum of the ordinary, unfolded principal angles of the move. Call this latter sum the angular distance.
* Adding one dimension to one subspace gives a new list $p'$ with $p'_{i+1}\le p_i$ for every $i$.

For the second statement, the number of folds above $u$ equals the number of eigenvalues in $(\sin^2 u,\cos^2 u)$ of $W^\top P_T W$ for an orthonormal frame $W$ of one space and projection $P_T$ onto the other. Interlacing changes the count by at most one under a single dimension change. Symmetry follows from singular values of the cross matrix.

For the first statement, the angular motion proof in the pinned principal-angle note works for any piecewise linear 1-Lipschitz function $a$ of the folded angle with $a(0)=0$. In brief, rotate matched principal vectors at constant speeds through their mutually orthogonal planes. For the moving frame $W$ one has $W^\top W'=0$ and $\|W'\|_*$ equal to the angular distance. Put $K=W^\top P_T W$. For a smooth function $g$ satisfying $2\sqrt{u(1-u)}\,|g'(u)|\le1$, the derivative of $\operatorname{tr}g(K)$ is $\operatorname{tr}(g'(K)K')$, bounded in magnitude by $\|W'\|_*$. Indeed the residual $(I-WW^\top)P_T W$ has Gram matrix $K-K^2$, so twice this residual times $g'(K)$ has operator norm at most one. Polynomial approximation of the derivative proves the trace identity in integrated form. Smoothing the slopes in $v=\arcsin\sqrt u$ of $a(\min(v,\pi/2-v))$, keeping their absolute values at most one and making them zero near the endpoints, gives the same comparison for the sum of $a$ on the folds by uniform convergence. Finally let the slope of $a$ be the sign of the difference of the two fold counts above each threshold. Integrating the resulting absolute count difference equals the sum of absolute sorted differences, since at each threshold the two sorted upper sets are nested.

An allocation can therefore be transported under a move of distance $z$ by paying at most an extra $z$ on the moving side. Shorten any shares when their total needs to decrease and put increases on that side, using $0\le f'\le1$. Under a dimension addition it suffices to spend at most $d$ on the moving side. Pay the largest new angle there and shorten the former allocation index by index for the remaining angles.

## Converse

By integrality and product unbiasedness, each output entry $Z$ satisfies $\mathbb E Z^2\ge |\mathbb E Z|$. Hence for $M_t=T_t/s_t$,
$$
 E_t\ge \|M_t\|_{1,e}-r_t,\qquad \|M\|_{1,e}=\sum_{ij}|M_{ij}|.
$$
Each $M_t$ is a partial isometry.

Call a space a **matching** here if it has an orthonormal basis of coordinate vectors and unit vectors on pairs of coordinates, with all supports mutually disjoint. A pair contributes $f(u)$ to its cost when its unit vector makes angle $u\le\ell$ with its nearer coordinate line. Singletons cost zero.

By [frame reduction](frame-reduction.md), for each task there is a $k_t'$-dimensional subspace $S_t'\subseteq LS_t$ and a matching $W_t$ of that dimension with cost $a_t$ satisfying
$$
 a_t+\operatorname{dist}(W_t,S_t')+d(r_t-k_t')\le E_t .
$$
By [the matching argument](matching-budget.md), the folds of $W_1,W_2$ admit an allocation at $a_1,a_2$. Move both matchings to their respective $S_t'$ and then add back the omitted dimensions, one at a time. The two transport facts give an allocation of the folds of $LS_1,LS_2$ at $E_1,E_2$, as claimed. A common orthogonal map leaves the principal angles unchanged.

## Example, limitation and replay

Let $A=I_4$, $C_1=[e_1,e_3]$ and $C_2=[(4e_1+3e_2)/5,(40e_3+9e_4)/41]$. Then $p=\arctan(3/4)$ and $q=\arctan(9/40)$. At $B=1172/3485$ take the smaller plane in full on task 2 and split the other at $x=\arctan(13/84)$. One gets $B=f(q)+f(x)$ and $f(p-x)=6/17$. This is the lower of the two central candidates. Indeed $6/17>B$, and convexity of $I$ gives $I(B)+I(6/17-f(q))\le I(6/17)+I(B-f(q))=p$. In contrast the clipped relaxation allows two lists each containing only $\arctan(36/77)$ and zeros. Twice that angle exceeds $p+q$, so every clipped lower bound holds, but both costs are $28/85<B$. The extra geometric restriction is essential.

For a three-plane interior budget append $r=\arctan(5/12)$ to $p,q$. The replay uses common coordinate planes and orthonormal columns. Take $x=\arctan(11/60)$, so $q-x=\arctan(100/2499)$. Task 2 pays $f(r)+f(x)=374/793$ and task 1 pays $f(p)+f(q-x)=5492/12505$. The budget is above every single whole-plane cost and below every two-plane cost. There are six choices of a whole plane and a split plane. The script verifies that this choice uniquely minimizes the six expressions by squaring the positive sides in the formula
$$
 f(t-I(y))=\cos t\sqrt{2-(1+y)^2}+\sin t(1+y)-1 .
$$
It also integrates adjacent rounding exactly with a shared uniform draw.

The proof uses flat nonzero singular spectra in the frame reduction. If the images coincide but the left Grams do not commute, every folded angle vanishes while the separate minima can still conflict. A next question is whether the same allocation result holds when only the nontrivial principal planes have the least singular scales and the remaining directions have arbitrary commuting Grams. This theorem does not cover biased products, clipping, deterministic rounding to a nearest grid or a total communication rate that charges the axes.

Run `python3 -B certify_planes.py` and compare with `certify_planes.txt`. The rational interval certificate in that script is part of the proof of the scalar comparison in [frame reduction](frame-reduction.md). Its remaining checks include endpoints of analytic estimates and exact small examples. No sampling is used to establish a general claim.
