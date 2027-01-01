# The well-conditioned line is exactly a row-sum problem

The [one-direction target](dense.md#a-sufficient-problem) includes a line encoding a prescribed product. What if one assumes **constant** conditioning, known dimension, a uniform upper bound on leverage and even an anchor? The full row-sum problem remains, and at dimension one the converse holds too.

Use dyadic orders and deterministic [charged work](../kh-sprint-2026-12-19/h1/scan.md#statement). The following tasks are equivalent up to polylogarithms at the near-linear scale. The same is true in scalar probes with free computation.

1. Return the exact vector $A\mathbf1$ for a supplied raw order-$d$ sign Hadamard $A$.
2. Specify half the rows and half the columns of a supplied normalized sign Hadamard of order $2n$. Write $C$ for this square submatrix, still scaled by $1/\sqrt{2n}$. Its kernel is a line with unit vector $l$, $\|l\|_\infty\le12/\sqrt n$, a given index $i$ has $l_i\ge1/\sqrt n$ after orientation, and all nonzero singular values are at least $2^{-25}$. Return **any** unit vector $x$ with $\|Cx\|_2\le n^{-2}$.
3. On the same promise return just the signs of $l$ oriented at $i$, requiring correctness only where $|l_j|\ge n^{-2}$.

The reduction using task 2 to get row sums can even omit the anchor from the solver input. The algorithm using products to find the line uses the known anchor. Item 3 can allow a known polylogarithmic number of additional wrong signs. All estimates are for sufficiently large orders. Bounded orders can use direct scans and elimination.

## A constant number of gates

If needed first double $A$ by a two-point Walsh tensor to obtain a square dyadic order and read the sums on the constant outer row, dividing by two. Now $d=4^h$, $H=A/\sqrt d$, $W$ is normalized Walsh, $g(j)=(-1)^{\sum_{r=0}^{h-1} j_{2r}j_{2r+1}}$, $F=W\operatorname{diag}(g)$ and $G=FW$. All are normalized sign Hadamards. In particular $G_{ij}=g(i\oplus j)/\sqrt d$ by the four-point identity tensored $h$ times.

Take five registers $te_0,u,v,z,y$ of length $d$, the first supported on coordinate 0 and the second on its complement. Impose
$$
 P_{\ne0}W(te_0+u)=0,\qquad Gte_0-Fv=0,\qquad
 Hv-Wz=0,\qquad Gz-Fy=0.                                         \tag{1}
$$
The first equation makes $te_0+u=t\mathbf1$. The others give
$$
 v=t\mathbf1/\sqrt d,\qquad z=WHv,\qquad y=Wz=t A\mathbf1/d.
$$
Three more registers of norm $|t|$ suffice, with no long chain of rescalings. At $t=1$ the peak is one.

Use the [outer Walsh construction](../hs-cube/equations.md#one-raw-sign-hadamard-with-selected-equations) with both outer orders 16. Give each register two redundant copies in slots $2j,2j+1$ for $0\le j<5$. For outer block row $a$ choose normalized sign Hadamards $B_{ab}$ as follows.

* In row 0 put $(W,-W)$ on each pair. Rows 1 through 5 reverse one respective pair.
* In rows 6 through 9 put the signed coefficient of the corresponding equation (1) in both places of each occurring pair, and $(W,-W)$ on absent pairs.
* Fill all unused blocks with $W$.

With raw Walsh signs $w$, use the normalized order-$N=256d$ matrix
$$
 U[(a,\ell,p),(b,k,j)]=w_{\ell b}(B_{ab})_{pj} w_{ak}/16.
$$
This applies two normalized Walsh layers with independent orthogonal middle blocks. Select $X$ in the ten input slots at $k=0$ on the respective supports, and $Y$ in rows 0 through 9 at $\ell=0$, omitting only $(6,0,0)$. Set $E=P_YU|_X$. Its first six blocks force equal copies and the remaining ones impose (1). Every simulated sign uses at most one sign of $A$.

Apply the [half-support doubling](dense.md#compiling-linear-constraints) to $U,X,Y$. The resulting $C$ has side $n=2N=512d$. Its exact kernel consists of $((b,0),(0,b))$ on the allowed coordinates, where $b$ is the vector of paired registers in $\ker E$, zero-padded. For $t=1$ the squared norm is $4(d+3)$ and the peak is one. A plus copy of $t$ is the anchor. These constants imply both coordinate promises, including the factor 12.

## The gap and decoding

Write $\delta=\|Eb\|_2$ for arbitrary paired data. Subtract each reversal from row 0. Each pair difference has norm at most $16\delta$. Replacing all second copies by first ones now leaves each of (1) with error at most $(16+5\cdot16)\delta/2=48\delta$. The first two registers combined differ from their mean times $\mathbf1$ by at most $48\delta$ by Walsh orthogonality. Choose the mean as the corrected scalar. The errors on $v,z,y$ relative to this corrected solution are at most $96,144,192$ times $\delta$ respectively by isometry and the triangle inequality. Summing even the individual register norms of the corrections and copy differences gives
$$
              \operatorname{dist}(b,\ker E)\le2048\|Eb\|.
$$
In the doubling write the allowed input as $(x_0,w')$, $x_0=(b,0)$. For the orthogonal involution $D'$ there, $\|D'x_0-w'\|=\sqrt2\|Cx\|$. Its restriction back onto the allowed first support is $E^\top E$, and $w'$ vanishes there. Thus $b$ is within $2048^2\sqrt2\|Cx\|$ of an exact register vector. Correcting the other part too gives
$$
 \operatorname{dist}(x,\ker C)\le(2\cdot2048^2+1)\sqrt2\|Cx\|
                                  < 2^{25}\|Cx\|\quad(Cx\ne0).
$$

An answer to item 2 is within $2^{25}n^{-2}$ of a multiple of $l$ whose coefficient has absolute value at least $1/2$. The observed anchor has magnitude $\Omega(n^{-1/2})$. Taking the ratio $d\widehat y/\widehat t$ in plus slots therefore incurs $O(d\sqrt n\, n^{-2})=o(1)$ absolute error per coordinate. Round in the polynomial range by comparisons. The global sign cancels.

For item 3, at every nonzero sum the oriented unit vector has corresponding coordinate of magnitude at least $1/(2d\sqrt{d+3})>n^{-2}$. We get correct majority signs on nonzero sums with arbitrary answers at zeros, up to the allowed additional errors. Apply the [charged comparison procedure](threshold.md#unreliable-flags) at threshold zero. Its biased tests put both outcomes strictly away from zero, and the polylogarithmic repetitions tolerate the extra errors. Order doubling preserves a nonzero sign on the designated outer row, so it also works in this use. This proves sufficiency even of signs.

## From products back to a line

Row sums allow bounded-integer products in either orientation by column signing, subtraction and bit expansion on the supplied table and its transpose. Iterate $I-C^\top C$ on the anchor basis vector. Its limit is $l_i l$, with norm at least $1/\sqrt n$. Off the line the contraction factor is at most $1-2^{-50}$. Hence $O(\log n)$ iterations with a large absolute constant give error at most $n^{-8}$.

For example, round each current vector to multiples of $n^{-12}$ by comparisons before the step. A rounded step on $v$ is computed as $v-B^\top Bv/(2n)$ for $B=\sqrt{2n}\,C$, padding the signed inputs on the prescribed supports. After clearing the common scale both product inputs have polynomial magnitude. Orthogonal contraction gives cumulative error at most $O(\log n)\sqrt n\,n^{-12}$, and norms stay below two. Normalize the result in the exact-real model. Its distance from $l$ is $O(n^{-15/2})$, enough for the two output specifications. This is an asymptotic reduction with a poor constant.

## Checks and boundary

Run `python3 -B artifacts/hs-actions/line_check.py` with Python 3.12 or later. At $d=4$, $A=\sqrt d F$ gives row sums $(2,2,2,-2)$, rank 31 on 32 variables before doubling and final squared norm 28 at $t=1$. The check solves with integer elimination, verifies the full inner Gram and compares a compressed, rounded $2^{34}$-th power on the anchor to the projection. At $d=16$ a signed layout and its transpose have rank 127 and final squared norm 76. The missing Walsh output matters. Including it kills the line, and dropping another produces nullity two in these checks. No numerical estimate of a uniform singular gap is used.

This equivalence locates the product requirement **inside** the one-vector target. With high-dimensional kernels an anchor may have tiny projection, or a normalized projected coordinate may be spiky. Iteration alone does not select a long flat combination there. A [probe obstruction to row sums](../h-geometry/amplification.md) would settle HS negatively by the earlier amplification. There is no charged-time necessity claim for HS here.
