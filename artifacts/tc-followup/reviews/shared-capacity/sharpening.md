# Width within four slots for a shared-input family

This is a new derivation for independent challenge, separate from the [internal review](review.md). Use the [averaged contract](../../axes/averaged.md#contract), including its free real transforms and its conditional scalar marginals. Write $k_*(t)$ for the least padded width giving both floors in the [boundary example](../../axes/averaged-width.md#the-boundary-example), with as many modes as needed. Put
$$
 c=\sqrt{1-t^2},\quad a=c^2+t^3,\quad
 g_1=t(c^2+t),\quad g_2=tc(1-t),\quad d=g_1+g_2 .
$$
For $0<t\le 1/2$ define
$$
 p=\lceil1/d\rceil,\qquad
 K=\frac{\max\{d,(1+g_1-g_2)/2\}}{g_2}.
$$
Then
$$
 \boxed{\quad p\ \le\
 \left\lceil\frac{1+(1+g_2)/K}{d}\right\rceil
 \ \le\ k_*(t)\ \le\ p+4.\quad} \tag{1}
$$
Two modes attain the upper bound. In particular $2t k_*(t)\to 1$ as $t\downarrow0$, since $d/t\to2$. At $t=1/16$ the bounds are **10 through 13**. For the lower bound use $0.998<c<0.999$ and bound $g_2$ below in the numerator and above in the denominator. The term inside the ceiling is at least $1694914784/188227829>9$.

## What an active mode must transmit

The [rigidity argument](../../axes/averaged-width.md#the-boundary-example) forces one case with $(W_1,W_2)=(I_2,v)$ and probability $t$. Every mode contributing to this case has these restored outputs almost surely. Its axes are fixed. Signed permutations of the rounded rows and columns preserve the grid and conditional marginals. Since the second product occupies the line of $v$ and $LR_1^\top$ is a signed permutation, we may take
$$
 L=R_1=\begin{pmatrix}c&t\\-t&c\end{pmatrix},\qquad R_2=1 .
$$
Consequently $Y_2=Y_1g$ with $g=(g_1,g_2)^\top=Lh$, $h=(tc,t)^\top$. The mode requires
$$
 XY_1=T_1=\begin{pmatrix} a&-g_2\\-g_2&g_1\end{pmatrix},
 \qquad XY_2=t e_1,\qquad UV_1=I_2,\qquad UV_2=e_1 .
$$
Here $0<g_2<g_1$ and $d\le t(2-t^2)<1$. Each second-input scalar is nonzero with probability at most $d$, giving $k\ge p$.

For the stronger lower bound flip inner signs to make every second-input center nonnegative. At one inner position let $(u,b)$ be its first-input center row, $z=g_1u+g_2b\ge0$ its second-input center, and $\alpha$ its first weight center in row one. Write $P$ for the probability that the row-one weight and second input contribute $+1$ here. Then $P\le z\le d$, and
$$
                    P-\alpha b\le K(d-P).                       \tag{2}
$$
Indeed if $\alpha<0$ then $P=0$ and $Kd\ge1$. Otherwise $\alpha\ge P$. For $b\ge0$ use $P-\alpha b\le d(1-b)$. For $b<0$ use
$$
 P-\alpha b\le g_1+(g_2-1)b\le (1+g_1-g_2)(1-b)/2 .
$$
The last inequality follows from $(1-d)(1+b)\ge0$. Both cases use $d-P\ge g_2(1-b)$. Summing (2) gives $1+g_2\le K(kd-1)$ because $\sum P\ge1$ and $\sum\alpha b=-g_2$.

For fixed width violating this bound the loss gap is strictly positive, even if the number of modes is unrestricted. Enlarge the single-mode set by allowing arbitrary in-range centers satisfying the graph relation in the chosen axes and the two real product identities. Drop the exact rank constraints. Axes, centers and probability vectors on the finite ternary draws now range over a compact set. Adjacent marginals are closed equations using the positive and negative parts of the centers. The convex hull of the restored means and second moments is compact. At the required means simultaneous equality would still force the same rigid modes and (2). Thus the sum of the two losses has a positive gap over the sum of the floors. The mean slice is nonempty, for example by ordinary independent rounding of the given factors.

## Four additional slots suffice

Use the axes above in the active mode. In every slot use $Y_2=Y_1g$. The following three blocks may be sampled independently. Put $\delta=1-a=t^2(1-t)$ and $w=(-1,1)^\top$.

1. In $p$ slots use $Y_1=(1,1)$ throughout. Choose a uniform position $J$ and place the sole nonzero weight column $e_1$ there. Put a one in $V_2$ there. At all other positions put ones together with probability $(pd-1)/(p-1)$ and zeros otherwise. Each weight center is $e_1/p$ and each second-input center is $d$. The realized products are $e_1(1,1)$ and $e_1$.
2. In two slots place $w$ and first-input row $(0,1)$ together at a uniform position. At the other position use an extra weight $-e_1$ with probability $2(g_2+\delta)$, a second-input one with probability $g_2$, and neither otherwise. These options are disjoint and all unspecified entries are zero. They fit because $3g_2+2\delta=t(1-t)(3c+2t)\le1$. Each weight center is $w/2-(g_2+\delta)e_1$ and each input center is $(0,1,g_2)/2$. The realized products are $w e_2^\top$ and zero.
3. For each $\sigma\in\{-1,1\}$ add one slot with centers
   $$
   x_\sigma=\binom{-1/2+\delta}{g_1-1/2}
                     +\sigma\binom{-\delta}{-g_2},
   \qquad y_\sigma=(\sigma,1,\sigma g_1+g_2)/2 .
   $$
   Every entry has magnitude at most $1/2$ since $2\delta\le1$, $g_1\ge g_2$ and $d\le1$. Flip a fair coin to round twice one side adjacently, with zero on the other side. This gives the required scalar laws and zero realized products.

The last two slots add $(-\delta,-g_2)^\top$ and $(-1/2+\delta,g_1-1/2)^\top$ to the two columns of the real first product. Summing all three blocks gives precisely $T_1$, hence $T_1g=t e_1$. The rounded first product is $e_1(1,1)+w e_2^\top=I_2$. Only the first block contributes to the rounded second product.

In the remaining mode take identity axes. In two slots use first-input row $(1,0)$ throughout, a single $e_1$ weight at a uniform position and a second-input one at the other position with probability $2tc$. Use two further slots with centers $t e_2$ and $(0,1,t)/2$, applying the fair coin of step 3. Their realized products vanish. Pad to width $p+4$. These blocks give the required real products, with rounded products $e_1e_1^\top$ and zero.

In both modes the invertible real first product forces full image for the weight and rank two for the first input. The graph identity gives the exact joint row space, so [the orbit lemma](../../axes/finite-width.md#realizing-the-answer) supplies an invertible gauge. Averaging with probabilities $t,1-t$ gives both required means and losses $t-t^2$. The payload at this width is $10(p+4)+1$ bits, including padding.

## Same products, ranks and $\gamma$, different answers

For (W4) alone the proof works with the larger parameter
$$
 \Gamma=\min_{i,\ u\in\operatorname{row}C_i,\ \|u\|=1}
             \|\Pi_{\operatorname{row}B}\iota_i u\| .
$$
Use the same empty-set convention as [the original test](../../axes/averaged-width.md#a-check-on-the-original-factors). Every occupied private axis at the floors belongs to the individual row space. In (W5) an axis may have a component outside it, and projection onto the larger space can allow cancellation with that component.

Set $k=21$, $t=168/7057$, $c=7055/7057$, and pad the following factors with zeros.
$$
 A=[I_2\ \ 0],\qquad B_1=\operatorname{diag}(1,t,1),\qquad
 B_2=(tc,t^2,\eta)^\top,\qquad \eta\in\{0,1\}.
$$
Both have the same products, ranks $a_{\rm rank}=2$, $b_{\rm rank}=3$, $r=2$, $(q_1,q_2)=(2,1)$ and individual input ranks $(3,1)$. In both cases $S$ is the graph of $h$ with the third coordinate zero, giving the same small $\gamma$.

For $\eta=0$, the active first-product signed partial permutation forces the first two columns of $R_1$ to be supported on just two coordinates. Thus $\|R_1(tc,t,0)^\top\|_1\le\sqrt{2}\|h\|_2\le2t$. The old obstruction already applies since $2kt=7056/7057<1$.

For $\eta=1$, the row space of $B$ is the graph of $z=(tc,t,1)^\top$ with $1\le\|z\|^2\le2$. Projection of a first-block unit vector onto that graph has norm at least $1/\sqrt{1+\|z\|^2}$ and that of the second-block unit vector has norm $\|z\|/\sqrt{1+\|z\|^2}$. Thus $\Gamma\ge1/\sqrt3$ and (W4) with $\Gamma$ takes $2+3+4+4(2+1)=21$ slots. Both floors are attained in two modes. The difference comes from a direction annihilated by the weight, available for the second input in only one factorization.

[Exact checks](check.py) · [Output](check.txt) · [Original statement](../../axes/averaged-width.md)
