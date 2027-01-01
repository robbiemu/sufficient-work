# A shared mask for a supplied real circulant

Write $T$ for a real circulant given by its length-$d$ first column. Let $x_i$ be $m\ge1$ real input vectors and $\lambda=\sqrt{2\ln(4md)}$. There is a deterministic algorithm, costing $\widetilde O(md)$ including preparation, that returns one sign vector $s$ with
$$
 \|T D_s x_i\|_\infty\le\left(\lambda-\frac1{4\lambda}\right)V_i,\qquad
 V_i^2=\max_p\sum_j T_{pj}^2 x_{ij}^2 . \tag{1}
$$
Here $D_s$ is diagonal with entries $s_j$. We use the [third draft's arithmetic model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex), including its large-register convention. All $V_i$ follow by convolution with the squared generator. The same proof allows a different supplied real circulant for each input, with a common mask across all of them.

For the [sign word](phase.md), $V_i=\|x_i\|_2/\sqrt d$ exactly. Orthogonality is unnecessary for this peak result. For its orthogonal correction one obtains the bound with that scale multiplied by $1+O(\sqrt\epsilon)$, and the exact scale on flat inputs since all rows have norm one. A general orthogonal circulant can have much larger $V_i$ for some inputs. In particular even $T=I$ is circulant.

## A second, data-dependent criterion

Suppose $|dT_{pj}^2-1|\le1/2$. Write
$$
 b_{pj}=dT_{pj}^2-1,\qquad w_{ij}=\lambda^2 x_{ij}^2/\|x_i\|_2^2,\qquad
 A_i=\sum_j\min(w_{ij}^2,w_{ij}).
$$
For zero rows take $w_{ij}=0$. If
$$
 \frac1{md}\sum_{i,p}\exp\left(\frac12\sum_j b_{pj}w_{ij}-A_i/384\right)\le 5/4, \tag{2}
$$
the same time bound suffices to select signs with
$$
 \|T D_s x_i\|_\infty\le\left(\lambda-\frac1{4\lambda}\right)\|x_i\|_2/\sqrt d.
$$
This is an alternative run with a different normalization. Condition (2) is checkable by cyclic convolution. For sufficiently flat orthogonal circulants a [shared column permutation](permutation.md) can always enforce it. Without that permission, [a single vector can obstruct the target](fixed.md).

## The product bound

Use scales $a_i=V_i$ for (1) or $a_i=\|x_i\|_2/\sqrt d$ for (2). Omit terms with zero scale by setting all their normalized entries to zero. In (1) a zero scale implies every signed output vanishes. For each oriented row $r=(i,p,\sigma)$, $\sigma=\pm1$, let $y_{rj}=\sigma\lambda T_{pj}x_{ij}/a_i$. Its row norm is at most $2\lambda$. Put
$$
 t(y)=\frac{3y}{3+y^2}.
$$
For $s=\pm1$,
$$
 s y\le \ln(1+s\,t(y))+\frac12 y^2-\frac1{96}\min(y^4,y^2). \tag{3}
$$
Indeed for $s=1$ the derivative of $\ln(1+t(y))-y+y^2/2$ is
$$
 \frac{y^3(y^2+2y+3)}{(y^2+3)(y^2+3y+3)}.
$$
It has the sign of $y$ and magnitude at least $|y|^3/(6(y^2+3))$, since $y^2+2y+3\ge(y^2+3)/3$ and $y^2+3y+3\le2(y^2+3)$. Integrating from zero gives at least $y^4/(24(y^2+3))$. Use oddness of $t$ for the other sign.

Take $M=2md$ and initialize $W_r^0=e^{f_r}/M$, with $f_r=0$ in (1) and $f_r$ the exponent in (2) otherwise. Then $\sum_r W_r^0\le5/4$. The sum over $j$ of the last two terms in (3) is at most $\lambda^2/2+f_r$. In the second case use $y_{rj}^2\ge w_{ij}/2$, so $\min(y_{rj}^4,y_{rj}^2)\ge\min(w_{ij}^2,w_{ij})/4$.

## Generate a direction circuit without expanding the rows

Let $g$ be the maximum absolute entry of $T$. Round $T_{pj}/g$ and $\sigma\lambda g x_{ij}/a_i$ toward zero on a common dyadic grid of spacing at most $1/(4096d(1+2\lambda))$. Take zeros for undefined ratios. The factors are bounded by one and $2\lambda$ respectively. In case (1), every column contains an entry of magnitude $g$. In case (2), use the entry bound directly. Call the product $y'_{rj}$. The sum of the absolute errors in each row is at most $1/4096$, and row norms do not increase. Since $|t'|\le1$ and $|t|\le\sqrt3/2<7/8$, replacing $y$ by $y'$ in the log terms of (3) costs at most $1/512$ per row in total.

Use the parameters $L,D,C,B,K,h,T_{\rm steps},Q$ of Section 2 of the third draft, in particular $C=\lceil\lambda e^4\rceil$, $B=2CD$, $h=1/K$, $T_{\rm steps}=128LK^2$ and $Q=dK^2$. Start the sign variables $z$ at zero and freeze endpoints. For each live column the logarithmic derivative of the product with factors $1+t(y')z_j$ is
$$
 c_{rj}=\frac{3y'}{3+(y')^2+3y'z_j}.
$$
Set $c=0$ on frozen columns. The denominator $D_{rj}$ is between $3/4$ and $H=\lceil3+4\lambda^2+6\lambda\rceil$. Thus $\|c_{r,:}\|_2\le8\lambda\le C$. Use
$$
 \widehat c_{rj}=\frac{3y'}H\sum_{\ell=0}^{J-1}(1-D_{rj}/H)^\ell,\qquad
 J=\left\lceil(4H/3)\ln(8\lambda Q)\right\rceil
$$
on live columns and zero elsewhere. This is a relative contraction of $c$ with absolute error at most $1/Q$.

The matrix $\widehat c/C$ is the map needed by the [direction operation](balance.md#the-direction-operation). The operation alone costs $\widetilde O(S_G+md)$ on $2md$ rows even for large $m$. In its proof set the padded row count to $2md$ and $L_0=\lceil\ln(64\cdot2md)\rceil$. The restriction on the row factor in the later projection argument in that file is unused. All the block queries here have polylogarithmic degree in $4md$.

To see the circuit, expand the geometric polynomial in $y'$ and $z_j$. It has polylogarithmically many monomials. Each monomial in $y'$ uses a pointwise power of the rounded generator and a matching power of the rounded input factors. Multiply by the column factor including the live indicator and any $z_j$ power, then convolve with the powered generator. Do this per input and orientation. The grid denominators, $H$, $C$ and $K$ raised to the largest necessary powers give a common denominator of polylogarithmic bit length. Powers, expansions, circuit preparation and all convolutions take $\widetilde O(md)$ per step. No individual rounding of $md^2$ numbers occurs.

## Complete the walk

In the draft's walk keep $W_r\ge W_r^0\prod_j(1+t(y'_{rj})z_j)$, starting with equality. Apply the direction operation with the current weights. Writing $Z_r=c_{r,:}\rho$ and $v_r=\|c_{r,:}\|_2^2$ gives
$$
 |\widehat Z_r|\le B/2,\quad |Z_r-\widehat Z_r|\le d/Q=h^2,\quad
 \widehat v_r\le v_r\le C^2,\quad
 \sum_r W_r(\widehat Z_r^2-\widehat v_r)\le0.
$$
The singletons query gives $\widehat v_r$. These are exactly the bounds used in the draft's Taylor estimate. For the live move $\pm h\rho$, multiply the weights by
$$
 1\pm h\widehat Z_r+h^2(\widehat Z_r^2-\widehat v_r)/2+12h^3B^3.
$$
The estimate preserves the invariant. Choose the orientation minimizing the new weight sum plus $(1-h^2)^{-t}\sum_j(1-z_j^2)/(10d)$ at the new time $t$. The potential starts at most $1.35$, so the draft's multiplicative estimate gives a final value at most $1.35\exp(128\cdot12\cdot10^{-6})<3/2$. Its grid argument forces every coordinate to an endpoint.

For the resulting $s$, summing (3) and using the invariant gives
$$
 \sum_j s_j y_{rj}
 <\lambda^2/2+f_r+\ln(3M/2)-f_r+1/512
 =\lambda^2-\ln(4/3)+1/512
 <\lambda^2-1/4 .
$$
Using both orientations proves the asserted bounds. The final transformed vectors and peak checks each take $\widetilde O(md)$ including access. The proof depends on the cyclic structure for the entrywise powers. It does not supply a fast compiler for an arbitrary raw Hadamard.
