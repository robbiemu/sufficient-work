# A coordinate threshold for small ordinary angles

Provisional analytic result. Independent review pending. This direction is separate from the [nested rank bounds](../README.md) for larger ordinary angles.

For real subspaces $S,T$ of arbitrary ranks in any common finite output dimension, let
$$
 D(S)=\sum_j\|P_S e_j\|-\dim S,\qquad
 F(S,T)=\sum_i f(\theta_i),\qquad f(q)=\cos q+\sin q-1 .
$$
Use all paired ordinary principal angles $\theta_i\in[0,\pi/2]$. Unmatched dimensions contribute zero.

**Claim.** If every paired cosine is at least $12/13$, then $D(S)+D(T)\ge F(S,T)$ at every choice of coordinates.

Write $a=\arcsin(5/13)$, $s=5/13$, $c=12/13$, $b=f(a)=4/13$, $r=6/13$. Take $m=\dim S\le\dim T$ by swapping the spaces if needed. Rank zero is immediate. Let $H$ be spanned by every axis with $\|P_S e_j\|\ge r$, and put $k=\dim H$, $n=\min(k,m)$. Write $\delta_i$ for the $n$ ordinary angles of $S,H$, in increasing order. We will charge rank changes and rotations separately. For every coordinate subspace $H$,
$$
 F(H,T)\le D(T).
$$
Indeed split a frame with orthonormal columns for $T$ into the rows selected by $H$ and the remaining rows. Each sum of row lengths dominates the corresponding nuclear norm. Their singular values give cosines and sines with unit contributions for unmatched directions of $T$.

## The row charge

In the [capped coordinate argument](../../../reviews/cap-interlace/review.md#coordinates-and-angle-changes) replace the two tangents by secants. Define $J(x)=\sqrt{1-x}-(1-x)$ and $K(x)=\sqrt x-x$. Keep both functions unchanged up to $s^2$. From there continue each linearly by the secant through its value at $s^2$ and its value at $1-r^2$ for $J$ or $r^2$ for $K$. Call the new functions $\bar J,\bar K$. They are concave. They lie below the old functions throughout the intervals of selected deficits $1-\|P_S e_j\|^2\le1-r^2$ and unselected masses $\|P_S e_j\|^2\le r^2$, respectively.

Apply concavity to the diagonals of $I_H-P_H P_S P_H|_H$ and $P_{H^\perp}P_S P_{H^\perp}|_{H^\perp}$. Each diagonal is an average of eigenvalues with squared orthogonal entries. The first spectrum consists of $\sin^2\delta_i$ and $(k-m)_+$ additional ones. The second has the same positive paired values and $(m-k)_+$ additional ones, ignoring zeros. This follows by splitting the frame for $S$ as above. Now
$$
 \bar J(1)=\frac{cr}{c+r}=\frac4{13},\qquad
 \bar K(1)=\frac{(1-s)(1-r)}{s+r}=\frac{56}{143}>b .
$$
It follows that
$$
 D(S)\ge |m-k|b+\sum_{i=1}^n W(\sin^2\delta_i),\qquad
 W(x)=\begin{cases}
 f(\arcsin\sqrt x)&x\le s^2,\\
 b+\dfrac{91}{198}(x-s^2)&x\ge s^2 .
 \end{cases} \tag{1}
$$

## What the angles cost

Let $g(q)=f(\min(q,a))$ on $[0,\pi/2]$. Let $\beta_i$ be the **first** $n$ ordered angles of $H,T$. Then
$$
 F(S,T)\le |m-k|b+\sum_{i=1}^n \big[g(\delta_i)+g(\beta_i)\big],
 \qquad
 \beta_i\le\min(\pi/2,a+\delta_i). \tag{2}
$$

To see this, take the two $n$-spaces $S_0\subset S$, $H_0\subset H$ supplied by the paired principal vectors. Deleting $m-n$ dimensions in going from $S$ to $S_0$ can decrease the sum of $g$ by at most $(m-n)b$ by interlacing. On $S$ the sum was $F(S,T)$ by hypothesis.

Next rotate $S_0$ to $H_0$ one principal vector at a time. The angles to $T$ before and after each such rotation interlace the angles of their common fixed hyperplane, by compression of $P_T$. Thus the intervals between corresponding ordered angles have disjoint interiors. Their total length is at most the rotation angle $\delta$ by [angular transport](../../../reviews/principal-angles/review.md#perturbing-and-folding-the-angles). As $g$ has nonnegative decreasing derivative up to the cutoff and zero afterwards, the total change in its sum is at most $g(\delta)$.

Finally add $k-n$ dimensions from $H_0$ to $H$. Each addition can decrease the sum of $g$ on the first $n$ angles by at most $b$ by interlacing, padding by right angles if necessary. This gives the first part of (2). For the second part, in the span of the first $i$ principal vectors of $H_0$ towards $S_0$, each unit vector is within angle $\delta_i$ of $S$. Every unit vector of $S$ is within $a$ of $T$ since $m\le\dim T$ and all paired cosines are at least $c$. Use the spherical triangle inequality and the min-max formula for the $i$th angle of $H,T$.

## Paying for angles near the opposite endpoint

For $0\le\delta\le\pi/2$ put
$$
 E(\delta)=b-g\big((\pi/2-a-\delta)_+\big).
$$
Then $g(\beta_i)-f(\beta_i)\le E(\delta_i)$ by (2) and the symmetry of $f$ about $\pi/4$. We have
$$
 g(\delta)+E(\delta)\le W(\sin^2\delta). \tag{3}
$$
Indeed the extra term is zero up to $\pi/2-2a>a$. For the interval from $\pi/2-2a$ to $\pi/2-a$ one can check the chord directly. Write $x=\sin^2\delta$. Then
$$
 E(\delta)=1+b-(c+s)\sqrt{1-x}-(c-s)\sqrt x
$$
by the sine and cosine difference formulas. This is convex in $x$. Its left endpoint value is zero and its right endpoint value $b$ is at most $(91/198)(c^2-s^2)$. The interval starts above $s^2$ since $a<\pi/6$. Afterwards $E=b$ and $W$ only increases. This proves (3).

Now (1) pays the rank difference, the rotations and the correction in (2). The remaining terms sum to at most $F(H,T)\le D(T)$, proving the claim.

## Example, consequence and boundary

For the lines through $(4,3)/5$ and $(33,56)/65$, the cosine equals $12/13$. Both axes enter $H$ from the first line, giving $k=2$, $m=1$ and $\delta_1=\beta_1=0$. The rank difference costs exactly the target $4/13$ in (2). The first line has row excess $2/5$, enough to pay for it.

As a proposed consequence for [weighted support](../../../plans/weighted-planes.md), assume each product has a constant positive singular spectrum except at most one larger value per product. The [leading-line proof](../../polar-support/README.md#consequence-for-the-two-products) under its [reviewed hypotheses](../../../reviews/leading-charge/review.md) uses the full images only below both base scales. At all higher levels it uses a line paired with a line or a full image, or an empty space. Thus the present claim would suffice for that proof at every positive price on orthogonal reducing planes with $12/13\le\cos\alpha_i<1$ and no other active directions. For example use cosine-sine pairs $(12,5)/13,(24,7)/25,(40,9)/41$, scales $(1,1/2,1/2)$ and $(1/2,3/4,1/2)$. At second price $4/3$ the three minimum priced scales are $2/3,1/2,1/2$, giving support $8/39+3/25+4/41$. Applying prices changes only the objective. Integer outputs with conditional product means above the individual nuclear-minus-squared-Frobenius floors and [whole-plane attainment](../../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family) would give the conditional polygon with one extra mode bit in the shared-weight, in-range, adjacent ternary model with free transforms and unpriced product operator norms at most one.

The two rank charges can conflict at larger angles. For $(c,s)=(15,8)/17$ the cost $b=6/17$ requires $r\ge10/17$ to have $\bar J(1)\ge b$. But then $\bar K(1)\le7/34<b$ for the same secants. This rules out their simultaneous rank tests there. It leaves open the inequality in the gap between the small- and large-angle results, lists mixing both ranges and arbitrary higher-rank spectra.

The [rational replay](check.py) checks the constants and examples. The general argument above is analytic. Run from the repository root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/flat-rows/small-angles
python3.11 -B "$p/check.py" | diff -u "$p/check.txt" -
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
~~~
