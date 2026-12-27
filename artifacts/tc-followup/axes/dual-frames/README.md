# A second pair of dual frames for distant principal angles

Internal Codex AI investigation for [weighted support](../../plans/weighted-planes.md). Independent review pending. The argument uses the [mixed-cosine proof](../flat-rows/README.md) under its [checked hypotheses](../../reviews/flat-rows-check/review.md).

For real subspaces $S,T$ in any finite Euclidean space let
$$
 D(S)=\sum_j\|P_S e_j\|-\dim S,
 \qquad F(S,T)=\sum_i(c_i+s_i-1)
$$
in arbitrary orthonormal coordinates. Use the cosines and sines of all paired ordinary principal angles. Unpaired directions contribute zero.

**Claim.** $D(S)+D(T)\ge F(S,T)$ if all cosines belong to
$$
 [0,3/5]\cup\{c,1\},\qquad 0<s=\sqrt{1-c^2}\le 1/10000.
$$
The extra cosine $c$ can have any multiplicity. This permits angles on both sides of the gap between the checked mixed-cosine result and the [common-coordinate result](../../reviews/common-coordinates/review.md). The numerical cutoff is conservative.

## Why the complementary pair alone stalls

On a principal plane of cosine $c_i\in(0,1)$ let $X_i,Y_i$ be the projections of an axis $e$ on the unit lines $u_i,v_i$ signed for positive inner product. Let $p_i$ be the squared plane mass, $Q_i=X_iY_i/c_i$. The sum of $Q_i$ over axes is one. The baseline per plane
$$
 s_i p_i+(1+c_i-s_i)Q_i
$$
sums to $1+c_i+s_i$ and is exact on $u_i,v_i$ and both perpendicular lines. A rank correction uses a pair of row vectors $a,b$ with $\sum_e ab^\top=I$ and replaces $a^\top b$ by
$$
 \mathcal B(a,b)=\min\{1,(\|a\|\|b\|+a^\top b)/2\}.
$$
This cannot decrease the summed charge. As in the checked proof, project off the positive eigendirections of $(ab^\top+ba^\top)/2$ where the trace of its positive part exceeds one. Each such row removes at most one dimension.

The original pair $(X_i,Y_i)/\sqrt{c_i}$ contributes $Q_i$. The complementary pair $((c_iY_i-X_i)/s_i,(Y_i-c_iX_i)/s_i)/\sqrt{c_i}$ contributes $p_i-Q_i$. One can select either or both pairs on each plane since the two cross terms vanish.

**Obstruction.** No fixed finite nonnegative combination of these subset corrections makes the baseline a row lower bound on every axis, even for $(c_1,s_1)=(12,5)/13$, $(c_2,s_2)=(3,4)/5$.

* Place masses $24/25,1/25$ on the first internal bisector and $v_2^\perp$. Then $Q_1=1,Q_2=0$. The row length sum is $\sqrt{c_1}+\sqrt{c_1+s_2^2/25}<1+c_1+(s_2-s_1)/25$, the baseline. A correction can help only where its signed trace exceeds one. It must select the original first pair alone on that plane and include the complementary second pair.
* Instead place masses $1-\epsilon,\epsilon$ on $u_1^\perp,u_2^\perp$. Both $Q_i$ vanish and every signed trace is in $[0,1]$, so no correction is negative. In each necessary subset from the first row the signed trace is $\epsilon$, one vector has norm bounded below by a positive constant from the first plane and the other has norm at least a constant times $\sqrt\epsilon$ from the second. Its correction is at least of order $\sqrt\epsilon$. Yet the slack is only $\sqrt{(1-\epsilon)s_1^2+\epsilon s_2^2}-(1-\epsilon)s_1-\epsilon s_2=O(\epsilon)$.

Each axis extends to a basis. This rules out a family of pointwise proofs. The two-plane inequality itself is [known](../../reviews/row-cost/review.md).

## A tilted pair

Use the notation $x=\|P_S e\|$, $y=\|P_T e\|$, $z=x+y$, $t=xy$. Let $H$ be the sum of the planes at the extra cosine $c$, and $h=\|P_H e\|^2$. Put $X=(X_i)_{i\in H},Y=(Y_i)_{i\in H}$ and $Q=\langle X,Y\rangle/c$. Write $e_0$ in orthonormal coordinates of the entire complement of $H$, including unused directions. Take
$$
 k=1-\sqrt s,\quad W=c(1+k^2)-2k,\qquad
 A=\left(\frac{X-kY}{\sqrt W},e_0\right),\quad
 B=\left(\frac{Y-kX}{\sqrt W},e_0\right).
$$
The cross-Gram is the identity by construction. Add $\lambda M$ to the old right hand side of [(2)](../flat-rows/README.md#reduction-to-one-row), where
$$
 \lambda=.76,\qquad M=\mathcal B(A,B)-Q-(1-h).
$$
The signed trace $A^\top B$ and $Q+1-h$ have the same **sum** over axes, namely the number of extra-cosine planes plus $\dim H^\perp$. Let $J$ be the integral of $\mathcal B$ on the original pairs with $\lambda_i=\min(c_i,1/4)\ge r$ over $0<r\le1/4$, including common lines. Let $p_0$ be the total one-task mass including right angles. It suffices to prove
$$
 z\ge p_0+\sum_{c_i>0}\left[s_i p_i+(1+c_i-s_i-\lambda_i)Q_i\right]+J+\lambda M .
$$
For a common line $p_i=Q_i$ is its squared mass. Summing gives at least the two ranks plus $F(S,T)$.

Three useful bounds are
$$
 M\le h-Q,\qquad M\le 1.02s h,\qquad
 M\le K\min(\|X\|^2,\|Y\|^2)-Q+\gamma(1-h),                 \tag{1}
$$
where $K=(1-k^2)^2/(4kW)\le1.01$ and $\gamma=s/(4k)\le .26s$. The first follows by capping. For the second, bound the uncapped expression by $\|A+B\|^2/4$. Here $W=s-(1-c)(1+k^2)>0$ and $1\le s/W\le1+1.01s$ since $c>.999$ and $1-c=s^2/(1+c)$. Also $\|X+Y\|^2/4\le h$ and
$$
 \|X+Y\|^2/4-Q=s^2h/4+(c(1+c)/2-1)Q\le 2s^2 h
$$
by $|Q|\le h/c$. For the third use $\|A/\sqrt k+\sqrt k B\|^2/4$ and its reversal. This gives a penalty proportional to the outside mass at the second obstruction row. The constants follow from $k\ge.99$ and $K=(s/W)(1+\gamma)$.

## Rows with $z\ge .01$

Assume $t>0$ throughout both ranges of $z$, extending by continuity of the original and tilted charges. If $H$ is empty use the checked proof directly. If $h=0$ the new correction vanishes. Otherwise write
$$
 a=\|X\|/\sqrt h,\quad b=\|Y\|/\sqrt h,\quad
 d=\langle X,Y\rangle/h,\quad q=d/c,\quad n=ab-d,\quad l=a+b .
$$
Then $a^2+b^2=s^2+2c^2q$, $0\le n\le1-c$ by $\|X-Y\|^2\le2(1-c)h$, and $l^2=s^2+2c(1+c)q+2n$.

Apply the [original cap split](../flat-rows/README.md#reduction-to-one-row) at its original $\mu$ except when $z\ge1.95$ and $q<1$, where we use $\mu=.23$. In either case $0\le\mu\le .25$ and $\mu\le .4t$. All components outside $H$ satisfy the original scalar test at the old split. The new split for those components is checked below.

**Checking the new split outside $H$.** Here $t\ge z-1\ge .95$. The original arguments for unused mass, one-task lines, common lines and $c_i\le\mu$ apply unchanged. On a normalized plane component of cosine $C\in(.23,.6]$ and sine $S_0$ let $U,V$ be the projections. In [(3)](../flat-rows/README.md#reduction-to-one-row) use
$$
 H_0=1+(1-S_0-.23)/C,\qquad K_0=(\min(C,.25)-.23)/C<.09 .
$$
If $UV<0$, $H_0\ge K_0/2$ and the slack is at least $.975-.23-S_0+.45(1-C)>0$ by $U^2+V^2\ge1-C$ and $S_0+.45C\le\sqrt{1+.45^2}$. For $UV\ge0$ use
$$
 \frac{U^2}{2x}+\frac{V^2}{2y}-\frac{K_0(yU-xV)^2}{4t}
 \ge \frac{(U+V)^2}{2z},
$$
by completing the square since $K_0z\le2$. The slack bound is affine in $UV$ as $(U+V)^2=S_0^2+2(1+C)UV$. At zero it is $(z-S_0)^2/(2z)-.23>0$. At $(1+C)/2$ it is
$$
 -\frac{(2-z)(z-1-C)}{2z}+\frac{(1-C)(S_0+.23-1)}{2C}\ge0
$$
by $S_0\ge .8$, $C\le .6$, $(2-z)/z\le1/39$.

**Checking $H$.** Divide its contribution by $h$. Write
$$
 E=\frac{(a-x)^2}{2x}+\frac{(b-y)^2}{2y}.
$$
The slack after the split and the tilted charge is at least
$$
 l+E-\mu-s-(1+c-s-\mu)q
 -\frac{.25-\mu}{c}\left(\frac n2+\frac{(ya-xb)^2}{4t}\right)
 -\lambda M/h .                                                      \tag{2}
$$
This is the sum of the scalar expressions before testing each plane. The term involving $(ya-xb)^2/(4t)$ inside parentheses is at most $zE/2\le E$ by Cauchy–Schwarz.

Using the second bound of (1), expression (2) is at least
$$
 P(l)-2s,\qquad
 P(l)=l-\mu-(2-\mu)l^2/4+.37(l-z)^2/z .
$$
Indeed $E\ge(l-z)^2/(2z)$, $(.25-\mu)/c\le .251$, and $q\le l^2/(2c(1+c))\le(1+2s^2)l^2/4$. The discarded terms cost at most $(1+.76\cdot1.02)s+5s^2$.

The minimum of $P$ on any interval $[0,L]$ is at an endpoint because $P'(0)=.26>0$ and $P$ is quadratic. At zero $P\ge .37z-.1z^2>2s$. If $z\le1.95$, use $L=2$ and $P(2)=.37(2-z)^2/z>2s$. If $z\ge1.95$ and $q\le .98$, use $L=1.99$ by the identity for $l^2$, and $P(1.99)\ge1.99-.25-1.75(1.99)^2/4>2s$.

Finally suppose $z\ge1.95$, $q>.98$. Use the **first** bound of (1) in (2), giving at least
$$
 \frac{2n-c^2(q-1)^2}{l+1+d}
 +(\mu+\lambda+s-1)(q-1)-.126 n .
$$
The fraction is $l-1-d$. Its denominator is between three and four since $l\ge2\sqrt d$. The middle term is at least $.0099|q-1|$ by the choice $.23$ below one and $.25$ above. Since $|q-1|\le .02$ by $q\le1/c$, this pays the square.

## Rows with $z\le .01$

Let $m$ be the squared mass outside $H$ on nonunused directions. Put $D=\langle X,Y\rangle$, $u=\min(\|X\|,\|Y\|)$, $v=\max(\|X\|,\|Y\|)$. Each other active component has squared lengths summing to at least $.4$ times its mass. Thus
$$
 z^2\ge s^2 h+2(t+cD)+.4m ,\qquad |D|\le uv\le t .
$$
Before the original integrated cap, the old charge is at most $sh+2m+(1+c-s-.25)D/c$. Indeed on the low planes the product coefficient is at most one, and on a common line it is $1.75$. We have $J\le t$ by Cauchy–Schwarz across thresholds, since $\lambda_i/c_i\le1$.

If $h\le1/4$, the proposed charge is at most $1.8sh+2m+3t\le .9z+5.75z^2\le z$, using the second bound in (1). Otherwise put $L=(1+c-s-.125-\lambda)/c\in[1,1.2]$. Using the last bound of (1) gives total charge at most
$$
 sh+4m+LD+.90t+\lambda\gamma(1-h).                                 \tag{3}
$$
To see the constants, the arithmetic-geometric mean bound on $J$ with ratio $y/x$ gives $J\le t/2+D/(8c)+m/2$. For $u\le v/2$, $\lambda K u^2\le .39t$. If $u>v/2$, use instead the ratio $\|Y\|/\|X\|\in[1/2,2]$ throughout. Then $J\le(uv+D)/(8c)+1.5m$, since the other projections have total squares at most $2m$. Now $1/(8c)+\lambda K<.90$.

For $z>0$ subtract $sh$ from the row length and use the squared bound to get
$$
 z-sh\ge s\sqrt h(1-\sqrt h)+(t+cD)/z+m/(5z).
$$
The first term is at least $s(1-h)/3$ and $LD+.90t\le (L/c)(t+cD)$, proving (3) fits. The zero row is immediate. This completes the row proof.

## Scope and replay

Under the [checked leading-line hypotheses](../../reviews/leading-charge/review.md), each whole positive singular list is constant except for at most one larger entry. At each positive price the two full images now pass the row comparison for the stated angles. The remaining thresholds involve a line or empty space on one side, covered by that earlier estimate. Each reducing pair persists until the smaller priced amplitude, giving [(P)](../../plans/weighted-planes.md). The [ternary model and attainment](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula) then give the conditional polygon with the original scalar fields and one mode bit.

For example, take the pairs $(3,4)/5$, $(5,12)/13$ and $(N^2-1,2N)/(N^2+1)$ for $N=20000$, with amplitudes $(1,1/2,1/2)$ and $(1/2,3/4,1/2)$. At second price $4/3$ the support is $4/15+2/13+(N-1)/(N^2+1)$. Replacing the last pair by a common line loses the last term.

The same obstruction occurs inside this example. Use the last pair as the first obstruction plane with mass $h=2c/(1+c)$ and the first pair as the second with mass $1-h$. Again $Q=1$ and the old charge exceeds $z$. Now $M\le -(1-h)$, sufficient to close the gap by the [rational check](check.py). Multiple distinct extra cosines, general singular spectra and deterministic interiors remain open here. Could a threshold family of tilted pairs absorb variation of $s$ within $H$?

The [rational replay](check.py) checks finite comparisons and examples. The row argument is analytic. From the repository root use Python 3.11.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/axes/dual-frames
OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
