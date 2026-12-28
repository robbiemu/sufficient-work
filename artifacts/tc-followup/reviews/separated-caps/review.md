# Review of the separated small sines

**Supported under the stated assumptions.** This internal Codex AI check covers the [extension](../../axes/dual-frames/extended/README.md) at SHA-256
`497718766401277393fd2906d91b4b4ca8724ecbc28e46d8351507d57863f411`.
The [inputs](inputs.sha256) pin the evidence. For real subspaces of arbitrary ranks in finite dimensions, $D(S)+D(T)\ge F(S,T)$ holds in every orthonormal basis, with $D,F$ as in the [original note](../../axes/dual-frames/README.md). Ordinary cosines in $[0,3/5]\cup\{1\}$ are unrestricted. All other paired sines must belong to $(0,\sigma]$ with $\sigma\le10^{-4}$ and distinct values separated by at least $16\sigma^3$. Equal sines may repeat. When shrinking a finite list take $\sigma$ equal to the new maximum.

## Rank and large rows

I used the [scalar test](../../axes/flat-rows/README.md#reduction-to-one-row) and its [review](../flat-rows-check/review.md). Each new cross-Gram is the identity because the diagonal numerators are $W_i$ and the inserted coordinates span the full orthogonal complement of the selected planes. Projecting off the positive directions of the capped rows removes at most one dimension per row. The remaining rows pay at least the remaining dimension. The subtractions sum to $|I|+\dim H_I^\perp$, the frame dimension for the selected planes $H_I$. The density satisfies $.99<g'\le1$, so both summed corrections are nonnegative.

With $h>0$ normalize on $H$ as in the extension. The [earlier review](../dual-frames/review.md#the-row-proof) checks the outside components at both splits, including $\mu=.23$ when $z\ge1.95$ and $q<1$. Inside, the varying coefficients multiply squares. Their maximum is below $.251$ and
$$
\|yX-xY\|^2=(ya-xb)^2+2tn,\qquad (ya-xb)^2\le2tzE .
$$
This gives (3). The cost discarded in reaching $P(l)$ is at most $(2.02+.76\cdot1.02)\sigma+1.126\sigma^2$. The initial slope is $.26$. The endpoint at zero uses $\mu\le z^2/10$. At two the smallest margin for $z\le1.95$ is $.37(.05)^2/1.95>4\sigma$. At larger $z$ and $q\le.98$, $l^2\le4q+10\sigma^2$ allows the endpoint $1.99$.

Near contact the integrated subtraction uses
$$
\sum_i(s_i-g(s_i))\delta_i=\beta[L(1-q)-D],\qquad d=Cq-D.
$$
This yields (4). Since $0\le g(\sigma)+\beta L\le\sigma$, switching $\mu$ from $.23$ to $.25$ at $q=1$ pays $.0099v$. Expanding $a^2+b^2=1+C^2+V-2C^2(1-q)-4CD-2U$ gives the identity after (5). For $v\ge L/100$ the possible loss in its $D,U$ terms divided by $v$ is at most $100(3\cdot4.1\cdot10^{-6}+31.04\sigma^2)+12\sigma^2<.002$.

For $v<L/100$, $\sum|\delta_i|\le2.01L$ gives $D^2\le 2.01L\cdot1.01V$. Taking $a\ge b$, $R=b/a\ge ab\ge d\ge q-2L$ gives $1-R\le3L$. Substituting $Y_i=RX_i+t_i$ in the plane identity gives the stated residual in $\delta_i$. Subtracting $f(C)p_i$ costs at most $18LV$ because $\sum d_i p_i=0$. For $1-c_i<L/2$, $d_i>L/2$ and $A_0-2d_i>0$, so only the lower bound on the residual matters. Its loss is at most $20A_0d_i^2p_i$. Elsewhere $G(c_i)\ge\max(L/2,|d_i|)$, and $G\ge L/2$ through the interval to $C$. The derivative of $2R(1-u)/G(u)$ has magnitude at most $2(3L)^2/(L/2)^2=72$. This gives $|f'|<80$. Using $\sum t_i^2=2Rn$, the remaining loss is bounded by
$$
4.2\cdot10^{-6}\left(80V+13\sqrt{2Vn}+4n\right).
$$
Together these losses are below $.01(V+n)$ whenever $V+n>0$. This proves (6) also at zero. The mixed term costs at most $12Lv$, giving (5). Dividing by $l+1+m\in[3,5]$ leaves at least $.074n+(.0099-.022/3)v$ in (4).

**Sensitivity of (5).** Use the note's rational pairs at $N=20000,10^{14}$, with cosines $c_1<c_2$, and $R=(c_1+c_2)/2$. Choose $Y_i=RX_i$, $X_i^2=p_i s_i^2/[s_i^2+(R-c_i)^2]$. The two $Q_i/p_i$ straddle one, so choose positive masses summing to one with $q=1$. Then $n=v=0$, $z>1.95$ and the gap passes. The [exact check](check.py) puts $[l^2-(1+m)^2]/V$ in $(800,801)$ at the proposed $\beta$. At $\beta=1/2$ it lies in $(-5\cdot10^{-10},-4\cdot10^{-10})$. This rules out that simplification of (5).

## Small rows and the gap

In (7) both choices give $k\ge.99$. The lower bounds on $W_i$ are $.999s_i$ and $2.99s_i^2$. For the first pair, $(\sqrt{s_i}+\sqrt\rho)^2\ge s_i$ cancels the extra denominator in the second square. The other pair uses $|k-k_i|=2|s_i-\rho|$. Thus the two bounds are uniform down to arbitrarily small sines. For $h\le1/4$, $B_0\le z/2$ and the proposed charge is at most $.9z+5.75z^2$.

For larger $h$, integrating $h_I(h-h_I)$ counts each unordered pair for exactly $|s_i-s_j|$. Since $\rho\le\sigma$, separation and
$$
\sum_{i<j}p_i p_j(s_i-s_j)^2=h^2\rho^2-B_0^2
$$
give the claimed $V_s/2$ bound, including zero gaps. For $J$ the two arithmetic-geometric mean ratios leave $Q_H/8$ in either case. After including the full tilt and density the coefficient of $t$ is bounded by
$$
\max\{(1+1.03\lambda)/2,1/(8\min_H c_i)+1.03\lambda\}+.001+4\sigma<.92 .
$$
The $.001$ covers the product coefficient error by $\sum|X_iY_i|\le t$. The variance terms cost at most $(.5+2\sigma(51\lambda+4\sigma))V_s<.51 V_s$ for $V_s>0$. Rationalizing $z-\sqrt h\,\rho$ pays $(t+D_c+.2m_0)/z$ and $\sqrt h/(1+\sqrt h)\ge1/3$ pays the outside term. At $h=0$ the new charges vanish. The unsplit charges are continuous at vanishing projections.

For equal masses on $u_1^\perp,u_2^\perp$ and gap $0<\Delta\le s_1^3/2$, rationalizing the RMS minus the mean bounds the old slack by $\Delta s_1^2/16$. In the extension's rationalized cap formula $1/4\le T\le1/2$ gives numerator at least $s_1^2$ and denominator at most 12. Capping leaves at least the same lower bound. The integrated correction exceeds the slack since $.99/12>1/16$. At $N=20000.00001,20000$ it exceeds 19 times the slack by direct square root bounds. The [common-coordinate comparison](../common-coordinates/review.md) covers these two angles alone. Can a joint threshold for a cluster preserve the near-contact estimate with quadratic loss in its internal gaps?

## Correction and weighted support

I reproduced the [original replay](../../axes/dual-frames/check.py) and the [objection](../dual-frames/review.md#what-the-obstruction-excludes). The first row requires total weight above $1/16$ on subsets $(1,0,j,1)$, $j=0,1$. On the second row each has trace $\epsilon$ and squared norms
$$
d\epsilon,\qquad (1-\epsilon)s^2/c+\epsilon(1+jr^2)/d,\qquad (d,r)=(3,4)/5 .
$$
At $\epsilon=10^{-24}$ both capped corrections divided by $s\sqrt\epsilon$ lie in $(.387,.404)$ for each example. The old $.45$ fails. The revised $.35$ suffices since $.35s\sqrt\epsilon/16>\epsilon/s$ exceeds the slack.

Under the [leading-line estimate](../leading-charge/review.md), each **whole** positive singular list may have at most one entry larger than its minimum. At positive price $\xi$ on task two, full images use this row comparison. Higher levels with one line use the nearest-axis and opposite-frame split, moving both lines if necessary. Empty images cost zero. On orthogonal reducing planes, pair $i$ persists for $\min(a_i,\xi b_i)$, giving [support (P)](../../plans/weighted-planes.md) with value $\sum_i\min(a_i,\xi b_i)(c_i+s_i-1)$. Zero price is immediate.

In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), conditional product means and integral outputs give this support above the separate nuclear-minus-squared-Frobenius floors. Unpriced operator norms are at most one. Lifting aligned axes through the shared factor and scaling its kernel gives a deterministic partial identity and in-range private inputs. Adjacent unbiased rounding realizes every assignment. Free supplied transforms and one mode bit beyond $2k(m+n_1+n_2)$ scalar bits join neighboring vertices under an unconditional budget.

For the four-plane example take $A=I_8$ and four columns per task. The floors are $3/4,15/16$. Direct rounding variances over 16 assignments give the stated support above floors at $4/3$ by aligning the first task on plane one and the second on the other three. The raw support adds $3/4+(4/3)(15/16)=2$. General spectra, deterministic interiors and the [full OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md), including clipping, vector codes and nested lattices, remain open here.

## Replay

The submitted and upstream transcripts matched. The independent finite checks use Python 3.11.15 standard-library rationals and integer square root enclosures. The general proof is analytic. Run from the repository root.

~~~sh
set -e -o pipefail
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for p in axes/dual-frames reviews/dual-frames axes/dual-frames/extended axes/flat-rows reviews/flat-rows-check reviews/leading-charge reviews/common-coordinates reviews/separated-caps
do
  d=artifacts/tc-followup/$p
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | diff -u "$d/check.txt" -
done
~~~
