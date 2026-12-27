# Grouped equality and the two extreme break prices

**Both deductions hold.** This internal Codex AI review checks the [additional claims](../separated-charge/review.md#two-additional-deductions-for-independent-checking) at `63cd3f3be014` with manifest `9e526aa592cc` against the [separated-plane proof](../../axes/polar-support/separated-planes/README.md) at `9ae0bf6d1316`. The [input hashes](inputs.sha256) pin the revisions. Both replays matched.

Use finitely many orthogonal reducing planes, positive unpriced scales $a_i,b_i$, $0<c_i,s_i<1$ and no other active directions. At price $\lambda>0$ write $b'_i=\lambda b_i$. A successful test includes the angle bound and (1) for the groups, taking the two maxima separately. Group members share the ordinary angle and $m=\min(a_i,b'_i)$.

## Equality at a successful price

Each positive group projection has height at least $ms>0$. Any fractional squared projection makes (3) strict, even with unused ambient mass or equality in (1). Hence a group of rank $r$ occupies exactly $2r$ axes. All charge and scale inequalities on those axes must be tight since their slacks and the summed cap slack are nonnegative.

Write $x,y$ for corresponding rows of the two frames, $\xi,\eta$ for their lengths, $z=\xi+\eta$ and $t=\xi\eta$. At projection weight one, equality in (4) requires
$$
 (z-s)(z-1-c)=2(t-c)_+ .
$$
Since $s^2\le z^2-2(1-c)t$, equality at $z=s$ forces $t=0$. Above $1+c$ the left side is strictly smaller by $z-s<2$ and $t\ge z-1$. The only other possibility is $z=1+c,\ t=c$. Thus the types are $(1,c),(c,1),(s,0),(0,s)$. For their counts $d_1,\ldots,d_4$, summing both frame traces gives
$$
 2r=2rs^2+2c^2(d_1+d_2).
$$
So $d_1+d_2=r$, and the individual traces give $(d_3,d_4)=(d_2,d_1)$. This also works for $c=s$ and $r=1$.

At $\xi>0$ the first scale bound drops the nonnegative term $(1/\xi-1)\sum_i(a_i-m)x_i^2$. Hence every column with $a_i>m$ is supported on type one. Orthogonality limits their count to $d_1$. Similarly the columns with $b'_i>m$ fit type two. These index sets are disjoint. Subtracting the nuclear norms from the tight row bounds gives
$$
 m\left(\sum\xi-r,\sum\eta-r\right)=mw(d_2,d_1).
$$
Align the heavier task on each strict pair and fill leftover slots with ties. This realizes exactly these priced costs.

The statement concerns costs. The [rotated example](../separated-charge/review.md#two-additional-deductions-for-independent-checking) spreads a plane over four axes. Row equality alone need not give entrywise equality on the same axes. For unit scales, $(c,s)=(4,3)/5$, let $U=\binom{I_2}{0}$ and $V=\binom{cI_2}{sO}$ with $O$ the rotation of cosine $c$ and sine $s$. The row sums are $2,2(c+s)$. Rows one and three of $V$ have inner product $c^2s$ strictly between zero and $cs$. No private isometry makes both one-sparse.

## Extreme prices

For groups $g$ before $h$, (1) implies $m_g>\max_{j\in h}\max(a_j,b'_j)$. Thus every earlier member strictly dominates every later one in **both** unpriced scales. Such a pair has distinct minima at every positive price and cannot share a group. These two implications fix the partition and order whenever a test succeeds. Repeated singular values cause no ambiguity. For left Grams $G_1,G_2$ with range projectors $P,Q$, the joint eigenvalues of $G_1,PQP,PG_2P$ on $\operatorname{im}P$ are $(a_i^2,c_i^2,c_i^2 b_i^2)$, determining the paired data.

At the least ratio $L=\min_i a_i/b_i$ the minima are $Lb_i$. At the greatest ratio $H$ they are $a_i$. Passing both makes each list constant within every group, including $L=H$. Take the smaller successful $K>1$. It passed the same angle test at one endpoint and only weakens separation at the other. Each slack
$$
 s_g\min(a_g,\lambda b_g)-K\|a_hu_h+\lambda b_hv_h\|_2
$$
is concave, hence nonnegative throughout $[L,H]$. Outside, the support follows by interpolation to zero and nonnegative second excess beyond $H$. Separation itself can fail there. In the rotated example only the break at one passes. At $1/2$ and $2$ the first two planes have opposite scale orders and distinct minima, ruling out every partition.

## Deterministic contacts and scope

In the [ternary model](../../../tc-overnight/shared/theory/weighted-planes.md#assumptions-and-formula), let $E_t$ be distortion above $\|C_t\|_*-\|C_t\|_F^2$. Integral outputs with conditional product means bound $E_t$ below by the entrywise and then row excess $R_t$. At a successful break $\lambda$ write $H_\lambda=\sum_i\min(a_i,b'_i)w_i$. For a second excess budget $B\ge E_2$, every term on the right is nonnegative.
$$
 E_1-(H_\lambda-\lambda B)
 =\lambda(B-E_2)+(E_1-R_1)+\lambda(E_2-R_2)+(R_1+\lambda R_2-H_\lambda).
$$
Thus deterministic contact on the supporting line requires $E_2=B$ and equality of row costs. This persists in a limiting sequence by compactness of fixed-dimensional outer axes and continuity of row costs. Exactly the following pairs occur, with $J$ containing all indices with $a_i/b_i>\lambda$, any subset of ties and no smaller ratios.
$$
 (E_2,E_1)=\left(\sum_{i\in J} b_iw_i,\ \sum_{i\notin J}a_iw_i\right).
$$
The [partial identity lift](../../../tc-overnight/shared/theory/weighted-planes.md#attainment-and-the-unrestricted-plane-family) attains each listed point with product operator norms at most one, free transforms, one shared weight and in-range adjacent rounding. Conditional mixtures use one mode bit above $2k(m+n_1+n_2)$ scalar bits. Passing both extremes covers the declining polygon including both ends. On the flat continuation budget saturation is unnecessary.

For $(c_i,s_i)=(4,3)/5,(7,24)/25$ and $a=b=(1,1/32)$, the sole break is one and $K=12$ gives equality in (1). The second excesses are $0,3/400,2/5,163/400$. Taking the larger plane first misses $3/400$. This leaves the exact deterministic values between contacts, unrestricted [(P)](../../plans/weighted-planes.md) and [full OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) open.

## Replay

The [independent checks](check.py) use Python 3.11.15 fractions. They enumerate row counts through rank six and all ordered partitions of the examples, including different endpoint constants and both singleton orientations. Run from the repository root.

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/axes/polar-support/separated-planes
q=artifacts/tc-followup/reviews/separated-charge
d=artifacts/tc-followup/reviews/charge-endpoints
for bundle in "$d" "$q" "$p"
do
    shasum -a 256 -c "$bundle/inputs.sha256"
    (cd "$bundle" && shasum -a 256 -c SHA256SUMS)
    python3.11 -B "$bundle/check.py" | diff -u "$bundle/check.txt" -
done
~~~
