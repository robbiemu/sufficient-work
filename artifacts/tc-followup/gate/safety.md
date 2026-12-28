# Certifying a direction before the full set is known

Take the [selection and observation model](../omission/theorem.md) with $n=64$, $k=16$ and $\rho=4/5$. The consumer wants to use the projected winners. It suffices to show that **every remaining choice of the full winners gives an acceptable update**. Different winners can give very similar updates. Determining which ones really win can cost more probes.

The following rule is deterministic. On inputs meeting its observation contract it cannot give a wrong assurance. It may abstain even if no adverse completion exists. [Procedure](rule.py) · [Rational certificates](angles.py) · [Decision plan](../plans/gate-implementation.md)

## 1. Public data and paid replies

The visible projection $h_i$ of each gradient and full query $q=(p,v)$ are known. Require nonzero $p$ and $h_i$. Put $d_i=\|h_i\|^2$, $a_i=p^\top h_i$ and $b=\|v\|$. An unprobed row has unknown hidden part $u_i$ with allowed length $r$. Work in one of three contracts.

* With unrestricted lengths the rule need not know any hidden candidate norms.
* Given exact lengths it uses $r=\|u_i\|$ per row.
* Given a validated bound it uses $0\le r\le\sqrt{d_i}$ on every row. If any row fails the check, finish the request with all 64 full rows. A claim about a population average cannot validate this condition.

A probe buys a full gradient, hence its score, length and any dots with previously purchased gradients. A rejection or a missing proof goes to full scoring, reusing every probe. All hidden coordinates share one inner product space. No distributional hypothesis enters.

In decreasing order use the key $\langle q,g_i\rangle/\|g_i\|$ with increasing ID for ties. The common query norm is immaterial. Its upper bound at fixed $r$ is
$$
                 (a_i+b r)/\sqrt{d_i+r^2}.
$$
For the lower bound negate $a_i$, take the upper bound and negate the answer. For a range of lengths the derivative has sign $bd_i-a_i r$. With no bound use $\sqrt{b^2+\max(a_i,0)^2/d_i}$. At the stated cap use the same value if $a_i>0$ and $b^2d_i\le a_i^2$, otherwise take the cap endpoint. These include limiting suprema. Numerical endpoints are rounded outwards then paired with negative ID. Call them $L_i,U_i$. The visible ordering uses $a_i/\sqrt{d_i}$ with the same priority. Let $S$ be its first 16 IDs.

Probe $S$ first, then its complement, in decreasing initial $U_i$ within each group. Try before probing and after every prefix from 16 through 63. The reference policy buys all 64. A separate decoder buys rows in global decreasing $U_i$ and checks after every probe from zero. All claims below work with any adaptive probing order.

## 2. Orders and remaining sets

* For at least $h$ hits require the $h$th largest $L_i$ in $S$ above the $(17-h)$th largest $U_i$ outside it. Then those $h$ insiders outrank at least $32+h$ outsiders and at least $h$ insiders must win. Test $h=12$ and $16$ separately.
* For Kendall $\tau\ge1/2$, charge one possible inversion whenever the earlier of two visible IDs has $L_i$ below the other's $U_j$. At most 504 such pairs suffice.
* For decoding, sort the lower keys. If the sixteenth exceeds every remaining upper key, the first 16 are precisely the full set. The stricter direct comparison also requires the 16 winners to have been bought.

When decoding fails, enumerate possible full sets $F$ subject to
$$
                 \min_{i\in F} U_i > \max_{j\notin F} L_j.
$$
All true sets satisfy this. Keys include IDs, so endpoints on different rows never tie. Use each row $i$ in turn as the unique minimum selected upper endpoint. Include it, require all rows with $L_j>U_i$, and fill the remaining places from other rows with $U_j>U_i$. This is a disjoint enumeration. In descending $U_i$ order stop when at least 16 other IDs are already required. The binomial counts give an early exit if more than 256 sets would be needed. In that case buy more information or fall back. Outward bounds may include infeasible sets.

For a hindsight comparison suppose one knew all pre-probe and post-probe boxes. The cheapest box witness for $h$ hits needs $h$ insider lower endpoints at or above some key $t$ and $32+h$ outsider upper endpoints below it. Try every pre- or post-probe insider lower endpoint as $t$. Skip thresholds impossible even after full narrowing. Each deficit from the original boxes costs one probe and is attainable by narrowing exactly that many boxes on the relevant side. Taking the minimum therefore prices the best certificate with advance knowledge, for this test only. Use $S=F$ in this calculation for the cost of decoding an arbitrary true set. The policies never see these counts.

## 3. Common displacements and switches

Scale each centered update by four. Its coefficients become $3$ and $-1$. For a proposed $F$ write the already known parts as $x,y$ in the order $S,F$. These include **all visible coordinates** and the paid hidden coordinates. Require both visible sums nonzero. For $F=S$ this certifies a defined perfect direction. Otherwise write $P,Q,T$ for the squared lengths of the visible sums and their dot. Write $x_h,y_h$ for the known hidden sums. Let $W$ bound the sum of the lengths of unprobed rows in $S\triangle F$. Unknown common members and common outsiders cancel in the difference. Thus the hidden difference has norm at most
$$
                           \|x_h-y_h\|+4W.
$$
If some switched length is unbounded the implementation abstains on this set. For each $s>0$ and actual updates $X,Y$ use the lower bound
$$
 10 X^\top Y-8\|X\|\|Y\|\ \ge\
 10 X^\top Y-4(s\|X\|^2+\|Y\|^2/s).
$$
A nonnegative right side proves the target. On the pair of hidden vectors the quadratic form has matrix
$$
                   G=\begin{pmatrix}-4s&5\\5&-4/s\end{pmatrix}.
$$
Set $A=10-4(s+1/s)$. For $1/2<s<2$ this is positive. Completing the square over **every** common displacement at fixed hidden difference $\delta$ gives minimum $(\det G)\|\delta\|^2/A=-9\|\delta\|^2/A$. Hence any such $s$ witnessing
$$
       10T-4(sP+Q/s)-\frac{9}{A}(\|x_h-y_h\|+4W)^2\ge0                 \tag{1}
$$
suffices. No assumption on correlations, hidden sum lengths or score constraints was used in this step. Only the paid switched rows are needed for the hidden difference. The same argument applies before any probes, when any member of $S$ can be missing.

## 4. A bounded refinement

After $S$ has been bought, missing rows are outsiders. For the current $F$ let $w$ be the sum of missing winners and $c$ the negative sum of missing losers. Then $\|w\|\le W$ and $L\le\|c\|\le R$. For $R$ add upper lengths, for $L$ take the largest lower length minus the other upper lengths, clipped at zero. Empty groups have zero length. The updates are $x+c-w$ and $y+c+3w$ with hidden displacements embedded in the full space.

Write $j=(1,1)^\top$, $e=(-1,3)^\top$, $B=e^\top G e<0$, $D=j^\top G e$. Use $G$ from above, now allowing any $s>0$. Define hidden vectors $\ell=j^\top G(x_h,y_h)^\top$, $m=e^\top G(x_h,y_h)^\top$ and $C=10x^\top y-4(s\|x\|^2+\|y\|^2/s)$. Add $t(\|c\|^2-r_*^2)$, a nonpositive term with $r_*=R$ for $t\ge0$ and $L$ otherwise. Require $a=A+t>0$. Minimizing the new expression over unrestricted $c$ subtracts $\|\ell+D w\|^2/a$. The remaining quadratic coefficient in $w$ is $B-D^2/a<0$. Minimizing on the whole ball of radius $W$ gives
$$
 C-t r_*^2-\|\ell\|^2/a+(B-D^2/a)W^2-2W\|m-D\ell/a\|.                  \tag{2}
$$
A nonnegative value is sufficient. For zero remaining radii test the actual Gram directly. Neither (1) nor (2) requires finding the best scalar. Their failure alone cannot justify calling a direction bad.

Authorize only when every surviving set has a proof. A later ranking certificate can be combined on the same path since a previously proved universal statement persists on every continuation. No repeated-testing penalty is involved. Returning an actual update or training the selected examples is a separate operation.

## 5. Arithmetic, examples and boundary

Retained Gram entries are exact integers in units $2^{-192}$. Score endpoints use units $2^{-96}$. Integer square roots and upper roundings enclose the numerator and signed quotient, including negative scores. The representation $64t+63-i$ encodes endpoint tick $t$ with priority. An unseparated paid interval can only delay certification. For (1) the implementation rounds the hidden difference length up when $W>0$ and checks an integer inequality on rational trials. For (2) a floating search proposes $s=p/q,t=u/(pq)$. Multiply $G$ by $pq$, use integer $u$ and multiply the lower bound by the positive scaled $a$. Check the sign before squaring against the remaining norm. No floating verdict authorizes a proxy.

For an example with exactly two possible winner sets, take visible scalars $+1$ on the first 17 rows and $-1$ on the last 47. Use hidden scalar query 1 and visible query 1. Give the first 15 hidden scalar 1, row 16 scalar 0, all last 47 scalar 0. Only row 17 is unpaid, with length 1. The visible tie selects through 16. Hidden value $+1$ on row 17 displaces 16. Value $-1$ leaves 16 ahead. Both visible updates equal $4\cdot16-(17-47)=94$. The known hidden difference is zero in either case, $W\le1$, so (1) at $s=1$ gives at least $2\cdot94^2-72>0$. The probe that would distinguish the two actual sets is unnecessary.

Now keep the same paid replies and remove the length bound. A large positive hidden entry on row 17 has score $(1+M)/\sqrt{1+M^2}>1$, still displacing 16. Its coefficients in the two centered sums are $-1$ and $3$. Their cosine tends to $-1$. This is a failure of the observation contract if that row were assigned length one without checking. The [pointwise converse](../omission/theorem.md) explains why this issue persists on high-quality recorded panels.
