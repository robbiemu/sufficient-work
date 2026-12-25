# Review of the centered update test

**Verdict.** The proposed necessary and sufficient condition holds for arbitrary fixed selections under the stated two-group mean and trace upper bounds. I found no counterexample to the proof or the rational decision procedure. The supplied replay agreed byte for byte on CPython 3.11.15. The independent calculations below also agreed.

I reviewed `artifacts/tc-overnight/t/theory/trace-alignment.md` at SHA-256 `7b30c76d2a080d27f686e5e80e3614423ee1d637d3a77dda8c836fd06c09f1c0` and `trace_alignment.py` at `94a1293ef9f4108167808c0a40caee5e3bef838f2a5831824db63264dc259cf7`. [Input pins](inputs.sha256) cover the supplied checks and two plans as well. No workload outcomes, external papers, model calls or timed implementations entered this review.

## Statement and scope

Take a finite-dimensional real Euclidean parameter space of dimension at least two. Fix two nonempty groups, their means and nonnegative finite upper bounds on the sums of squared within-group deviations. Take two size-$k$ subsets and subtract the exact population mean from each subset mean. For $0<c<1$ the question is whether **every** compatible choice of gradient columns makes both centered vectors nonzero and their cosine at least $c$. The subsets enter through their counts and group intersections. The code uses $1\le k<N$. At $k=N$ the centered vectors would be zero and `assure` rejects this input.

The extremizers may change individual norms, scores and rankings. Necessity makes no assertion that a prescribed network, query or ranking algorithm realizes those extremizers. The proof also uses the freedom to shrink deviations. With equality constraints on both traces or extra information about individual examples, the sufficient direction survives but the necessity argument would require a new check.

## Proof audit

1. **Mean contrast and collapse.** Let $d=\mu_1-\mu_2$. The deterministic terms are $(s_1/k-m/N)d$ and $(t_1/k-m/N)d$. Constant rows within each group rule out the guarantee if $d=0$, an offset vanishes or the offsets have opposite signs. Otherwise orient $e$ along the common signed contrast. Subtracting the group average from each selection indicator before dividing it by $k$ gives exactly the three Gram entries $u_j,w_j,v_j$. The largest loss along $e$ for the first vector is $A=\sum_j\sqrt{T_ju_j}$. If $0<a\le A$, the maps
   $$
   E_j=-\frac aA\sqrt{T_j}\, e p_j^\top/\sqrt{u_j}
   $$
   for $u_j>0$ and zero maps elsewhere are centered, meet the budgets and cancel the first vector. The same construction works for the second. Under the strict inequalities (1) both projections remain positive, including along the whole contraction from any completion to zero deviations.

2. **Reduction to a plane.** Write $U,V$ for the normalized updates and project onto a plane containing $e$ and $U-V$. Project only the deviations, keeping the means fixed. The updates then project in the same way. The projected sum remains orthogonal to the unchanged difference because $(U+V)\cdot(U-V)=0$. This gives equal positive projected lengths for $U,V$. The cosine is $(S-D)/(S+D)$ for squared lengths $S,D$ of sum and difference. Projection can only decrease $S$ and preserves $D$. Thus any strict violation survives. Dimension matters. In one dimension the strict projection bounds alone give cosine one, even for the disjoint example in the proposal with sharp planar cosine $4/5$.

3. **Support and sufficiency.** The map $M$ with rows $a n_1^\top,b n_2^\top$ is invertible on the plane, since $a,b>0$ and $0<c<1$. Its unit disk image $B$ has the origin in its interior. The variation image $K$ is compact, convex and centrally symmetric. For direction $(1,z)$ the per-group support maximizer aligns the matrix with $n_1p_j^\top+z n_2q_j^\top$, which already kills the constant vector. A zero matrix in that expression simply gives zero support. The two supports therefore agree with the sides of (2). Homogeneity and symmetry cover all nonvertical directions, and (1) covers the vertical ones. Support domination is equivalent to containment by separation of convex sets. If a planar violation existed, continuity would give exact cosine $c$ at some variation scale $0<t<1$. Applying the same quarter turn to both normalized updates gives admissible normals. Their orthogonality equations imply $-Me\in tK$ on the boundary of $B$. Since $tK\subseteq tB$ lies in the interior of $B$, this is impossible.

4. **Necessity.** A failed (2) supplies a strict support gap at a finite $z$. Continuity keeps the gap for some $0<c'<c$. With these new normals choose $v\in K$ outside $B$ and contract the realizing deviations by $1/\|M^{-1}v\|<1$. Apply the same planar rotation to the normals and deviations so that the contracted inverse image is $-e$. The prescribed means stay fixed. Orthogonality to the two resulting normals forces cosine $c'$ or $-c'$, both strictly below $c$. The strict bounds keep the updates defined. The perturbation in $c$ is essential to turn possible contact at the threshold into a strict violation.

5. **Unknown intersections and variants.** Within each group the integer interval in the proposal is attainable by choosing shared, exclusive and unselected rows. The two groups impose independent choices. At fixed $z$ the sign of $cz$ determines which end of each interval maximizes support. The proposed two whole-line checks therefore work. With one pooled budget, concatenate the centered matrices. The difference of squared supports has extreme coefficients $a^2-Tu,b^2-Tv>0$ and middle coefficient $2c(ab-Tw)$. Its discriminant gives the claimed minimum. The denominator is positive and
   $$
   (ab-T\sqrt{uv})^2-(a^2-Tu)(b^2-Tv)=T(a\sqrt v-b\sqrt u)^2\ge0.
   $$
   This includes the limit when the sharp cosine is one. For the first group equal to the first selection, its update is fixed. Minimizing $(a^2+2cabz+b^2z^2)/z^2$ over $z\ne0$ gives $(1-c^2)b^2$ and recovers the stated ball bound. The common-sign and nonzero-contrast requirements still apply.

## Arithmetic and boundaries

The code constructs the three Gram entries with the common denominator $m_jk^2$. It represents $a^2,ab,b^2$ using the squared mean distance. The sign of the unsquared quota product is preserved, so opposite signs fail early. Strict nonvanishing on each axis requires both $D>0$ and $D^2>4P_1P_2$ there. Away from the axes both weak inequalities suffice by squaring nonnegative sides. The separate sign test on $D$ is needed when a block vanishes.

After stripping leading zeros, a nonzero polynomial nonnegative on the line needs positive leading coefficient, even degree and no real root of odd multiplicity. Each iteration replacing $p$ by $\gcd(p,p')$ reduces each positive multiplicity by one. Counting distinct real roots of the square-free quotient with alternating signs therefore counts precisely the odd multiplicities. The Sturm variations in the code compare the signs at the two infinities with the correct parity. Constants, the zero polynomial, repeated roots and equality at a positive threshold are covered.

Supply exact integers and rationals. In particular Python's `0.8` represents a number strictly greater than $4/5$. That input rejects the proposal's equality example. The default or `Fraction(4,5)` accepts it. The low-level `cone` expects already exact inputs.

**Two varying groups.** Use rows $(25,1),(25,-1)$ in group 1 and $(-2,0),(1,0),(1,0)$ in group 2. Choose $S=\{1,3\}$ and $F=\{2,3\}$, numbering from one. Then $L^2=625$, $(T_1,T_2)=(2,6)$, $a=b=5/2$ and the centered updates are $(3/2,\pm1/2)$. The cosine is exactly $4/5$. The support inequality simplifies to $8(1+z^2)+20cz\ge0$, tight at $z=-1$ for that threshold.

Keep the first group and replace group 2 by $(-1/2,3/2),(-1/2,-3/2),(1,0)$. Take $F=\{2,4\}$. Both means, both exact traces and both quotas are unchanged. The intersection counts become $(0,0)$ and the centered updates are $(9/4,\pm5/4)$ with cosine $28/53$. This rules out applying the first assurance with unknown intersections. The [check](check_review.py) also constructs an unequal-quota example with centered updates $(0,900),(-1620,2160)$ and exact cosine $4/5$.

## Independent exact comparison

[The replay](check_review.txt) compares 16,807 coefficient tuples in $\{-3,\dots,3\}^5$ and twelve additional cases of touching zeros with perturbations as small as $10^{-80}$. It checks 7,336 specified-intersection decisions and 3,843 unknown-intersection decisions for all feasible counts at $2\le N\le7$ on seven stated rational profiles. In 320 of the latter cases the answer depends on the intersection. It also checks 1,752 pooled examples, strict collapse, the head-group ball boundary and seven invalid inputs. The finite comparisons supplement the proof.

**Independent support criterion.** Let $Q,P,R$ now stand for the two-by-two symmetric matrices of the three forms in (2). Use explicit centered indicator vectors to construct the entries. Under the strict axis checks $Q$ is positive definite. If one block vanishes, compare the remaining matrix directly to $Q$. Otherwise (2) is equivalent to the existence of $0<t<1$ with
$$
H(t)=t(1-t)Q-(1-t)P-tR\succeq0.
$$
For $x^\top Qx=1$, put $p=x^\top Px$, $r=x^\top Rx$. The minimum of $p/t+r/(1-t)$, allowing endpoint limits, is $(\sqrt p+\sqrt r)^2$. The maximum over $x$ of the former expression tends to infinity at both endpoints, so it has an interior minimizer. Its maximizing vectors there form the unit sphere in a top generalized eigenspace. Some maximizing vector must have zero derivative in $t$. Otherwise all maximizing derivatives have the same strict sign by connectedness, or by evenness if the sphere is two points. Compactness then allows a small shift decreasing the maximum, a contradiction. For that vector its convex scalar expression attains its own minimum at the same $t$. This proves equality of the two optimization orders.

Since $H(0)=-P$ and $H(1)=-R$ each has a negative eigenvalue, feasibility occurs exactly when some root of $\det H$ in $(0,1)$ has nonnegative trace. A positive definite feasible point leads to such a boundary by continuity. The script counts those roots including contacts of even multiplicity.

**Independent polynomial signs.** For polynomial $f$ and test $g$, the matrix with entries $\sum_{f(r)=0} r^{i+j} g(r)$, including multiplicities and complex roots, has signature $\sum_{r\ \mathrm{distinct\ real}}\operatorname{sign}g(r)$. Indeed distinct-root Vandermonde columns are independent. Each real column gets its multiplicity times $g(r)$, and a nonzero conjugate pair contributes opposite signs on the real and imaginary parts. The script obtains the entries by Newton sums and takes signatures by exact congruences. At roots of a derivative, comparing the sums for $g$ equal to the original polynomial and its square detects a negative critical value. At roots of $\det H$, combine signs using the indicator
$$
\frac{\operatorname{sign}(h)^2+\operatorname{sign}(h)}2
\left(1+\frac{\operatorname{sign}(\ell)-\operatorname{sign}(\ell)^2}{2}\right),
\quad h=t(1-t),\quad \ell=\operatorname{tr}H.
$$
This procedure shares neither the Sturm chain nor the squared support polynomial with the decision code.

## Timing and interpretation

For $0<m<N$ and $1\le k<N$ the feasible full quota endpoints satisfy
$$
\max(0,k+m-N)<km/N<\min(k,m).
$$
Thus an unrestricted full quota always allows an opposite-sign or zero-offset failure, even with a known head quota. A preselection guarantee needs externally justified quota restrictions, the mean separation and the trace bounds. If either label group is empty the two-group test is outside its domain. Full scoring followed by extracting these summaries remains an explanation under the pinned diagnostics plan. Streaming explicit gradients takes $O(Np)$ scalar work and $O(p)$ state for the summaries, in addition to obtaining the gradients. The procedure alone demonstrates no probe, time, or ranking improvement. Rounded traces and mean distances require independent error control before issuing an exact certificate.

**Optional observation for separate review.** The tests observed coordinatewise monotonicity in intersection counts. In fact for $z\ge0$ define
$$
D(x,y)=\sqrt{x^2+y^2+2cxy}-\sqrt{x^2+y^2-2cxy}.
$$
On the nonnegative quadrant this is homogeneous, nonnegative and concave. It is the perspective of $D(1,t)$ whose second derivative is
$(1-c^2)[(1+t^2+2ct)^{-3/2}-(1+t^2-2ct)^{-3/2}]\le0$.
Continuity includes $x=0$. Homogeneity and concavity imply superadditivity, which together with nonnegativity implies coordinatewise monotonicity. By $w_j\le\sqrt{u_jv_j}$, the increase of each right-hand summand from $-z$ to $z$ is at most $D(\sqrt{T_ju_j},z\sqrt{T_jv_j})$. Their sum is at most $D(a,bz)$ by (1). Consequently the support slack at $z$ is at least its value at $-z$. This suggests using the minimal intersection list alone. The verdict above uses the pinned two-extremes proof and implementation.

## Reproduction

From the checkout root set `R` to the directory containing this review and run the following in a shell with `pipefail`. The two diffs should be empty.

```sh
set -o pipefail
T=artifacts/tc-overnight/t/theory
shasum -a 256 -c "$R/inputs.sha256"
(cd "$T" && python3.11 -B check_trace.py | diff -u check_trace.txt -)
python3.11 -B "$R/check_review.py" "$T/trace_alignment.py" | diff -u "$R/check_review.txt" -
(cd "$R" && shasum -a 256 -c SHA256SUMS)
```
