# Pointwise savings after fallback

**Supported.** This internal Codex review checks [the theorem](../../omission/theorem.md)
at SHA-256 0520c166709a41bd85a3df5f25fb04d241690def87f327b6f60fb7cff621c9c4
against [the plan](../../plans/omission.md). Count distinct full candidate
rows, reuse probes and charge every abstention $n$. Fix the input before
the coins. The same rule must meet the risk cap on every failing input.
The result concerns centered direction, separate from the
[uniform perfect-set guarantee](../../papers/selection.md#2-three-sharp-probe-limits)
and [T's deterministic cutoff criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md).
The empirical census, timings and checkpoint behavior are outside this review.

## Probe and omission arguments

Write $O$ for the omitted rows on approval and $P=\Pr(A)$.
For any fixed failure differing exactly on $D$, the same coins produce
identical transcripts on every approving path with $D\subseteq O$.
The stopping decision is part of that transcript. Thus the mass of
these paths is at most $\alpha$. Conversely the LP can choose $O$
first and compare every public observation and all rows outside $O$
to a fixed passing reference. Assign unused mass to abstention.
This realizes each constraint as the approval probability on the
corresponding failure. It requires exact comparisons and allows a
different installed rule for each reference. An integer cap $b$ on
approving paths restricts the LP to $|O|\ge n-b$.

In the uncapped LP the optimum is exactly $\alpha |J|$ plus the optimum
on the remaining rows using only failure sets disjoint from $J$.
The singletons already dominate every constraint meeting $J$.
Project any feasible law to the remaining rows for the upper bound.
For equality pad a remaining law to mass one with the empty omission,
then append all of $J$ independently with probability $\alpha$.

More generally put nonnegative weights of total $m$ on failure sets,
with load at most one on each row. On approval at least $m-N$ weight
is wholly omitted. Summing the constraints bounds the expected wholly
omitted weight on approval by $\alpha m$. Hence
$$
 \mathbb E[(n-N)\mathbf1_A]\le\min\{nP,\alpha m+(n-m)P\},\qquad
 (m-b)P\le\alpha m.
$$
The second inequality assumes the cap. Taking singleton weights one
proves (1) and (2). With all 64 rows forced and risk $1/20$, the
minimum expected paid count is $304/5$, and the maximum approval
probability with cap 32 is $1/10$. The blind coin and the sampled
reference comparisons attain these respective bounds.

## An exact regime outside the sufficient test

Assume unrestricted hidden rows and $B=\|v\|>0$. Write
$a_j=\langle p,h_j\rangle$. Along $u_j=\pm Mv/B$ the score key
approaches $\pm B$. When the limiting key strictly forces membership
opposite to $S$, the centered coefficients have opposite signs and
both norms diverge. This proves (3). Deleting a row leaves cutoff
$t_{(k)}$ or $t_{(k+1)}$ even with ties, proving (4).

At outsider threshold $t_j=B$, entry for all large positive axial
lengths still holds if $a_j>0$ since
$B(\sqrt{M^2+\|h_j\|^2}-M)\to0$. If $a_j\le0$, the key is strictly
below $B$ for every finite completion. Negate the signs for an insider
at $-B$. Preventing a crossing alone need not protect direction.

Every passing panel forces at least $(1-\alpha)\min(k,n-k)$ expected
paid rows. Indeed, (3) forces every outsider if $t_{(k)}<B$, or every
insider if $t_{(k+1)}>-B$. The remaining case is the gap
$$
             t_{(k)}\ge B,\qquad t_{(k+1)}\le-B .
$$
Here the hidden contribution to each normalized key lies strictly
between $-B$ and $B$. Thus $a_i>0$ on the full winners and $a_o<0$
outside, so $S=F$ and $\langle p,(d_S)_{\rm visible}\rangle>0$.
Changing only insiders keeps every insider above $-B$, ahead of all
unchanged outsiders. Changing only outsiders keeps them below $B$.
Either way the sets stay equal with nonzero update, so $J$ is empty.

For any insider $i$ and outsider $o$, take
$u_i=-Mv/B,\ u_o=Mv/B$. For large $M$ the new full set exchanges
these rows by sign. The two centered updates divided by $M$ tend to
$-v/B$ and $v/B$ in the hidden space. Hence the minimal failure sets
are precisely the cross pairs. Matching disjoint pairs gives weight
$m=\min(k,n-k)$, proving the lower bound. In the two-row control
$(-5,5)$ fails, giving exact maximum savings $1+\alpha$.

**Simultaneous attainment on the gap class.** Check the public signs
and sample the smaller side uniformly, testing keys $\ge B$ on insiders
or $\le-B$ on outsiders, according to the side sampled. Passing every
test on that whole side certifies the set and nonzero update by the
same sign argument. Every failure with the public signs has at least
one bad row on that side.

For any desired approval probability $0<P\le1$ satisfying the cap
inequality, enter this test with probability $P$. Randomize the sample
size between the adjacent integers with mean $m(1-\alpha/P)_+$.
This fits the cap. Approve only if all checks pass, otherwise complete
in full, including when the test is skipped. On a failure the
probability of testing and missing a fixed bad row is $\min(P,\alpha)$
when public signs pass. Every gap panel saves $nP-m(P-\alpha)_+$
in expectation, attaining the bound without installing any reference.
For $P=0$ always abstain. Without a cap take $P=1$.

## One artificial architecture

The [classifier construction](../row-gap/review.md#fixed-queries-and-actual-gradients)
also permits arbitrary column changes in this information model.
For inputs $x=e_1,\ldots,e_{n+1}$, take fixed $H$ with columns
$h_1,\ldots,h_n,p$ and trainable $U$ with columns $u_1,\ldots,u_n,v$.
Use features $(Hx,w^\top Ux)$ and logit twice their dot with a trainable
readout $r$. At $w=0,r=e_{\rm last}$ all logits vanish for every input.
The derivative of label-zero binary logistic loss at zero is $1/2$.
Thus gradients with respect to $(r,w,U)$ are
$((Hx,0),Ux,0)$. All scores, lengths and centered comparisons are
preserved under this common zero padding. Varying $U$ changes the
checkpoint while preserving the function. The rule cannot read $U$
directly. This establishes realizability in a constructed family and
gives no counterfactual claim for a fixed trained transformer.

## Fixed lengths and the limits of axial changes

After fixing the trial membership, freeze the other winners and include
the changed row's visible component in both constants. Expanding the
two squared lengths and their dot gives exactly the three affine
expressions in the theorem. The membership constraint uses the other
cutoff row's priority at equality. A perpendicular coordinate fills
the missing length of a projection. Otherwise the projected norm must
equal $r$. Zero norms fail and equality at positive target cosine
passes. For an interval require $r\ge0$ and the positive denominator
root. This equivalence allows every hidden direction at the permitted
length, subject to membership.

A useful relaxation is exact if hidden dimension exceeds the rank of
$\{x_h,y_h\}$, in particular in dimension at least three. Use the
ball even if $v$ completes a basis. Preserve both dots with $x_h,y_h$
and spend all available remaining length along the residual of $v$
with sign favoring the desired membership. If that residual is zero,
either direction in the complement works. This preserves $X,Y,Z$ and
all strict membership tests. At fixed $r$ the resulting strict angle
failure can be checked with a second-order cone,
$$
 T\ge0,\qquad \|(X-Y,2T)\|\le X+Y,\qquad \rho T>Z .
$$
Check $X=0$ and $Y=0$ separately. Strict constraints can share a
positive slack. This is a mathematical test, with no floating solver
accuracy claim.

For a strict example use $k=1$, $\rho=4/5$,
$q=(1,0\mid1/8,0)$ and rows
$(1,0\mid-1,6),(1,1\mid1,6),(-1,0\mid u)$ with $\|u\|=6$.
The visible winner is 1 and the full winner 2. Row 3 stays last.
The [exact replay](check.txt) gives the Gram entries of $3d_S,3d_F$.

| $u$ | $X$ | $Y$ | $Z$ | Decision |
|---|---:|---:|---:|---|
| $(6,0)$ | 122 | 53 | 65 | Pass |
| $(-6,0)$ | 50 | 125 | 65 | Pass |
| $(0,-6)$ | 158 | 161 | 137 | Pass |
| $(0,6)$ | 14 | 17 | -7 | Fail |

The final two choices agree on every full score and length. Both
axial tests miss the failure. Conversely, retain the visible rows
but use one hidden coordinate with $v=1/8$, hidden rows $-1,1,u$
and $|u|=7$. Both actual signs pass with
$(X,Y,Z)=(63+6u,66-6u,42)$. The spurious projection $w=0$ fails.
A useful next check is how many axial misses the cone test certifies
on fixed-length panels.

## Replay

Use Python 3.11.15 with assertions from the repository root. The
[check](check.py) ranks signed squared keys with exact fractions,
reselects the winners and recomputes both updates. It enumerates
three choices per row on four small gap panels, extracts minimal
failure sets, and checks the sampling masses against every enumerated
failure for four risks and every cap through $m$.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/reviews/panel-limit
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
