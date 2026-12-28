# Which panels can attain the minimum probe cost?

**Supports.** This internal Codex audit checks the [panel review](../panel-limit/review.md)
at SHA-256 388a8a41db0d33fdba717430690dfdf00950e50a89fbedc1f07c98d1d6c38640
against the [omission theorem](../../omission/theorem.md) at
0520c166709a41bd85a3df5f25fb04d241690def87f327b6f60fb7cff621c9c4.
I found no material defect under the given information and cost assumptions.
The simultaneous gap rule is valid on every failure and optimal on every
gap panel. The [additional examples](outside.md) address sharpness outside
the gap. Those extensions and the new two-dimensional boundary below
await independent review.

## Approval, omissions and packing

Fix a passing reference before the private coins. Write $N$ for the number
of distinct probed IDs, $A$ for approval, $P=\Pr(A)$ and $O$ for the unprobed IDs.
The expected paid count is $n-\mathbb E[(n-N)\mathbf1_A]$ because
fallback reuses every reply. For any fixed failure changing exactly
$D$, every seed in $\{A,D\subseteq O\}$ repeats its transcript on that
failure by induction through stopping. Thus its probability is at most
$\alpha$. Conversely draw an omission set from the proposed masses,
compare all public data and the retained rows exactly, and refuse on
mismatch or unused mass. This gives precisely the corresponding constraint
sum on each failure with matching public data. The converse may store a
different full reference for each panel.

For singleton supports $J$, projecting a law off $J$ preserves the
constraints disjoint from $J$ and drops at most $\alpha|J|$ of savings.
Without a cap, pad a residual law to mass one with no omissions and
omit all of $J$ on an independent $\alpha$ coin. This proves additivity.
The padding step can violate a cap.

For weights $w_D\ge0$ of total $m$ and row loads at most one, a probe
hits at most one unit of weight. On approval at least $m-N$ weight
remains unhit. Summing the seed bounds gives
$\mathbb E[N\mathbf1_A]\ge m(P-\alpha)_+$. Consequently savings are at
most $nP-m(P-\alpha)_+$ and an integer cap $b$ requires
$(m-b)P\le\alpha m$. At $n=m=64$ and $\alpha=1/20$, this gives
at least $304/5$ rows after fallback and $P\le1/10$ at cap 32. A blind
coin attains the first. At cap 32 a uniform half-sample and exact
reference comparison followed by a $1/10$ coin attain the second.

## Gap and simultaneous attainment

Here hidden rows are unrestricted and $B=\|v\|>0$. With
$a_j=\langle p,h_j\rangle$, the positive axial key minus $B$ has
numerator $a_j-B\|h_j\|^2/(\sqrt{M^2+\|h_j\|^2}+M)$.
At cutoff $B$ it eventually crosses exactly when $a_j>0$.
For $a_j\le0$ every finite vector stays below $B$ by Cauchy and
$h_j\ne0$. Negating signs treats $-B$. Deletion exposes original rank
$k$ or $k+1$, including ties. The strict inequalities in (3) force
opposite membership at large length, hence opposite divergent centered
terms. The other terms stay bounded.

In the two-sided gap $t_{(k)}\ge B$, $t_{(k+1)}\le-B$, the hidden
contribution is strictly between the endpoints. The visible dots
are therefore positive on full winners and negative outside. This
fixes $S=F$ and gives $\langle p,(d_S)_{\rm visible}\rangle>0$.
Changing only insiders keeps all above $-B$, and changing only
outsiders keeps all below $B$. Either change alone is safe. Moving
one insider to $-Mv/B$ and one outsider to $Mv/B$ swaps those two
for large $M$, with opposite leading centered terms. The minimal
supports are precisely the cross pairs. For example, at
$q=(1\mid1/4)$ and rows $(1\mid0),(-1\mid0)$, replacing the two
hidden entries by $-5,5$ reverses the order and gives cosine $-1$.
Either single replacement keeps the order.

Pack $m=\min(k,n-k)$ disjoint cross pairs. On public sign failure
refuse. Otherwise testing **all** of the smaller side at its prescribed
endpoint would certify both membership and a nonzero update. Hence
each failure with those signs has a fixed bad row on that side.
Enter with probability $P>0$ and use uniform subsets with adjacent
integer sizes of mean $m(1-\alpha/P)_+$. The packing cap condition
makes the larger size with positive mass at most $b$. The chance of
entering and missing the bad row is $\min(P,\alpha)$, including the
zero-sample case. All gap panels pass every sampled check, so the
savings bound holds with equality. For $P=0$ abstain. Without a cap
take $P=1$. The same procedure applies to all panels without storing
a reference. The assumption $B>0$ matters. At $q=(1\mid0)$ with
opposite visible signs and two rows, all hidden completions pass and
zero probes suffice.

**Independent cross-check beyond the gap.** Every cross pair can still
cause a failure, even if a singleton already can. Set
$u_i=-aMv/B$, $u_o=bMv/B$ with $a,b>0$. Eventually $o$ outranks
$i$. Their comparisons with unchanged rows stabilize independently
of these constants, including equality with the limiting keys by the
endpoint calculation above. The leading component of $d_S$ along
$v$ is negative. For $d_F$ it is positive if only $o$ enters, or if
both enter and $b>a$, or if neither enters and $a>b$. Choose the
constants accordingly. This proves the universal packed lower bound
$(1-\alpha)\min(k,n-k)$ directly.

## Fixed lengths and the rank boundary

For each trial membership, use the corresponding other winners, include
the changed visible row in the constants, and keep the other cutoff ID
for ties. Expansion gives the three affine Gram entries in the theorem.
The squared radius is fixed. When hidden dimension exceeds the rank
of the two constant hidden parts, fix the projection onto their span
and fill the remaining radius along the component of $v$ perpendicular
to it. Pick its sign to favor the trial membership. If that component
vanishes any perpendicular direction works. This preserves the Gram
entries and cannot spoil even a strict membership inequality.

For nonnegative $X,Y$, $T\ge0$ and
$\|(X-Y,2T)\|\le X+Y$ mean exactly $0\le T\le\sqrt{XY}$.
Thus some $\rho T>Z$ witnesses strict angle failure. Check $X=0$
and $Y=0$ separately. Equality at a defined angle passes. Require
positive common slack for strict constraints. A radius interval
requires a variable radius and a positive denominator root, with
no claim of one convex program for the interval. The independent
[check](check.py) matched all four axial and transverse Gram triples
and both one-dimensional signs. The spurious one-dimensional ball
point indeed fails.

**A sharp two-dimensional test.** Take $k=1$, $\rho=4/5$ and
$$
 q=(1\mid0,17/50),\quad
 g_1=(1\mid-1/3,1),\quad
 g_2=(71/30\mid x,y),\quad
 g_3=(-67/15\mid-5/3,1),\qquad x^2+y^2=1.
$$
The visible tie favors 1. Row 3 has negative key. The full key of
row 2 increases in $y$, is below row 1 at zero and exceeds it at
$y_*=400/40001$. If row 1 wins, both updates share a nonzero visible
component. When row 2 wins, $y>0$. Rescaling to $3d_S,(3/2)d_F$ gives
$$
 X=C-2y-2x,\quad Y=C-2y+2x,\quad Z=D+2y,\qquad
 C=1981/100,\quad D=1581/100.
$$
On the circle $XY=(C-2y)^2-4(1-y^2)$ decreases for $0\le y\le1$.
Hence cosine is at least $D/\sqrt{C^2-4}>4/5$. Every actual direction
passes. The constant hidden parts $(1,1)$ and $(1,-1)$ span the plane.
The ball point $(0,y_*)$ gives a false failure with cosine
$63321581/79161981<4/5$. A free third coordinate $39999/40001$
restores unit length and makes this failure real.

## Scope and replay

In the proposed classifier, differentiating the logit times the
label-zero loss derivative $1/2$ gives exactly $((Hx,0),Ux,0)$
at $w=0,r=e_{\rm last}$. Changing a candidate column keeps every
logit and the query fixed. This changes the checkpoint. Structural
zero coordinates supply no free directions for the cone argument.

This addresses the [direction diagnostic](../../papers/selection.md#1-the-decision)
in the local LESSER discussion. It gives no guarantee conditional on
approval, no universal trained-model mechanism and no uniform coverage
promise on all perfect sets. The result counts full candidate replies
only. Query acquisition, visible work, exact comparisons and obtaining
updates are additional costs. [T](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)
asks for deterministic cutoff decisions and savings. Even the narrower
[partial-gradient question](../../../../records/5976515e-c00f-4a15-b71a-8b791824b963.md)
requires sharp score information. These results alone settle neither.
I did not check model data, timings, external papers or numerical
solver behavior.

The pinned replay matched. The [independent output](check.txt)
includes 7,604 finite gap completions, discrete approval laws at four
risks, 84 strict panels with their complements counted and 9,216
trials for residual supports. These are finite checks of the arguments.
Run from the repository root with Python 3.11.15 and assertions enabled.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/reviews/gap-check
p=artifacts/tc-followup/reviews/panel-limit
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/check.py" | cmp - "$p/check.txt"
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
