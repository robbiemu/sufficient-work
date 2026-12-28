# One common rounded row

**Supported.** This internal Codex review checks [the coupling lemma](../../axes/hyperplane/cuts.md)
at SHA-256 `8fa35f5f9442331cc31b08fc78e4493049739a4fde2b24e4b0cf4c1ab7d1bacd`
against [the plan](../../plans/hyperplane.md). The law of the row depends only
on its center $x$. Each fixed column $y$ must satisfy
$\|y\|_2^2+(x^\top y)^2\le1$. I found no missing hypothesis for this lemma.
The factorization, width application and its implementation are outside this review.

## The law and the product

Remove deterministic indices first. For the remaining ones write
$t_i=a_i^2/(1-a_i^2)$, $a_i=|x_i|$, $g(u)=\sqrt{u/(1+u)}$ and $f=1-g$.
Let $T_i$ shift a function's argument by $t_i$. The proposed mass on exactly
$C$ is
$$
\left[\prod_{i\in C}(I-T_i)\prod_{i\notin C}T_i f\right](0).
$$
At a positive starting point the differences integrate
$(-1)^{|C|}f^{(|C|)}$ over a box. This is nonnegative since $f\ge0$ and
$-f'$ is a positive constant times the product of the two inverse powers in
the proof. Continuity of the finite sum handles zero without differentiating
there. Summing over the choices outside $J$ while forbidding hits on $J$
leaves just $\prod_{i\in J} T_i f$ evaluated at zero. This recovers total
mass one and all hit probabilities, including $g(t_i)=a_i$.

For disjoint sets with argument sums $u,v$, the hit covariance is
$f(u+v)-f(u)f(v)$. In $1/f(u)$ both factors
$\sqrt{1+u}$ and $\sqrt{1+u}+\sqrt u$ are submultiplicative under addition.
For the second, the two mixed terms in the product dominate $\sqrt u+\sqrt v$.
This proves the needed sign. An always active bit makes any set containing
it a certain hit. Zero bits have no effect.

With $s=x^\top y$, the added bit is always active and selected with
probability $|s|$. Balance thus forces the original product to have
sign $\operatorname{sign}(s)$ whenever nonzero and mean $s$. At zero it
vanishes on every supported draw. In fact $|s|=1$ is impossible since
the norm constraint would force $y=0$. A unit entry of $y$ forces all other
entries and $s$ to vanish. Each zero term has an inactive or unselected bit,
so its side is immaterial. The empty row and empty family are harmless.

## Why the cut test is exact

Write $q_i$ for the mass both active and selected. Then
$0\le q_i\le a_i$ and $0\le z_i-q_i\le1-a_i$, precisely the stated bounds.
A balanced draw gives a circulation by recording joint masses by state.
Conversely, inside a positive state, divide its flows by the state mass.
Complement the active negative-side probabilities. The resulting cube
point has sum equal to the number of active negative indices. Every vertex
of this slice is binary by moving two fractional entries in opposite
directions. Undoing the complement gives balanced choices. On inactive
indices use probability $(z_i-q_i)/(1-a_i)$ if $a_i<1$. The auxiliary
index always has $q_*=z_*$.

After sending the lower bounds, let $b$ be incoming minus outgoing mass at
each vertex. Supply positive $b$ from a source and drain negative $b$ into
a sink. Saturation requires residual outgoing capacity at least $\sum_S b$
on every set $S$, and suffices by max-flow min-cut. This is the incoming
lower versus outgoing upper test. Without $o$ inside, placing $A$ and
$N\setminus B$ inside charges each state either its mass times $X$ outside
or its mass times $Y$ inside. Minimizing independently yields (4).
Complementation gives exactly the reverse tests.

## Estimates on all cuts

Dropping zero lower bounds from $A$ only strengthens the test. Empty $A$
passes directly. The slack before Cauchy–Schwarz in (5) equals
$$
\lambda\sum_{P\setminus A}a_i z_i+
\sum_{N\setminus B}(u_i-\lambda a_i z_i)\ge0.
$$
The norm bound includes the auxiliary coordinate exactly once.

For $m\ge2$, the last weight $d$ in a nonsingleton bin satisfies
$m(R_i-d)\le R-d$ and $2d\le R_i$. Hence $(m+1)R_i\le2R$.
Bounding the linear and quadratic terms separately gives
$R_i(1+R_i)\le R(1+R/m)$. Singleton bins use
$R_i\le R$ directly. Empty bins give zero. Thus $\mathbb E K\ge H$,
including $R=0$. As $K\le\min(m,Y)$ and $X\le m$, the pointwise
bound and disjoint hit covariance give $\mathbb E\min(X,Y)\ge SH/m$.

The difference of squares has last two terms
$(1-h)^2\delta^2-\lambda^2D$. Use $D\le\delta^2$ below $\delta=1$
and $D\le\delta$ above it to get (6). When $h\ge1/m$,
$1-h\ge\lambda$ also gives $1-h-h\lambda\ge(1-h)\lambda$.
For $h<1/m$ the cubic multiplying $h$ in the bracket is at least
$2m-4+1/m>0$. This includes $h=0$ with zero bracket.

For $m=1$, the probability of a lone hit on the $A$ side is
$g(T+t)-g(T)$ with $T=\sum_B t_j$. It decreases with $T\ge R$
and vanishes if $B$ contains a unit. At $a=0$ take $\lambda=0$.
At $a=1$ take $\lambda=1/(1+R)$, giving $g(R)\le g(T)$.
For $0<a<1$ and $a^2+R\ge a$, the rationalized inequality follows by
bounding $\sqrt R/\sqrt{a^2+R}$ by one and replacing $R$ by $(1-a^2)R$
in both remaining denominator factors. Otherwise $g(R+t)^2\le g(R)^2+a^2$
by subadditivity of $u/(1+u)$. Convexity in (8) reduces the check to
$R=a(1-a)$. There $g(R)\ge a\sqrt{1-a}$ follows from
$(1-a)(1-a^2)\ge0$. Writing $b=\sqrt{1-a}$, the final difference is at
most $a/(\sqrt{1+b^2}+b)\le1-b$. This covers $R=0$ as well.

## A joint draw and two limits

Take identity pivots and $x=(7/17,-1/7)$. The active states
$00,01,10,11$ have masses $(68,2,34,15)/119$. For $y=(17,49)/52$,
$s=0$ and the second active selection needs mass at least $31/364$.
It can occur only in state $11$. Independent active bits give just
$1/17$. The [explicit conditional tables](check.py) use all $15/119$
in that state, then fill the missing marginals on inactive coordinates.
Two further columns $(17/28,-1/4)$ and $(17,56)/119$ have means of the
extra output $2/7$ and $-1/119$. Splitting after column one gives task
squared Frobenius norms $1345/1352$ and $85497/113288$, both below one.
All 22 joint outcomes attain adjacent products. Expected losses are
$371/1352$ and $114423/113288$ at $2(3\cdot2+2\cdot3)=24$ bits.

For $x=(a,-b)$ with $0<b<a<1$, take $y=(b/a,1)$. Again $s=0$.
The second term must be selected. Under (2) the probability of its being
active alone is $g(t_1+t_2)-a>0$. Thus the norm ceiling cannot increase
uniformly for this law, even by an arbitrarily small positive amount since
the excess is $(b/a)^2$. A different law can nest the second hit inside
the first and select the first term on the joint hit, filling its remaining
mass on inactive first bits when $b/a-b\le1-a$. This always holds here.
Whether a different common law can enlarge the guaranteed region remains open
in this check.

The original row reveals $W=|U|$. Taking a conditional product over any
fixed finite family gives the common draw. The [model](../../../tc-overnight/shared/theory/nuclear-axes.md#model)
charges decoded fields, including fixed entries. Auxiliary choices stay
at the encoder. Exact sampling can require irrational probabilities and
the state set can grow exponentially. The argument gives no bound on
random bits or runtime. A transposed application must check each whole
concatenated row norm. Separate task operator bounds alone need not imply
this. The lemma addresses only part of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Independent controls

For each of four row laws and 1,091 columns the replay compares (4) with
the feasible means of triples $(V_1,V_2,U^\top V)$ obtained directly from
admissible signed outcomes in each state. The support function sums the
state maxima with their probabilities. Within a state every difference
of triples has entries in $\{0,\pm1\}$. Partition direction space by all
such comparison planes through zero, including the coordinate planes.
Each closed chamber is pointed and the support function is linear on it.
Its rays are cross products of two plane normals up to scaling, so testing
all integer directions in $[-2,2]^3$ suffices. The tests agree in all
4,364 cases. The proposed law passes all 734 columns inside (1).

Separately, the replay bounds each subset probability on a dyadic grid of
step $2^{-128}$ by integer square roots and interval subtraction. It uses
the lower masses of all 64 states to test (5)'s final radical against
$\delta+\mathbb E\min(X,Y)$ directly for 6,305 disjoint pairs with
nonempty $A$. This includes zero and unit bits, both branches for each
size class and equality at both branch thresholds. No comparison was
inconclusive.

Run from the repository root with Python 3.11.15 and the standard library.
The [pinned inputs](inputs.sha256) and [transcript](check.txt) matched.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/reviews/hyperplane-cuts
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
