# What must survive an unsuccessful mask check?

Here is an adaptive [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) criterion with two tools. First test one or more proposed masks by products. Then use other products to reduce the rank of the differences that still matter. A single test can dispose of unlimited ambiguity if it passes. Even a failure helps if its **particular measured outputs** put the surviving tables into a simple enough class.

The [active-family argument](templates.md#a-local-count-restricted-to-consequential-ambiguity) uses Hamming counts and charges scalar observations. The criterion here uses the geometry of **linear relations between rows**. Its converse gives a distribution on differences where every prescribed nonzero subspace is unlikely to be present. This includes all anonymous changes behind a failing answer, with no assumed template or catalogue.

## Setting and adaptive rule

Let $F$ be any finite family of raw order-$d$ sign Hadamards, $d\ge2$, possibly the survivors at a transcript. Fix a bank, and charge deterministic adaptive scalar probes with unlimited computation. A product through $A$ or $A^\top$ with entries from $\{0,\ldots,d-1\}$ costs at most $P$ probes, with setup, uniformly on $F$. For uniformly cheap products, signed polynomially bounded entries cost only a constant factor or logarithmic overhead by digit splitting. For now allow any known mask test costing $V$ that either certifies a returned mask on its entire leaf or declares failure. It may perform several attempts adaptively. The test and its failure branches can depend on the current survivor set.

Examples:

* For polynomial integer inputs test a list of $k$ guesses at a cost of $\widetilde O(kmP)$ using exact products. A failure branch specifies all their products, all guesses and every probe. It is enough to analyze the possibly larger set with just these product values.
* For real inputs, round each normalized vector to a grid with denominator $\lceil d/\delta\rceil$ for $\delta=d^{-O(1)}$. Accept if all approximate peaks are at most $\lambda-\delta$, with $\lambda=\sqrt{2\ln(4md)}$. Every mask with actual peak at most $\lambda-2\delta$ passes. A failure of this conservative test need not invalidate a sharp mask.

Take $S$ to contain the union of the input supports, possibly all columns. Collapse a family of rank diameter zero on $S$ by directly signing its known restriction. For tables $A,B$ use
$$
        D=(A-B)_{:,S}/2,\qquad r(A,B)=\operatorname{rank}_{\mathbb R}D .
$$
This is a pseudometric by subadditivity. Equality on $S$ suffices. Empty banks of nonzero tests are immediate. Write $Q(G)$ for optimal additional depth of the original mask task on a subfamily $G$. Fix a fallback budget $q\ge0$ and write $C_q(G)$ for the union of the inclusion-minimal subfamilies of $G$ with $Q>q$. This operation is monotone, idempotent, and vanishes exactly when $Q(G)\le q$. Any irreducible obstruction in a smaller family is still irreducible in the larger one. No computation bound for finding this set is assumed.

Let $h\ge1$ be an integer and $L=\lceil\log_2 d\rceil+1$. At each stage take $W=C_q(G)$ for the current family $G$. If empty, finish in $q$ more probes. Otherwise put $r=\operatorname{diam} W\ge1$. Run the chosen test. On **each** failure branch let $Y$ be its survivors and $Z=C_q(Y)\subseteq W$. Consider only pairs in $Z$ at rank distance $>r/2$. Call them the required pairs.

Use the following sufficient condition on every failure branch. Pick a finite collection of pairs of real subspaces $(U,V')$ of $\mathbb R^S,\mathbb R^d$ respectively, allowing either to be zero. Each required pair must have at least one entry of the collection satisfying
$$
         U\subseteq \operatorname{row}(D),\qquad
         V'\subseteq \operatorname{col}(D).
$$
Require
$$
      \sum_{(U,V')} d^{-h(\dim U+\dim V')}<1 .                         \tag{1}
$$
The collection can depend on the failure, and it can be empty when no pairs are required.

**Bound.** If these choices exist for every nonempty active family $W=C_q(W)\subseteq F$ then
$$
                     Q(F)\le q+L(V+2hP).                               \tag{2}
$$
It suffices to run each preliminary test on $W$ only and to use its $W$-survivors. A successful terminal family in $W$ has depth zero. A branch outside $W$ may be filled arbitrarily until its next stop. In either case the full surviving family has empty $q$-core at such a stop, so a final depth-$q$ tree for the actual survivors works. This qualification matters when the supplied table was never active.

To prove the bound, use $h$ independent uniform grid vectors in each orientation, padding by zeros off $S$ on the input side. If a required pair collides on every reply, these forward vectors are perpendicular to its whole row space, and the other vectors to its column space. For a prescribed $k$-space a uniform grid vector is perpendicular with probability at most $d^{-k}$ by conditioning off $k$ pivot coordinates. By (1) there exists a choice separating every required pair. Search for it deterministically. After these products the active diameter has at least halved by monotonicity. This proves (2), including the case where $Z$ disappears before the products. Finiteness causes no issue with real subspaces. For each nonempty set of pairs covered by one entry, replace each space by the intersection of the corresponding row or column spaces. The coverage and dimension can only increase. Only finitely many intersections occur and they are defined over the rationals.

In particular it suffices that the number of **distinct restrictions** in each failing $Z$ be at most $d^{hr/2}$. Use both full spaces for each required pair, paying strictly less than $d^{-hr}$ per pair. This condition counts only sets with a common history of measured failures. If one only knows a count bound before testing, the same rule works with the empty preliminary test and $V=0$.

## A distribution that a hard family must sustain

Suppose $h\ge4$ and $Q(F)>q+L(V+2hP)$. There exists a nonempty active $W\subseteq F$ of rank diameter $r$ with the following property. For **every** preliminary deterministic test of depth at most $V$ on $W$, some failure branch admits a distribution on its required pairs $(A,B)$ such that for all fixed subspaces $U,V'$ with $k=\dim U+\dim V'\ge1$,
$$
 \Pr[\,U\subseteq\operatorname{row}(D),\
             V'\subseteq\operatorname{col}(D)\,]<d^{-(h-3)k}.           \tag{3}
$$
In particular $Q(Z)>q$ there. This applies to tests that always declare failure after arbitrary extra probes. For a test trying several masks by products, all pairs can be chosen with the **same** failed product replies to every attempt.

Indeed by (2) some active $W$ has no preliminary test meeting the condition. On a failure branch with no cover (1), start with the at most $N_0=2^{2d^2}$ required ordered pairs. If (3) fails for the uniform distribution on the remaining pairs, remove a fraction $p\ge d^{-(h-3)k}$ with its witnessing subspaces. The charge in (1) is at most $p d^{-3}$. The sum of removed fractions is at most $1+\ln N_0$ by integrating the reciprocal of the remaining count. Since $(1+2d^2\ln 2)d^{-3}<1$, removing everything would give a forbidden cover. The remaining nonempty uniform distribution works. Thus one needs no minimax assumption or randomness in the probe strategy.

Some immediate implications, with logarithms natural, are as follows.

* The number of different **pairs of spaces** on this branch is greater than $d^{(h-3)r}$, by applying (3) to each full pair of spaces at their realized ranks. In particular $\ln |Z|>(h-3)r\ln(d)/2$.
* A prescribed list of $M$ nonzero vectors in the input space meets the row space with probability at most $M d^{-(h-3)}$. The same holds on the other axis. This applies even to vectors computed from the transcript and the measured failures before choosing a pair. For instance the probability of **any** nonzero row or column of the restricted difference $D$ with at most $a$ nonzero entries is at most
$$
                   2 d^{-(h-3)}\sum_{j=1}^a {d\choose j}2^j.
$$
  One counts ternary words, with no factor for the number of lines. The statement covers their presence anywhere in the appropriate space. Larger collections of prescribed independent directions pay the joint exponent in (3).
* For full $S$, $\operatorname{Ham}(A,B)=\|D\|_F^2\le d\,r(A,B)$ since $\|D\|_{\rm op}\le\sqrt d$. Thus the entire branch lies in a Hamming ball of radius $rd$. The [cofactor count](../kh-sprint-2026-12-19/h1/cofactors.md) gives $(h-3)\ln d=O(r\ln^2(2d/r))$. The [single-template bound](templates.md#a-sharper-count-inside-one-orbit) gives $\Omega((h-3)r\ln d)$ log many inequivalent tables when $h/\ln d$ is sufficiently large. All those conclusions apply **inside the same failing branch**.

**Example.** Take $S$ to be all columns. Fix a raw table and allow all signed column permutations. A pair differing by a swap of columns 1 and 2 has $e_1-e_2$ in its row difference space. In general left multiplication by the fixed invertible table preserves row spaces. Every nonzero difference of the two signed permutation matrices has a nonzero row of support at most two. All differences are therefore covered by fewer than $4d^2$ lines on the input side. Four forward grid products suffice for $d\ge3$. In fact two suitably chosen integer products already suffice to distinguish the signed columns by their distinct nonzero labels. The point of (1) is that it does not require the changing lines to be visible as physical row differences. The same example on the transposed side explains the use of both axes.

**Boundary.** Without a cheap implementation of products, (2) may cost more than a scan. The [direct sum](../h-geometry/amplification.md) implies cheap products are necessary for universal cheap mask probes at dyadic widths. Under that hypothesis, a super-near-linear obstruction to sharp signing would require the simultaneous behavior (3) for arbitrarily large polylogarithmic $h$, even after arbitrary preliminary tests at any prescribed near-linear budget. This conclusion concerns decision trees. The search over active families and subspace covers has no charged near-linear implementation here. A failure of (1) alone gives no lower bound.
