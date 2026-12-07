# Exact candidate retrieval with one random minimum per visited region

This result concerns [Li's ideal perturbed retrieval](https://arxiv.org/html/2610.24991v1#S4.SS1).
It preserves every sampled set and introduces zero missed Horvitz–Thompson mass
in [Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9).
Even so, the unsampled pool can contain most of the ordinary attention mass.
The deterministic K3 requirement and the pinned p95 comparison remain separate.

## Index and joint law

Fix the inputs of one call, including an exact window. Let $n$ be the number
of pool rows. Use a disjoint binary forest whose only randomness is generated
fresh during the call. Each node $R$ stores or implies its cardinality $m_R$,
its children, and a way to bound each individual logit in it by $u_{Rh}$.
Replace each bound by the minimum of it and its ancestors' bounds. For example,
with a covering center $c$ and radius $r$, use
$(q_h^\top c+\|q_h\|r)/\sqrt d$.
A mass upper bound also bounds an individual weight, but its per-row average
need not. For Li's original grid, find the exact unperturbed maximum
$c_h^*$ over pool and window before sampling. Put
$w_{ih}=\exp(s_{ih}-c_h^*)$, $b_{Rh}=\min(1,\exp(u_{Rh}-c_h^*))$.

The reference has iid $U_i$ uniform on $(0,1)$ across pool rows. These are
shared by all heads and levels. Write $T_i=-\log(1-U_i)$, an exponential
clock of rate 1. Li's score perturbation is $-\log U_i$. For each root draw
its minimum clock $t_R\sim\mathrm{Exp}(m_R)$ independently. On first splitting
$R$, choose the winning child $C$ with probability $m_C/m_R$ and give it
$t_C=t_R$. Give the other child $D$ the clock $t_R+\mathrm{Exp}(m_D)$
using a fresh residual. Cache both minima. Inside a leaf, one may continue
splitting down to singletons using the same leaf bound without further
headers. Alternatively, expose clocks in increasing order, with a uniform
unused row for each clock and fresh exponential gaps of rate equal to the
remaining count. Save the first unused clock, and use a sparse random
permutation if leaf initialization matters.

For a requested head and threshold $(h,\tau)$, descend only when
$1-\exp(-t_R)\le\min(1,b_{Rh}/\tau)$. For a simultaneous group take the
maximum over its requests. Probe a row on its first leaf-envelope hit,
then use the exact score and the same $U_i$ to determine its true inclusion
for each requested head and level. Cache exact keys across pivot and
candidate probes. Maintain exact scores of false candidates for future
levels. Read each sampled value once. Revisit suspended nodes as thresholds
decrease, retaining their original minima. Finish all samples for the
current request before testing its certificate. Grid buckets can schedule
the first possible visit per active head. A simpler bounded-grid traversal
may retest cached nodes at each request without more external reads.

Before conditioning, the two child minima are independent exponentials of
rates $m_C,m_D$. Given their minimum, the winning label is independent of
that minimum and has probabilities proportional to rates. The other minimum
has the stated conditional law by memorylessness. Conditional on their own
minima the children can recurse independently. Thus every partial transcript
can be completed to one dense iid vector. Choices of which node to expose
next, conditional on the exposed transcript, preserve this coupling. At every
request the pruning test rules out only impossible hits. All samples, heavy
sets, estimates and sample-based stops agree pathwise in exact arithmetic.
An exact-score fallback can abandon sampling. A fallback that continues
perturbed retrieval must complete the *same* random vector.

This is equality in law with the ideal draws, not the outputs of a specified
token hash or a proof about rounded floating-point random number generation.
For iid $M$-point draws $U_i=z_i/M$, $z_i=1,\ldots,M$, there is an exact
integer analogue. The count of assignments with minimum $t$ in $m$ rows is
$Q_m(t)=(M-t+1)^m-(M-t)^m$. Conditioned on parent minimum $t$, draw child
minima $x,y$ with probability $Q_{m_C}(x)Q_{m_D}(y)/Q_m(t)$ for
$\min(x,y)=t$. This handles ties. It provides a small exact test. For a
finite grid all inclusion probabilities must reflect the rounding of cutoffs
to grid fractions. Li's continuous probability argument and the following
bounds use the continuous model.

An immutable-chunk spatial forest with dyadic carries already supports
disjoint append, implicit children and sealed row offsets
([repository record](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/records/d99cbc20-e341-4e06-86bf-b580d2411e40.md)).
Split roots at window or pool boundaries, or handle the boundary rows
directly, matching the target partition. The clocks live only for a call.
There is no random index to update on append. A stored cumulative value norm
maximum can avoid a linear norm-field scan. Charge it, all window and
boundary reads, root headers, child headers, offset or page transactions,
exact probes, any intermediate codes, fallback and scratch traffic.

## Adaptive cost identities

For the cost analysis let the tree and its inherited upper bounds be fixed
given the inputs. Requests and stopping may depend on true sample histories,
including exact scores and values of hits, and on fixed inputs. Neither a
false candidate nor a random bound test may affect which request comes
next. This restriction concerns the cost argument only. Li's reference
decisions have this form. Assume a finite schedule and count work through
the last sampling request, excluding a subsequent exact fallback.

Let $S$ denote the union of true pool hits. For a request schedule $A$ put

$$
p_i(A)=\max_{(h,\tau)\in A}\min(1,w_{ih}/\tau),\qquad
e_R(A)=\max_{(h,\tau)\in A}\min(1,b_{Rh}/\tau).
$$

The empty maximum is zero. These are cutoffs, and need not be conditional
probabilities given the actual schedule. Define a shadow schedule $A^{-R}$
by suppressing all true hits in $R$ while fixing all outside randomness
and all inputs, including maximum scores. Extend the stopping rule
arbitrarily on impossible histories. The two schedules agree up to and
including the request of the first true hit in $R$, or throughout if
none occurs. In particular the event of touching at least one true row in
$R$ is identical under the cutoffs of the shadow schedule, applied to the
original unsuppressed uniforms. The same holds for ever triggering its
envelope. An envelope trigger occurs at or before any true hit there,
and inheritance guarantees its ancestors trigger on the same request.
Independence of the shadow schedule from the uniforms inside $R$ gives

$$
\begin{aligned}
\Pr(R\text{ ever triggers})&=
\mathbb E[1-(1-e_R(A^{-R}))^{m_R}],\\
\Pr(S\cap R\ne\varnothing)&=
\mathbb E[1-\prod_{i\in R}(1-p_i(A^{-R}))].
\end{aligned}
$$

In the first equation one can also use a singleton $i$ with its leaf's
envelope. Then, writing $e_i=e_{\mathrm{leaf}(i)}$, the chance that $i$
triggers as a candidate and is never sampled is exactly
$\mathbb E[e_i(A^{-i})-p_i(A^{-i})]$.
These are logical candidate counts. The pivot can make some raw probes free
through reuse. No shadow run is needed in the implementation.

## What pointwise tightness buys

Assume for each node and head
$b_{Rh}\le\kappa\max_{i\in R} w_{ih}$, $\kappa\ge1$. Thus
$e_R(A)\le\kappa\max_{i\in R}p_i(A)$ for any schedule.
Writing $s=\mathbb E|S|$, the number of distinct triggered nodes of size
$m$ in a dyadic forest has expectation at most

$$
\min(n/m,\kappa m s).
$$

Indeed $1-(1-e)^m\le m e$ and the shadow hit probability is at least its
largest row probability. Sum over disjoint size-$m$ nodes. Splitting the
geometric sum at $\sqrt{n/(\kappa s)}$ gives
$O(\sqrt{\kappa ns})$ triggered nodes across all dyadic sizes. Count the
roots plus at most two new header reads per internal split. The same bound
covers refining clocks to singletons when the tightness hypothesis holds
at every such virtual node. Otherwise use the leaf clock gaps.

With $B$ rows at most per leaf, at most $\kappa(2B-1)s$ distinct candidates
are triggered in expectation. To see this, write $p_i=p_i(A)$ on the actual
schedule and use a superscript minus for cutoffs on $A^{-i}$. Then

$$
\mathbb E p_i\le\Pr(i\in S)+
\mathbb E[(1-p_i^-)p_i^-]\le2\Pr(i\in S).
$$

If $i$ realizes the largest shadow cutoff in its leaf, $e_i^--p_i^-\le
(\kappa-1)p_i^-$. Otherwise
$e_i^--p_i^-\le(1-p_i^-)e_i^-\le
\kappa(1-p_i^-)\sum_{k\in\mathrm{leaf}(i),\,k\ne i}p_k^-$. Both terms
are nonnegative, so their sum always bounds the gap. On the no-hit event
for $i$ the schedules agree, hence
$\mathbb E[(1-p_i^-)p_k^-]=\mathbb E[\mathbf1_{i\notin S}p_k]$.
Sum the gap bounds, then add the $s$ true hits. If envelopes are within
factor $\kappa$ of *every* row's weight, direct comparison on $A^{-i}$
gives the stronger bound $\kappa s$.

For the pivot use best-first search for each head, caching rows and
headers across searches. Begin with the exact window maximum. Expand the
largest logit upper bound only while it exceeds the best exact score.
Read all rows of a leaf on expansion. Every expanded node has bound at
least $c_h^*$, since if the maximizer remains unopened its frontier bound
is at least $c_h^*$, and otherwise the incumbent is already $c_h^*$.
Thus $b_{Rh}=1$ there. Such a node contains a row with $w_{ih}\ge1/\kappa$.
Let $K$ be the number of pool rows this close to the pivot for at least
one head. Provided each head really requests $\tau_0=1$, $K\le\kappa s$.
Distinct expanded pivot nodes of size $m$ number at most $\min(n/m,K)$.
Their sum is $O(K\log(1+n/K))$ for $K>0$, zero otherwise. Raw pivot pool
reads are at most $BK$. Exact node logit maxima and deepest-first ties
find one maximizing leaf per head if the window did not already suffice.

Consequently $\kappa s=o(n)$ and $B\kappa s=o(n)$ suffice for sublinear
expected header and raw key counts with a sublinear window, boundary and
root count. For fixed-size headers and row transactions these bound expected
persistent reads. Fixed group and grid sizes bound retests per cached node.
Index size and construction, numerical comparison cost, priority queues and
scratch, and dense fallback must be accounted for separately. An extra
$O(n)$ fallback has sublinear expectation only if its probability tends to
zero (or its incremental cost is otherwise sublinear). A profile or a ball
gives no universal useful $\kappa$.

## Boundary examples

Take $n=L^2$ with dyadic $L>B$ and one pool row of weight $1/L$ per aligned
size-$L$ node, all other weights $n^{-2}$, and an exact window maximizer of
weight 1. Even with exact regional maxima, each such node triggers at the
first level with probability $1-(1-1/L)^L$. This costs
$\Omega(\sqrt n)$ splits in expectation. Yet the expected union size is at
most $(1+1/n)/\tau_J=O(1)$ for a fixed last grid level, by domination
with the full deterministic grid. This shows the square-root rate can be
necessary for this traversal. Scalar keys with a stored maximum per
region suffice. The lower bound concerns this particular pruning rule.

For a complete denominator call, write $a=\log(2/\delta_j)$ and
$\rho=\epsilon/(1+\epsilon)$. The Chernoff set implies
$dD/\tau\le\sqrt{2ak}+2a$. For the upper endpoint put $x=\mu-k\ge0$.
The defining divergence is $\int_0^x t/(k+t)\,dt\ge x^2/(2(k+x))$,
and for the lower endpoint it is at least $(k-\mu)^2/(2k)$ when $k>0$.
The case $k=0$ is direct. Since the window or the heavy set contains
a maximizer, $\widehat D\ge 1+\tau k$ for $\tau\le1$. Maximizing
$\sqrt{2ak}-\rho k$ gives $a/(2\rho)$. Thus
$\tau_J\le\rho/(2a+a/(2\rho))$ forces $dD\le\rho\widehat D$ for every
count, precluding denominator fallback. This argument does not cover the
other stopping rules.

Conversely, let all true pool weights be $n^{-2}$ with exact window
maximum 1, but give every pool node upper weight 1. At level zero the
pivot is already proved by upper bounds equal to the window score.
Every candidate is triggered. The expected union is at most
$1/(n\tau_J)$, yet every pool key and every header is visited.
Chronological leaves with balanced keys $(-2\log n,\pm 2\log n)$ and
query $q/\sqrt d=(1,0)$ realize these upper bounds with exact centers
and radii. The bound spends its uncertainty in the wrong direction.
If only internal headers are this loose while leaf maxima are exact,
all headers are still read at level zero.
