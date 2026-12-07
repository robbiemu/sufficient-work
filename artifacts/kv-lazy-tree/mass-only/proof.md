# A mass bound for exact lazy sample retrieval

Fix one group, its visible keys, window, values and query directions. Write
\(w_{ih}=\exp(s_{ih}-c_h^*)\) for the pool weights after the exact
pool-and-window maximum. Each head makes its first request at \(\tau=1\).
The finite later schedule and its stop depend only on true sample histories
and fixed inputs. Across the pool, independent \(U_i\) are shared across
heads and levels. The true inclusion at a request is
\(U_i\le \min(1,w_{ih}/\tau)\). Let \(s\) be the expected number of
distinct true sample rows through the last request. Charge any later dense
fallback separately.

Choose positive row rates \(v_i\), fixed before this call's fresh marks,
with exact additive totals \(V_R=\sum_{i\in R}v_i\) on a dyadic forest.
Suppose the accessible head coefficients satisfy

\[
  w_{ih}\le C_{Rh}v_i,\qquad C_{Rh}V_R\le\kappa\sum_{i\in R}w_{ih}.
\]

Tightening \(C\) by the minimum along its ancestor path preserves both
inequalities. The construction must have access to the corresponding
unnormalized coefficients before computing \(c_h^*\). A profile may
depend on previous calls, provided each current call uses fresh independent
marks. Reading the profile, obtaining coefficients, building and updating
metadata, the exact window, and any fallback require their own charges.

## Sum-only traversal and exact pivot

Give row \(i\) the clock \(T_i=-\log(1-U_i)/v_i\). Node minima have
exponential rate \(V_R\); a conditional split copies the minimum to a
child selected in proportion to its rate and draws an independent
exponential residual for the other child. This is the joint-law
construction in [the original proof](https://github.com/robbiemu/sufficient-work/blob/cd2a99f71a3226c7a119c3f5137653f484e9cf67/artifacts/kv-lazy-tree/anchor.md).

At a request put \(\gamma=\max_{(h,\tau)}C_{Rh}/\tau\). Use any
inherited nonincreasing \(\overline M_R\ge\max_{i\in R}v_i\) with
\(\overline M_R\le V_R\), in particular \(V_R\) itself or the exact maximum.
For \(x=\gamma\overline M_R\ge1\), descend. Otherwise descend
if \(t_R\le -\log(1-x)/\overline M_R\). The right-hand side increases
in \(\gamma\) and \(\overline M_R\). A qualifying row necessarily passes
every ancestor test because \(-\log(1-z)/z\) is increasing. A reached leaf
can draw conditional member clocks and refine only rows for which
\(U_i\le\min(1,\gamma v_i)\). Opening the entire reached leaf supplies a
simpler bound for the work proof.

Condition on marks outside \(R\) and use the schedule that suppresses
all true hits in \(R\) as in the [shadow identity](https://github.com/robbiemu/sufficient-work/blob/cd2a99f71a3226c7a119c3f5137653f484e9cf67/artifacts/kv-lazy-tree/proof.md).
Ancestor inheritance makes the event of ever triggering equal to the
corresponding test against that independent shadow schedule. On the
request attaining \(\gamma\), a saturated true row makes a true hit
certain. Otherwise put \(z=\sum_{i\in R}w_{ih}/\tau\). The probability
of at least one true hit by the full schedule is at least \(1-e^{-z}\)
on the shadow cutoffs and \(\gamma V_R\le\kappa z\).

When \(x<3/4\), \(-\log(1-x)\le2x\). The trigger probability is at
most \(1-\exp(-2\gamma V_R)\le 2\kappa(1-e^{-z})\). When \(x\ge3/4\),
we have \(z\ge3/(4\kappa)\), so the true region hit probability is at
least \((1-e^{-3/4})/\kappa>1/(2\kappa)\), by concavity. Thus
the probability of ever triggering a node is at most \(2\kappa\)
times its true hit probability.

The earlier maximum-aware test, which descends unconditionally already at
\(\gamma\max_i v_i\ge1/2\), also retains factor \(2\kappa\). To see this,
let \(p_i=w_{ih}/\tau<1\), \(P=1-\prod_i(1-p_i)\), and
\(e_i=\gamma v_i\). For every \(j\),
\[
 \sum_{i\ne j}p_i\le \log\{(1-p_j)/(1-P)\}\le (P-p_j)/(1-P).
\]
Domination and \(\sum e\le\kappa\sum p\) imply
\(e_j\le \kappa p_j+(\kappa-1)\sum_{i\ne j}p_i\).
When \(\kappa P\le1\) this is at most \(\kappa P\). Otherwise
\(\kappa P>1\). Hence \(\min(1,\max e_i)\le\kappa P\), so that the
unconditional branch has \(P\ge1/(2\kappa)\). The branch at
\(x=1/2\) with a sum bound in place of the individual maximum can
instead use the coarser constant \(1/(1-e^{-1/2})\) times \(\kappa\).

In the best-first pivot search use the unnormalized form of
\(C_{Rh}\overline M_R\). Initialize with the exact window; expand a maximum
upper bound while it exceeds the incumbent and read every row of an expanded
leaf. Every expanded node has head bound at least the exact pivot, hence
normalized \(C_{Rh}V_R\ge1\). Its true head mass is at least \(1/\kappa\).
Over disjoint nodes at one size, each expanded node can be charged to
\(\sum_{i\in R}\max_h w_{ih}\). The total is the expected simultaneous
first-level union and is at most \(s\).

For size \(m\), expected distinct sampling triggers are at most
\(\min(n/m,2\kappa s)\), and the number of distinct pivot expansions
is at most \(\min(n/m,\kappa s)\). With leaf capacity \(B\), the total
expected header count is the root count plus
\(O(\kappa s\log(1+n/(\kappa s)))\); whole-leaf exact pool reads are
at most \(3B\kappa s\). A nonzero dense fallback probability must
be accounted for. A fixed span in any initially requested head gives
\(s\ge n e^{-\Delta}\); selecting better clock rates cannot remove
that initial sample load.

## The common-profile oracle

Put \(D_{Rh}=\sum_{i\in R}w_{ih}\) and
\(a_{Ri}=\max_h w_{ih}/D_{Rh}\). After normalizing the local profile
to mass one, the envelope conditions are equivalent to
\(\kappa v_i\ge a_{Ri}\). Necessity follows by substituting the upper
bound on \(C_{Rh}\); sufficiency uses \(C_{Rh}=\max_i w_{ih}/v_i\).
The single-node optimum is \(Q_R=\sum_i a_{Ri}\le H\) for \(H\) heads,
achieved by \(v_i=a_{Ri}/Q_R\).

One additive profile on an entire tree must satisfy
\(\kappa v_i\ge a_{Ri}\sum_{j\in R}v_j\) for every member and region.
For a fixed positive trial vector \(v\), let
\[
  F_i(v)=\max\{v_i,\max_{R\ni i}a_{Ri}\sum_{j\in R}v_j\}.
\]
The minimum and maximum of \(F_i(v)/v_i\) bracket the optimal
simultaneous distortion on that root. The maximum is achieved as an
upper bound by the trial vector itself. For any feasible \(u\), choose
an \(i\) minimizing \(u_i/v_i=t\); monotonicity and homogeneity give
\(\kappa u_i\ge F_i(u)\ge t F_i(v)\). For disjoint roots, take the maximum
over roots of their respective bounds. The numerical replay initializes
each root at its single-node optimum, iterates \((F(v)+v)/2\) for 40 steps
with per-root mass normalization, and returns these bounds. The computed
ratios use binary64 arithmetic on the captured score arrays.

For a depth-\(d\) tree with at most \(d+1\) tested regions on any
root-to-row path, a shared profile always exists with
\(\kappa\le H(d+1)\) if all current weights are given. For each root
form the nonnegative matrix
\(L_{ij}=\sum_{R\ni i,j}a_{Ri}\), whose entries are positive because the
root covers every pair. Each column sums to at most \(H(d+1)\). Its
positive Perron eigenvector satisfies \(F(v)\le\max(1,\rho(L))v\).
The oracle construction needs the live weights and does not provide a
cheap way to obtain their coefficients or publish new rate sums.

## Where a common profile fails, and where the weaker bound helps

For \(n=2^d\), use one head with pool weights \((1,n^{-2},\ldots,n^{-2})\)
and another with weight \(1/n\) on every row, both with unit exact-window
maxima. At a spine region starting at row 1 and of size \(2^j\), the hot
head puts fraction \(p_j=1/[1+(2^j-1)n^{-2}]\) on row 1. The uniform
head forces every row's share of a node of size \(m\) to be at least
\(1/(\kappa m)\). Thus its right half takes at least \(1/(2\kappa)\) of
that node's profile mass. Iterating and then applying the hot-head
constraint gives \(p_j/\kappa\le(1-1/(2\kappa))^j\) for every \(j\).
Conversely, at each spine node assign \(1/(2\kappa)\) of its profile
mass uniformly to the right child and pass the rest left. Every
off-spine region is uniform, the outermost half has the smallest per-row
share in a spine node, and the cold hot-head probabilities are no
larger than uniform. These inequalities are therefore sufficient as well
as necessary. In particular \(\kappa\log(\kappa/p_d)\ge d/2\),
and the optimal order is \(\Theta(d/\log(d+1))\). For the upper order,
take \(\kappa=2d/\log d\) for large \(d\); the bound
\(\log(1-x)\ge-2x\) for \(x\le1/2\) gives
\(\kappa(1-1/(2\kappa))^d\ge \kappa e^{-d/\kappa}\to\infty\).

There is a cheap, append-stable choice of rates \(v_1=1\) and
\(v_i=2^{-\lceil\log_2 i\rceil}\) for \(i\ge2\). Each complete dyadic
ring contributes exactly \(1/2\) to a spine, so its total is
\(V_R=1+j/2\). The hot head on the spine uses \(C=1\);
the uniform head uses \(C=2^j/n\). Every off-spine region is constant in
both heads and in rates. The mass distortion is at most \(1+d/2\).
All totals and coefficients follow from interval endpoints and the
stated score family. With a fixed positive last threshold, the expected
sample union is \(O(1)\) by the full-grid bound. Thus even the sum-only
traversal uses \(O(\log^2 n)\) expected headers and \(O(B\log n)\)
expected pool-key reads before fallback on this family. This family is
specified for each cache length; its bounds do not assert such
coefficients for changing real decoder queries.

With exactly one unit-weight window row, the uniform head in this same
example puts ordinary probability \(1/(2n)\) on each pool row. A
2.5% ordinary missed-mass limit requires retaining at least
\(\lceil0.95n\rceil\) exact pool rows in the explicit-retention model.

With flat true weights and a flat unit window pivot the same clock
scheme has distortion one, but every row is sampled immediately.
Separately, when a head assigns uniform ordinary probabilities to visible
rows, retaining exact rows covering \(1-\eta\) of its mass costs at
least \(\lceil(1-\eta)n\rceil\) for \(n\) visible rows. Coverage of the
perturbed sample and coverage of ordinary mass have distinct criteria.
