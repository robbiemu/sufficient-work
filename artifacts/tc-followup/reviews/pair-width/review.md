# Pairwise independent fields at an all-budget width

**Supported under the stated contract.** This internal Codex review checks the [width theorem](../../axes/pair-width/README.md) at SHA-256 `45f91649ebcb4a384648bfae4fba22e61d56923b896bc1f9fbf11625efe41646`. Both source manifests verified and the source transcript matched on Python 3.11.15. The [review inputs](inputs.sha256) pin the evidence, including the source bundle at `22fd3d8f083a2bc27009cf58f6935b72a5bc995e97fa5172b524cd962b568188`.

## Which minimum is attained

Take real source factors with both product operator norms at most one. Fix common orthogonal output axes, two private orthogonal input axes and one invertible inner gauge before sampling. Different fields in the two factors are independent in pairs, so the expected decoded product entry equals its target $t$. The bounds $\mathbb EZ^2\ge\mathbb E|Z|\ge |t|$ for an integer output give the entrywise costs $F_i$. Decomposing a matrix into its signed coordinate entries gives its nuclear norm at most its entrywise absolute sum. Singular axes for the second task attain the resulting lower bound $N_2$ in the orientation program. Compactness gives a minimizer at every feasible ceiling.

Among first-loss minimizers, take one minimizing the second entrywise cost. Let a coordinate have nonzero projection of length $u<1/\sqrt m$ into the common image. Its normalized projection onto the orthogonal complement has component $h=\sqrt{1-u^2}$ at that coordinate. Reflecting as in the [deletion argument](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection) loses that coordinate and charges at most $\sqrt{(m-1)(1-h)/(1+h)}<1$ of its removed magnitude to the other coordinates of each column. Indeed $\sqrt{1-1/m}>(m-2)/m$ for $m\ge2$. Some column has nonzero removed magnitude. The reflection decreases at least one objective strictly and increases neither, contradicting the two minimizations. Apply the same argument to each private transpose. In dimension one every active projection has length one. A zero product supplies no active private column. Thus every nonzero private column has length at least $\sigma/\sqrt{n_i}$ by the singular-value bound on its row space.

For the orthonormal image basis and its coordinate matrix, the active weight-row lengths are at least $1/d$ and private-column lengths at least $\sigma/d$. Both are at most one, using the individual product contractions. Rotating the basis rotates all these vectors together. Conditional on the other $r-1$ Gaussian coordinates, the first normalized coordinate has absolute value below $\alpha$ only if the first Gaussian is below $\alpha\|g_{2:r}\|/\sqrt{1-\alpha^2}$ in magnitude. The Gaussian density bound and Cauchy–Schwarz make the failure probability at most $2\alpha\sqrt r$ for the stated $\alpha$. The union bound over $dr$ coordinates is at most $1/(2\sqrt r)$. Fix one successful basis before sampling. Rank one is immediate.

Replication preserves the two spaces of the core. Appending bounded orthonormal directions paired with a zero operand restores the source image and concatenated private row space. The [rectangular orbit](../../axes/network-width/README.md#contract-and-orbit) then supplies the gauge. At joint rank zero the disjoint completions fit because $b\le k-a$. For a source already wider than the test one uses its supplied width. For a narrower source the construction charges the padded width.

## Pair laws and the capacity test

For every nonconstant type the count law exists. The binomial variance is at least the adjacent integer variance at the same mean. The two endpoint choices in the note have respective variances at least $\mu^2/4$ for $\mu\ge8d$ and $\mu(1+\mu)$ for the small-count range. Both dominate the required $\mu(1-p)$. Mixing preserves the mean. Cauchy–Schwarz gives $p^+\ge\mu/(1+\mu-p)$. All type counts can be independent across the entire transmission.

For distinct types in one group, let $J$ be the realized intersection. Uniformly permuting its slots gives joint hit probabilities $\mathbb EJ/L$ at an equal position and $\mathbb E(N_iN_j-J)/(L(L-1))$ at distinct positions. For a repeated type at distinct positions the numerator is $\mathbb E[N_i(N_i-1)]$. Across two groups independent permutations give $\mathbb E[N_i N_j]/L^2$ even when their placements were coupled. Consequently the stated unconditional intersection means suffice for pair independence of signed letters.

In each output cell the positive and negative masses sum to at most one by Cauchy–Schwarz. After matching opposite masses the total probability of its alternatives is the larger of the two sign totals. Every selected matched alternative contains two distinct groups, so it can spend at most one private count per group. The alternatives leave at most a single unmatched hit of the target sign in that cell. Conditional compensation in the global small-column list restores every prescribed mass by independence of the distinct required count availabilities.

For a small-column singleton, a matched pair, a private pair with one small column and a private pair with two small columns, the conditional probabilities are bounded respectively by

$$
 (1+B)C_0/L,\quad d(1+B)^2 C_0^2/(L^2\alpha\sigma),\quad
 (1+B)/C_0,\quad (1+B)^2/L .
$$

In the matched case the numerator mass is at most $\min(y,y')$, giving the denominator $\max(y,y')$ after the two availability corrections. Every active $y$ is at least $\alpha\sigma/d$. The two width conditions and $C_0=4H(1+B)$ bound all four displayed probabilities by $1/(4H)$. The event-count estimate is at most $d^4+2d^3<H$. At most one small-column event globally is therefore feasible at every count vector.

A weight type spends at most one hit per other weight, one per regular private column and one on the list. A regular private type spends at most one per weight, $1+\mu/C_0$ per other regular private type and one on the list. Both obey $d+1+d\mu/C_0\le5\mu/16<\lfloor\mu/2\rfloor$, using $\mu\ge8d$ and $C_0\ge16d$. A selected small type has at least one hit. The total counts per group obey $d(2L/C_0+2)\le L$. Individual pair slots and then separate singleton slots give precisely the scheduled intersections for every draw. Thus the adjacent output laws attain both entrywise costs, including deterministic zero at cancelling cells.

## Independent example and obstruction

The [exact check](check.py) uses an orthogonal weight matrix with rows $(3,4)/5,(4,-3)/5$, private columns $t(3,4)^\top/5,(4,3)^\top/5$ and $t=1/40$. Use 400 slots in each of two groups and divide both operands by 20 in each slot. The targets are $(t,0)^\top$ and $(24,7)^\top/25$. The second row has exact cancellation in the weak task and incomplete cancellation in the strong task. Same-operand pairs also consume slots in each group.

The checker derives three-point count laws independently, builds the actual hit sets for 468 schedules across four availability masks, and verifies every intersection at the minimum and maximum counts on each mask. The hit lower bounds and slot upper bounds then cover all intermediate counts. It integrates the permutation classes exactly for all 5,118,400 distinct physical pairs, checks both product means and obtains losses $(39/1600,6/25)$ at 6,400 payload bits. [Independent transcript](check.txt)

This example has a nonconstant orientation frontier. Let $\phi$ be the angle with cosine $24/25$ and sine $7/25$, and write $f(x)=\cos x+\sin x$. For a second ceiling $s\in[0,6/25]$ choose $\delta\in[0,\phi]$ with $f(\delta)=1+s$. Distance to the nearest coordinate axis is measured modulo $\pi/2$. The strong direction must have distance at most $\delta$, hence the weak direction has distance at least $\phi-\delta$. Equality comes from rotating the strong direction to angle $\delta$. The first price in the orientation program is therefore $t f(\phi-\delta)-t^2$, becoming $t-t^2$ above that interval. The check covers three exact rational ceilings and 719 rational rotations. The explicit sampler above attains the upper-ceiling endpoint. The general theorem permits the design to vary with the ceiling.

Keep the basis, slot scaling and copy count and shrink $t$ to $1/1000$. The new centers obstruct adjacency. Zero in the weak second row forces the two opposing intersection counts to agree. Their common value is at most the product of the two weak private counts. Pair independence forces its required mean to be $12t/25$, while the latter product has mean $192t^2$. The ratio is $5/2$ at this scale. Turning an obstruction at these centers into a lower bound for the optimized width would require controlling the other permitted gauges and axes.

The verified conclusion is an exact minimum for every budget at the common sufficient threshold $a+b-2r+rL$, of order $\sigma^{-1/2}$ with dimensions fixed. It charges every physical field and permits real transforms and probability tables free at setup, joint encoding of both requests, encoder randomness and a shared weight draw. [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also asks about clipping, vector and lattice codebooks, side information and operational rates. This proof covers its specified scalar correlated-rounding contract.

Run from the repository root.

~~~sh
set -eo pipefail
x=artifacts/tc-followup
for d in "$x/axes/pair-width" "$x/reviews/pair-width"
do
  shasum -a 256 -c "$d/inputs.sha256"
  (cd "$d" && shasum -a 256 -c SHA256SUMS)
  python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
done
~~~
