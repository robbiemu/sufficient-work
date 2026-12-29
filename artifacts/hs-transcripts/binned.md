# Robustness of the private permutation lower bound under real perturbations

This combines the [two-draw entropy argument](spine.md) with the [input separation](sensitivity.md). A successful mask on a perturbed real input need not determine even one exact private product. We track which responses agree to a given **precision**. No precision restriction on the algorithm is imposed.

Use large dyadic $d$, $\lambda=\sqrt{2\ln(4d)}$, $g\to\infty$, $g\lambda\le\sqrt d/2$ and $\sigma=g\lambda/d$. Write $F(t)=(\log t)^2/\log\log t$ for large $t$ with base-two logarithms. Give the algorithm the [same transcript](sensitivity.md#a-common-prefix-of-observations) of fewer than $5d$ probes for free. There is a distribution of raw sign Hadamard completions independent of the bank, for each $d,g$. For **any** fixed unit vector $x$, take independent uniform perturbations of its coordinates in $[-\sigma,\sigma]$ to form $X$.

Except on a set of perturbations of probability $2^{-\Omega(d\log g)}$, the following holds simultaneously for every deterministic strategy knowing the bank and distribution, even with unbounded computation. The chance over completions of reaching $D_X\le\lambda$ using fewer than
$$
                            c d F(g)                                       \tag{1}
$$
additional scalar probes is at most $2^{-\Omega(d\log g)}$, for an absolute $c>0$. The guarantee can require success only on all consistent members of the distribution's support. This strengthens the [earlier smoothed lower bound](perturbations.md). There is also a version allowing very small error on the actual table.

## Product accuracy and line entropy

In the notation of [the window proof](spine.md#one-window-of-the-private-transform) take $J$ independent cores of dyadic order $T$, $n=JT$, and any prescribed $\Delta>0$. Use the raw transforms, so each Walsh step adds or subtracts. The $J$ real input vectors may be arbitrary functions of the transcript. Let $E$ be an event of positive probability on which a transcript estimate of every raw product coordinate is accurate to $\Delta$ in absolute value. Write $B=\log(1/P(E))$ and take expectations under $E$. We claim that the [alternative (11)](spine.md#averaging-the-costs) still holds for $q$ probes if the average repeats are at most $3n/4$, counting repeats in the input to each layer **in bins** of length $\Delta$.

For real $z$ write $[z]=\lfloor z/\Delta\rfloor$ and apply this coordinatewise. Use $[Y]$ for the selected slice after the window in the conditioning instead of $Y$. Each inverse Walsh or permutation step has absolute row sums one. Thus a tail on which the output estimate is accurate takes the estimate back to within $\Delta$ in each coordinate of $Y$. The possible bins there are among the center bin and its two neighbors.

For the reference distribution in (4) of that proof take the inverse through a random conditional tail as there, bin it, then add a uniform offset from $\{-1,0,1\}$ independently to each bin. This gives mass at least $3^{-n/r}$ times the conditional probability of accuracy on this slice, where $r=2^s$ and the window length is $s$. Independence in the original conditional law and the same cross-entropy argument now give
$$
                 \sum_w H([Y]\mid W,M)\le B+n\log 3.
$$
Draw $U,U'$ independently given $W,M,[Y]$. Equations (5) and (6) hold with this binned entropy in place of $a_w$. The actual final differences lie strictly between $-\Delta$ and $\Delta$, so their binned empirical entropy is at most one on each line.

At each step let $p$ measure empirical entropy in bins. In a sum $Z=\epsilon P_* X_*+G$ with known lines $X_*,G$, known $\epsilon=\pm1$ and a random permutation $P_*$, code
$$
                        Z_0=\epsilon P_*[X_*]+[G].
$$
The permutation multiplicity bound applies exactly to $[X_*]$. At every position $[Z]-Z_0\in\{-1,0,1\}$, so the empirical entropy of $Z_0$ is at most that of $[Z]$ plus $\log 3$, by taking a uniform random position in the realized line. Apply (7) to $Z_0$ to recover (8) and (9) with just another constant loss per layer. No rounded quantity is used as input to the next actual transform. For example in units $\Delta=1$ a difference of $-0.2$ gives bin $-1$ even when both terms give bin zero. A claim of final bin zero would be too strong. The extra $O(s+1)$ loss in (10) is negligible compared with $\log h$ in that proof.

## Choosing the cores behind the same short transcript

Take $T$ the largest dyadic integer at most $g^{1/4}$ and use $\Delta=\sigma/T$. In the [private grid behind the prefix](sensitivity.md#private-matrices-behind-exactly-those-answers) use inner width $2T$ and $L=d/(2T)$ blocks, of which $1+\log L$ are public. Choose all private order-$T$ tables independently by the preceding permutation construction. Write $J_*$ for their number, so $J_*\sim L$. Only the private response in a selected inner row family is needed. Its contribution from block $j$ is the raw product with
$$
 v_j(k)=s_{j,0,k} X_{j,0,k}-s_{j,1,k} X_{j,1,k}.
$$
The outer row zero adds these products and a public term. Each scalar read is either public or one private sign up to a known factor.

Fix all permutations in one block and fix one of its $4^T$ signings. The coordinates of $v_j$ are independent with densities bounded by $1/(2\sigma)$. In any layer $k=T/16$ binned repeats give $k$ linearly independent star differences as in [the repeat estimate](spine.md#ensuring-few-repeats-under-conditioning), now all of magnitude below $\Delta$. After composing with the invertible prefix they have integer coefficients and some nonsingular $k$-column minor of absolute determinant at least one. Fixing all other input coordinates, the available volume in these $k$ positions is at most $(2\Delta)^k$. Thus the probability of the selected repeats is at most $(\Delta/\sigma)^k$. A union over all layers, stars and signings costs at most
$$
                   4^T D\binom{T}{k}(h\Delta/\sigma)^k
                        =2^{-\Omega(T\log T)}
$$
for $D=\lfloor(\log T)/2\rfloor$ and $h=T/2^D$. Call such a core bad if some signing has this many repeats in some layer. Before any conditioning, bad events on the private blocks are independent. A subset union and Markov therefore show that, except for $2^{-\Omega(d\log g)}$ of perturbations, the probability over tables of more than $J_*/8$ bad cores is at most $2^{-\Omega(d\log g)}$.

Fix any other perturbation. On **every** specified subset of $J=\lceil J_*/2\rceil$ private cores and for any deterministic adaptive rule, the probability of estimating all their products up to $\Delta$ on at most $q=c d F(g)$ probes is at most $2^{-\Omega(d\log g)}$. To see this, expose the other cores as independent auxiliary data. For each fixed setting, take the event $E$ of short accurate answers **and** at most $J_*/8$ bad selected cores, truncating the tree at the budget. Its average repeat fraction is at most $1/4+1/16$ since goodness holds for all signs. Use the alternative above with $n=JT=\Theta(d)$ and sufficiently small $c$. Average back, then add the exceptional probability for bad cores. This reasoning allows the estimates and selected signs to depend on the observed data.

## Ranges at a successful transcript

At a leaf fix any common mask. The private tables are still independent under the conditional product measure. In each of the $T$ inner rows the raw ranges add, so their total is at most $2\lambda\|X\|_2\le 4\lambda$. At most
$$
                  4T\lambda/\Delta=4dT^2/g=o(J_*)
$$
cores can have a coordinate of range greater than $\Delta$. Pick a subset of $J$ other cores and report the midpoint values. All these choices are functions of the transcript, allowing arbitrary computation. On first reaching feasibility a strategy can stop and make those choices. A union over at most $2^{J_*}$ subsets in the estimation bound proves (1). The same bound holds jointly over tables and independent coins of a zero-error algorithm, by fixing its tape on the finite support.

## Allowing some erroneous masks

Now let the mask at a short leaf be any actual output. For each private product consider the maximum conditional mass of an $\ell_\infty$ ball of radius $\Delta$, attained since the support is finite. Apart from short leaves of probability $2^{-\Omega(d\log g)}$, fewer than $J$ cores have such mass at least $1/2$. Otherwise on a fixed subset of $J$ such cores the best estimates simultaneously succeed with conditional probability at least $2^{-J}$ by independence. Sum over the possible subsets and use the estimation bound.

On each remaining short leaf take two independent posterior draws. In expectation at least $J_*/4$ private products differ by more than $\Delta$ somewhere. With absolute positive probability at least $J_*/8$ do so. Conditional on the magnitudes of all differences, choose one inner coordinate with at least $J_*/(8T)$ such blocks. The differences there are independent symmetric signs times the given magnitudes, since each block may be swapped independently.

Put $l=\lceil C d T^4/g^2\rceil$ for a sufficiently large absolute $C$. This is $o(J_*/T)$ as $T^6/g^2\to0$. Split those large differences into $l$ groups of size at least $J_*/(16Tl)$. Each group sum has variance at least $J_*\Delta^2/(16Tl)$ and fourth moment at most three times the squared variance. By symmetry and Cauchy–Schwarz, with probability at least $1/24$ the sum exceeds or equals the square root of half this variance.

All group events hold together and the remaining sum is nonnegative with probability at least $24^{-l}/2$. The total difference is then at least
$$
                   \Delta\sqrt{l J_*/(32T)}>4\lambda ,
$$
by substitution and the choice of $C$. Hence at least one draw fails. After averaging over the leaf and arbitrary independent coins we get
$$
  \Pr[\text{return in at most }q\text{ probes}]
  \le 2^{-\Omega(d\log g)}+2^{O(d T^4/g^2)}
                             \Pr[\text{failure on the actual table}].     \tag{2}
$$
The exponent absorbs constants since $d/g^2\ge4\lambda^2$.

For example, take any fixed $0<\gamma<1/2$, $g=d^\gamma/\lambda$. All perturbations have Euclidean norm at most $d^{-1/2+\gamma}$. For every fixed $\delta>1-2\gamma$, choose instead $T$ the largest dyadic integer at most $g^\eta$ with $0<\eta\le 1/4$ and $1-2\gamma+4\gamma\eta<\delta$. The proof above is unchanged, now with constants allowed to depend on $\gamma,\delta$. The distribution uses this $T$. For per-table error at most $2^{-d^\delta}$ the right hand side of (2) is $o(1)$. Thus the worst-case expected cost is $\Omega_{\gamma,\delta}(d F(d))$ for perturbations of **any** prescribed unit center, apart from a set of probability $2^{-\Omega_{\gamma,\delta}(d\log d)}$. This is a high-probability assertion. For a basis-vector center, a sufficiently small open box of perturbations keeps $\|X\|_1\le\lambda\|X\|_2$ and requires no probes. The dependence of the error regime on the perturbation scale is important. At constant error a random mask already has a guarantee of success probability at least $1/2$ on the true table, even without the transcript.

This lower bound still permits polylogarithmic overhead in [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). It is a sensitivity result obtained by changing the bank. It does not give the same lower bound for an unperturbed flat input.
