# The degree cost of forgetting row order

The [matched conflicts](invariant.md) and [sorting test](blind.md) use all the tests on one witness without depending on the row order. How much of a lift is needed to see such a change?

Call a polynomial in physical reply bits invariant if its value is unchanged by permuting the row indices simultaneously on the test registers, including their copies and chains. Leave the public bits fixed. Count degree in **bits**.

* On the stated initial trials, up to degree $r=\lfloor c_1\ln d/\ln\ln d\rfloor$ for a small fixed $c_1>0$, for **any two** supplied tables one legal word per table gives exactly the same values for **all** such polynomials simultaneously. Constants may depend on the fixed log powers of the layout. Allow $\lfloor N^{3/4}\rfloor$ additional wrong bits. Even arbitrarily many adaptive reads restricted to those values cannot distinguish the two. The same holds for a list of up to $d^{1/16}$ tables.
* Conversely, degree $\lfloor\log_2 d\rfloor+1$ always recovers the entire multiset of rows of bits in a given reply. This includes all gray choices and errors. Thus it suffices for any decision from that reply that ignores the row order. The two bounds are within a factor $O(\ln\ln d)$ on the eligibility examples.

This bounds the degree of the **observed statistics**. It does not lower-bound the running time of an unrestricted decoder.

## The exact information in a degree

Group the $q=\operatorname{polylog}(d)$ test bits at a given row into a Boolean vector $x_i$, including all bank labels and depths. Other bits are public functions of the witness or can be cleared. For $E\subseteq[q]$ write
$$
                 m_E(x)=\prod_{j\in E}x_j,\qquad
                 C_E=\sum_{i=1}^d m_E(x_i).
$$
Knowing the public bits and all $C_E$ for $|E|\le r$ is equivalent to knowing all invariant polynomials through degree $r\ge1$. Average each monomial over row permutations. With its public factors removed the numerator is a sum of products over distinct row indices. Expand distinctness by inclusion-exclusion on equality of pairs. Each term factors into counts, merging sets of bit labels by union when their rows coincide. The resulting sets still have size at most the original degree. Conversely each count and each public bit is itself an invariant polynomial.

## Concentration without independence between rows

Use either the [flat](bank.md#the-flat-bank-really-reaches-this-call) or the [diffuse](blind.md#inputs-and-the-initial-call) bank. We need just the stated initial packet, a common scalar residual, and test blocks $A\operatorname{diag}(V_l)$ with raw sign matrix $A$, public multipliers of peak $O(1/\sqrt d)$, and polylogarithmically many repetitions and labels. Take
$$
                    v=\sqrt2 a g,\qquad g\sim N(0,I_d)
$$
as in the [first-call calculation](marginals.md#a-common-transcript-of-counts) with free register zero. Here $a^2=\Theta((\ln d)^{-(9+2c)})$, $|f|\le5/8$. Each input, residual and test coordinate has variance $O(a^2)$, and the packet length only needs $\|g\|^2\ge d/2$. Thus **the same draw fits the entire list** with probability tending to one. The remaining public measurements fit on boxed inputs. Clear the tiny internals. Use identical public choices on all tables.

Before conditioning on feasibility, give each test bit an independent uniform threshold in $[\tau,2\tau]$ with the prescribed endpoint decisions. The entire bit vector on one row has the same law for every row and every table, since its signs can be absorbed into $g$. For any fixed subset of the rows and any $E$, the sum of $m_E$ over that subset has variance $\widetilde O(d)$ uniformly. Conditional on $g$ its variance is at most $d$ by independent rounding. Its conditional mean is the sum of products of piecewise linear probabilities of slopes bounded by $1/\tau$ in absolute value. As a function of all the row signals this sum has Lipschitz constant at most $\sqrt{dq}/\tau$. The stacked map from $g$ to the signals has polylogarithmic operator norm because each block has norm at most $\sqrt{2d}\,a\|V_l\|_\infty$, with scaling down on the copied chains.

For completeness a Lipschitz constant $K$ here gives variance at most $\pi^2 K^2/8$. With $g'$ an independent copy, integrate the derivative of the function along $g\cos t+g'\sin t$ for $0\le t\le\pi/2$. Its velocity is independent standard normal given the position, so the expected squared derivative is at most $K^2$. Apply Cauchy–Schwarz and divide the expected squared endpoint difference by two. The piecewise smooth functions used here are absolutely continuous on the path, with the derivative identity almost everywhere.

## Exact agreement within the error allowance

Let $\mathcal E$ consist of all nonempty $E$ of size at most $r$. Its cardinality $p$ is at most $d^{1/24}$ by choosing $c_1$ small enough, since $q$ is polylogarithmic. Reserve $\lceil d^{0.69}\rceil$ rows for each $E$, disjointly. Replacing all their test bits costs at most $pq\lceil d^{0.69}\rceil=o(d^{3/4})$ errors per table. On the other rows, write $C'_E$ for the undisturbed counts.

With probability tending to one every $C'_E$ on every table is within $d^{5/8}$ of its common mean. Use the variance bound and a union bound of cost at most $p d^{1/16}$ against failure $\widetilde O(d^{-1/4})$ per count. Choose such an outcome with a feasible common draw. As in the [local correction](local.md#integer-coordinates-for-the-local-statistics), change coordinates to the integers
$$
               G_E=\sum_{\mathcal E\ni F\supseteq E}(-1)^{|F|-|E|}C'_F .
$$
Their deviations from their common means are at most $p d^{5/8}\le d^{2/3}$. A reserved row having ones exactly on $E$ adds one to $G_E$ and zero to all other coordinates, by cancellation over subsets. A zero row contributes nothing. Therefore every table can reach the coordinatewise maximum of the realized vectors. Inverting the change of coordinates gives identical counts of every required type. The reserved rows are simply errors on the original hidden vector. There is no assumption that one may change the witness separately for different counts.

In particular one **binary threshold** of this degree cannot distinguish the two entire row orbits even with noninvariant coefficients. Average over simultaneous row permutations of each constructed reply, realizing them on correspondingly permuted tables. The two polynomial means agree, precluding forced opposite decisions with a fixed tie convention. This argument alone does not cover adaptive noninvariant thresholds.

## Recovering the multiset

Start with all rows, accessing counts of rows meeting conjunctions of bit literals. Such a count has degree at most the number of literals, since a negative literal is $1-x_j$. In the current nonempty group determine the count of each bit. If all are constant the group is one known pattern of known multiplicity. Otherwise restrict to the smaller nonempty side of any splitting bit, at least halving the size. Repeat. At most $\lfloor\log_2 d\rfloor$ restrictions are needed and one more literal suffices for the next count. Remove the discovered pattern with all its copies. Its contribution to any future query can be subtracted publicly. Restart on the remaining rows. This costs $O(qd\log(2d))$ count queries. We allow free computation between queries and do not charge evaluating such counts as unit-time arithmetic.

This last degree is necessary for arbitrary Boolean row multisets when $q$ is large enough. At $d=2^s$ take all length-$(s+1)$ even-parity words once, or all the odd-parity words once. Every count through degree $s$ agrees. For $d=2$ these are $\{00,11\}$ and $\{01,10\}$. These are examples about multisets, with no claim of realization as forced flag replies. When labels matter, even disjoint [quadratic terms](bank.md#two-layouts-and-the-observable-comparison) may already expose a row permutation.
