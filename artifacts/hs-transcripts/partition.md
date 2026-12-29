# Independent loose signings on small groups

The [filtered spread test](spread.md) asks for a single sign choice surviving a filter. Here is a way to dispense with its lower test, given a local count bound on just one good filter per table. Unlike [modulating a common sign vector](linear-response.md), one can make **separate choices** on each group, with separate probes and different adaptive histories. The argument uses an elementary random partition bound for all signings at once.

## A partition insensitive to internal signs

Let $T$ be any positive contraction on $k$ coordinates. Color each coordinate independently uniformly with $g$ colors and call the resulting classes $J_b$. Write
$$
 F=\max_{z\in\{\pm1\}^k}
       \Big|\sum_b z_{J_b}^\top T z_{J_b}-\operatorname{tr}T\Big| ,
$$
using zero extension throughout. For $u\ge0$,
$$
          \mathbb EF\le12k/\sqrt g,\qquad
          \Pr[F>\mathbb EF+u]\le e^{-u^2/(128k)}.                    \tag{1}
$$

For the mean, use the triangle inequality and fix one color $J$. It has inclusion probability $p=1/g$ independently at each coordinate. Randomly split the whole ground set in two by independent fair bits. Every ordered off-diagonal pair has probability $1/4$ of going from the first side to the second. Thus the maximum absolute off-diagonal sum on $J$ is bounded by four times the average, over splits, of
$$
              \max_{x\in\{\pm1\}^{I}}\sum_{j\in J'}|(Tx)_j|,
$$
where $I,J'$ are the parts of $J$ on the two sides. Indeed, one can optimize on the two sides independently.

Condition on the split and $I$. The mean contribution without the supremum inside the expectation is at most $p\sqrt{k|I|}$ uniformly in $x$, by contraction. The expected supremum of the centered sums is at most
$$
  2\mathbb E\max_x\sum_{j\in J'}\varepsilon_j|(Tx)_j|
   \le 2\mathbb E\max_x\sum_{j\in J'}\varepsilon_j(Tx)_j
   \le 2\sqrt p\,|I| .
$$
Here the $\varepsilon_j$ are independent fair signs. For the first step subtract an independent copy of the subset indicators, independently swap each pair and use the triangle inequality for suprema. For the next, condition on all but one sign. Twice the conditional expectation has the form
$\max_{x,y}(b_x+b_y+|t_x|-|t_y|)$.
Bound the last difference by $|t_x-t_y|$ and exchange $x,y$ if necessary to obtain the expression for the linear coordinate. Repeat for all signs. The last step optimizes each $x_i$ separately and uses the second moment $\sum_j p T_{ij}^2\le p$ over the second side. Averaging over $I$ costs at most $3p^{3/2}k$ before the factor four. Sum over the colors.

For concentration fix a maximizing $z$ at the realized coloring. Let $U=T-\operatorname{diag}T$, of operator norm at most one since both subtracted operators lie between zero and identity. Let $D_i$ be the largest drop in $F$ from recoloring just position $i$, allowing its old color too. With $b(i)$ its old color, testing that same $z$ gives
$$
 D_i\le 2|(Uz_{J_{b(i)}})_i|+2\max_c |(Uz_{J_c})_i|,
 \qquad \sum_i D_i^2\le16\sum_c\|Uz_{J_c}\|^2\le16k .
$$
For completeness take $\operatorname{Ent}(Y)=\mathbb E[Y\ln Y]-\mathbb EY\ln\mathbb EY$. Entropy on a product is at most the sum of the expected one-coordinate entropies. This follows by the conditioning identity and convexity of the entropy functional on positive arrays, whose Hessian is nonnegative by Cauchy–Schwarz. On one coordinate, for $Y=e^{tF}$ and $t>0$, Jensen bounds entropy by $\operatorname{Cov}(Y,tF)$. Write this covariance as half the expected product of differences between two independent copies on the coordinate. By symmetry take only the ordered part with $F>F'$, removing the half. The result is bounded by $t^2\mathbb E[Y D_i^2]$ since $1-e^{-x}\le x$. Consequently $\operatorname{Ent}(Y)\le16kt^2\mathbb EY$. Integrating the bound on the derivative of $t^{-1}\ln\mathbb E e^{tF}$ and applying the exponential tail bound proves (1), even with denominator $64k$.

It follows for $0<\alpha<1$ that with
$g=\lceil(96/\alpha)^2\rceil$ colors and
$h=\lceil10^4(E+1)/(\alpha^2 k)\rceil$ independent partitions, there is a choice such that
$$
        \text{for each of at most }e^E\text{ specified }T
             \text{ some partition has }F\le\alpha k/2 .             \tag{2}
$$
Use the failure exponent in (1) for each partition and a union bound. In fact apply the same argument at target $\alpha k/4$ using these constants. Thus one can also cover in operator norm to radius $\alpha/8$ by positive contractions, since the sum and the trace each change by at most $\alpha k/8$.

## The signing consequence

Use $B=100 L_*^2$ and $\delta$ from [the spread test](spread.md#the-task). At larger polylogarithmic factors increase $B$ first and set $\delta$ accordingly. For one request at one state, use either the ordinary or capped version. For each compatible table choose one filter $P$ with
$$
         \operatorname{tr}P^2\ge
          \begin{cases} k/5 &(+),\\ \delta k/10 &(-).
          \end{cases}                                                \tag{3}
$$
Such a choice always exists by the trace dichotomy. Suppose the selected matrices $T=P^2$ have log covering number $E=\widetilde O(k)$ at operator radius $\alpha/8$ with $\alpha=\delta/10$. No count on the individual row tests is needed. In probes, find partitions by (2) using unrestricted computation and the known family. One can use a finite feasibility search for covers, or simply test all partition lists on the actual finite collection of candidate matrices and both choices, allowing success by either qualifying filter per candidate.

Here is the remaining primitive. For **one** requested filter, one coordinate subset $J$, and the full system defining the filter, find signs on $J$, extended by zero to $z$, such that
$$
         |a^\top Pz|\le b\,\|(Pa)_J\|_2,\qquad b=4L_* ,              \tag{4}
$$
for each coordinate vector and each row test $a_{ip}$. Report $Pz$ to Euclidean error $d^{-8}$ or account for evaluating it. The restricted norm in (4) is a mathematical requirement. It need not be returned or known. This is a loose linear request even for the heavy rows. Fair signs on $J$ give it on a known table. A solver may instead guarantee (4) with any right sides whose squared sum over groups is bounded by $b^2$ times the full squared norm $\|Pa\|^2$ for each test. In particular one can replace $\|Pa\|$ by $\|a\|$ for nonheavy tests in that last bound. Only the sum of squares matters.

Apply this request separately for each group, for each proposed partition and for both filters. Each trial uses one common requested filter on all its groups. In the special case that only one filter is defined by a solver's promise, it suffices to know that this filter has (3) and the stated count. Each trial now has a choice $z_c$ on each group, with zero extension. For at least one trial the exact responses $v_c=Pz_c$ satisfy
$$
   \sum_c\|v_c\|^2\ge \operatorname{tr}P^2-\alpha k/2
          \ge\begin{cases} k/10 &(+),\\ \delta k/20 &(-).\end{cases}  \tag{5}
$$
Indeed (2) applies to **all** ways of choosing the internal signs. It makes no difference whether these choices are correlated or use previous answers. The count is taken before the first of these choices.

Choose signs $t_c$ on the groups. With $v=\sum_c t_c v_c$ the mean squared norm over these signs is exactly the sum in (5). For each row and coordinate test the signed sum has coefficient norm at most $b$ times $\|a\|$, and at most $b\sqrt{3/\Gamma}$ on a capped row, by [the heavy-row estimate](spread.md#why-spread-is-available). Use conditional expectations to obtain a norm square within $o(\delta k)$ from below of its mean while meeting all upper tests of (1) in the spread test. Explicitly, use the measured response vectors in the squared norm. Subtract the penalty
$$
        4k\sum_{a,\sigma=\pm1}
          \exp\left(t_0\left(\sigma \sum_c t_c r_{ac}-t_0\right)\right),
                      \qquad t_0=3L_* ,
$$
where the sum runs over the tests and both signs and $r_a$ is the measured vector of group projections divided by its measured Euclidean norm. Omit zero vectors. The expected penalty is at most $8k(k+nd)e^{-t_0^2/2}$ by the sign moment bound. Conditional expectations of the squared norm and exponential terms are explicit sums, products and hyperbolic cosines. Fixing signs one by one without decreasing the conditional score yields a measured squared norm at least the measured mean less this expected penalty. For a good trial any failed normalized bound would pay at least $4k$, impossible since all exact signed responses have squared norm at most $k$ by contraction and disjoint supports.

For the measurements normalize nonzero row tests to norm one before using products. Rounding arguments of raw products to denominator $d^{20}$ costs at most $d^{-19}$ per output. The $\ell_2$ errors per response and per normalized test vector of group projections are then at most $d^{-8}$ and $O(\sqrt g\,d^{-8})$, respectively. Thus even if the measured norm of a projection vector is zero the true signed sum is bounded by $t_0$ times its true coefficient norm plus $o(d^{-6})$ in normalized units. The same error applies in absolute units on heavy rows since $\|a\|\le1$. Hence $t_0 b\le B/2$ gives ample slack in every upper test. All computed sums of $g$ responses have Euclidean error below $d^{-6}$ and the squared norm errors are $o(\delta k)$. So (5) suffices for the lower test too.

Output the trial list with signs $\sum_c t_c z_c$ and the respective responses. By [the list argument](spread.md#from-one-response-to-the-sharp-peak), one good trial suffices. The probes for products are available if separately assumed or if (4) is available universally on unrestricted tables and requests including zero weights, full $J$, plus filter. In the latter case (4) on a prescribed half-indicator gives the [loose signing implication](list.md) by cancellation of a common positive scalar. With $\widetilde O(nd)$ probes per primitive request, including all reports, (2)–(5) cost $\widetilde O(nd)$ probes. The conclusion is deterministic $\widetilde O(md)$ probes for the original sharp HS task if the assumptions hold on the requested sets at each step. With the partitions supplied or generated at that cost, and the primitives and products available in charged time, the construction also fits the charged model. A common upper bound $b$ larger than $4L_*$ works after taking $B\ge10L_* b$.

## Example and limitation

On a rank-one coordinate pair with unit vector $(1,1)/\sqrt2$, the corresponding projection kills the signs $(1,-1)$. If the two positions are in different groups, each group contributes $1/2$ to the sum in (5), whatever signs are returned. Aligning the two signs, flipping the second if needed, then preserves both positions. On disjoint copies of this example a random partition rarely leaves many pairs in one group. The proof extends that observation to arbitrary positive contractions, including those with no visible group structure.

An extreme limitation is that a fixed partition with few groups always admits a projection of rank at least $k-g$ annihilating the all-ones vector on each group. This does not show that such a projection occurs in the walk. It shows why large trace alone gives no uniform partition guarantee. The open work is to obtain helpful partitions with charged observations and solve (4) without materializing its coefficient table.

## A version with only public bounds

There is a further simplification. For each group require just
$$
        \|Pz\|_\infty\le b,\quad |a_{ip}^\top Pz|\le b\|f_i\|,
        \quad |a_{ip}^\top Pz|\le b\sqrt{3/\Gamma}
                         \quad\text{on capped rows}.                 \tag{6}
$$
These use only public bounds, with **no** normalization by the group size or unknown coefficients. The following changes to the parameters suffice. One can then skip the combination by signs, trying each group separately. The argument also gives a reason for the two filters.

Use $B=10^5 b$, $\delta$ as in the spread proof at this $B$, and the larger cap $\Gamma=100 B^2/\delta^{20}$ in the capped version. Take (2) with $\alpha=1/10$ for plus and $\alpha=\delta/10$ for minus, using two partition lists on the respective good filters. The smaller net radius works for both. For a qualifying trial some group has squared response norm at least $k/(10g_+)$ for plus or $\delta k/(20g_-)$ for minus, by (5). Here
$$
           g_+\le 10^6,\qquad g_-\le 10^6/\delta^2 .
$$
Multiply the one group response by $\sqrt{g_\pm}$ before using it. In the plus case this brings the lower bound above $k/16$ and keeps the linear bounds within $B$. In the minus case the mass exceeds $\delta k/64$, and the upper bounds are within $B/\delta$. In both cases the bound on the restored rows is at most $\delta^8$ for sufficiently large widths. Errors of $d^{-8}$ remain below $d^{-6}$.

In (2) of the [spread proof](spread.md#from-one-response-to-the-sharp-peak), the term $\delta^4$ becomes $\delta^{16}$. The small spectral leakage $d^{-38}$ can be enlarged to $d^{-35}$ to allow for the scaling. The $\delta$ allowance in the plus case becomes $g_+\delta$, which would be too much with the old constants. **For this public version take $\delta$ smaller by a further factor $10^7$ throughout**, including the filters and the partition parameters. The count or covering hypothesis here concerns the filters at these modified parameters. The original count need not imply it. Then in (3) of that proof use $512g_+\delta$ and $2048\delta^{15}$. Use the same coordinate thresholds and scales, taking $M_0=64B/\delta$ for common upper bounds and using the tighter $64B$ in plus trials. The plus count is unchanged and the minus count loses a factor $\delta^2$ in the fraction served. Thus use $R=\lceil10^5 B^2 L_*/\delta^3\rceil$ and recompute $\zeta$ with these bounds. The total excess in that proof is at most
$$
   512g_+\delta\lceil256 B^2 L_*\rceil + 2048 R\delta^{15}
          < \epsilon/2 .
$$
This uses the smaller $\delta$ and $g_+\le10^6$. The projections, estimates and heavy list still cost polylogarithmic factors. Test each group proposal by products, using the served counts, peak bounds and the two modified excess tolerances. The original proof of the bound from a norm lower bound only uses the coordinate upper bounds of the corresponding trial. There is no need to validate group membership in a spectral subspace. At zero weights and full $J$, the plus filter still gives ordinary loose signing, so the same unrestricted product implication in probes applies.

This version leaves the filter geometry in the **action** on a proposed sign word. Every upper threshold used to select that word is public. On the bounded bank class at the end of [the filter evaluation](spread.md#explicit-filters-and-their-cost), the larger cap is still polylogarithmic and one can check (6) with a tolerance by bounded products.

## A count-free source of partitions

Here is another case where the partitions themselves are inexpensive. Suppose just one qualifying $T$ per table as in (3) satisfies
$$
                        \sum_{i\ne j}|T_{ij}|\le K k
$$
with known polylogarithmic $K\ge1$. There is no count or location bound. For each of the first $\lceil4K\log_2(2k)/\alpha\rceil$ primes, take the residue classes of the coordinate indices modulo that prime. A nonzero difference smaller than $k$ is divisible by at most $\log_2(2k)$ distinct primes. Hence the mean, over the partitions, of the total absolute off-diagonal mass left inside groups is at most $\alpha k/4$. This bounds the corresponding mean of $F$ for **every** qualifying matrix. Use (4) and combination of signs. All primes, numbers of groups and list lengths are polylogarithmic by the elementary prime-counting bound, and trial division suffices within that budget. The construction takes $\widetilde O(k)$ time. No bound on $g$ is needed in the combined version beyond a polylogarithmic upper bound on the total number of groups. The public-bound variant's specific $g_+$ and $g_-$ do not follow here.
