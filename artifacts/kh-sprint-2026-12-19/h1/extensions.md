# Two consequences and a lower example for the cofactor count

These results use the [cofactor count](cofactors.md). Use its notation with Kd available cells and N ≥ 2 Hadamards agreeing everywhere else. Its conclusion is

    log |{B : dist(A,B) ≤ rd}| ≤ C r² log²(2K/r),   0 < r ≤ K.

The count is of members of the given family, A any sign table agreeing off E.

## Randomly observed entries

For each fixed unknown B and 0<δ<1, independently sampling

    O(K sqrt(log N) log(2+K/sqrt(log N)) + K log(2/δ))

uniform cells of E with replacement suffices for uniqueness in this family with probability at least 1−δ. In particular, using [Blackthorn, Theorem 3.1](https://hexagonmath.org/pdf/2612.00850v1) for all order-d sign Hadamards, sampling O(d² log log d / sqrt(log d)) cells uniformly gives uniqueness for each fixed B with failure probability at most d^(−10), for sufficiently large d.

To see this, put x=log N and use a dyadic shell (rd/2,rd] with r=K/2^i, i≥0 and r≥1. These cover every distinct competitor by the minimum distance d. With Q probes the failure probability in this shell is at most

    exp(min(x,C r² log²(2K/r)) − Qr/(2K)).

For L=log(2+K/sqrt(x)), uniformly in r,

    min(x/r, C r log²(2K/r)) ≤ O(sqrt(x) L).

Indeed, if r≥sqrt(x)/L use the first term. Otherwise set u=rL/sqrt(x)∈(0,1) and bound the second by O(sqrt(x) u(L+log(1/u))²/L) using log(2K L/sqrt(x)) ≤ O(L). The claim follows from boundedness of u log²(1/u). Thus the first part of Q can pay the whole shell entropy with an absolute constant. An additional 4K log(2/δ) probes leaves failure probability at most (δ/2)^(2r) per shell. The surviving r form a geometric sequence beginning between one and two in increasing order. The sum is at most δ.

The quantifier on B matters. A single fixed sample pattern need not distinguish all Hadamards. Even erasing one full row creates a two-way sign ambiguity for every B. For related algorithmic reconstruction after random deletions see [Kline, Geometric search for Hadamard matrices](https://doi.org/10.1016/j.tcs.2019.01.025). The present uniqueness bound allows unrestricted search.

## A necessary entropy witness for an adaptive lower bound

Suppose every deterministic mask selector requires more than Q scalar probes in the worst case on this family and a fixed bank, allowing unrestricted computation. Apply the adaptive tree in cofactors.md and stop only for a singleton. Some path therefore needs more than Q probes, since exhaustive sign selection could follow identification. Assign each node on this path to the scale 2^(−j−1) < u ≤ 2^(−j) of its maximum minority probability u. Only O(log(2K)) scales arise by the minimum distance. One scale contains Ω(Q/log(2K)) nodes. At the first such node, the remaining count n satisfies

    log n ≥ Ω(2^(−j) Q/log(2K)),

since each of those queries drops log n by at least 2^(−j−1). At least half of those n candidates lie in one radius 2u Kd ball about the majority sign table. Thus for some 1/2 ≤ r=2u K ≤ K, a single radius rd ball contains M candidates with

    (log M + log 2)/r ≥ Ω(Q/(K log(2K))).

If the center must itself be a sign Hadamard, choose any member of this subfamily and double the radius, capped at Kd. The conclusion holds with an adjusted constant. At K=d any adaptive mask lower bound larger than d times every polylogarithm would consequently require an example where local log count divided by radius in units of d beats every polylogarithm. The reverse implication is unsupported. In particular a family may be easy to sign once some probes locate its varying positions.

## Lower examples

For d≥K both powers of two and every 1 ≤ r ≤ K there is one fixed set E of Kd cells and one sign Hadamard center A such that at least

    exp(Ω(r log²(2K)))

distinct completions lie at distance at most rd. The same E,A work at every radius. This leaves a factor of order r between the lower and upper bounds at r≤sqrt(K). For bounds of the form O(r^α log^c(2K)) with fixed exponents, taking r=K forces α≥1 and, for α=1, c≥2.

Here W_t denotes the ordinary order-t Walsh sign table. Take A=W_(d/K) ⊗ W_K and let E be its first block of K rows. Replace those rows, which consist of d/K copies of W_K, by d/K copies of any K-order sign Hadamard B. They remain orthogonal to every other block by the outer Walsh cancellation. Their mutual orthogonality follows from B. A distance at most rK between B and W_K becomes a distance at most rd after repetition.

Let R be the largest power of two at most r, and b=K/R. We give two lower bounds for B.

1. Use the same repeated-row construction inside W_K with the first R rows, allowing any order-R sign Hadamard. This gives log count Ω(R log²(2R)) by the paired-row doubling construction of Stepaniants, see [Blackthorn, §6](https://hexagonmath.org/pdf/2612.00850v1). Briefly, any two order-m sign Hadamards U,V and any permutation π of [m] give an order-2m table with first rows (U_i,V_i) and last rows (U_{π(i)},−V_{π(i)}). Distinct choices are recovered directly. Thus H(2m)≥m! H(m)². Iterating from H(1)=2 and using log(m!)=Ω(m log m) for m≥2 proves the stated rate.
2. Write W_K=W_R ⊗ W_b. For every outer column u independently, replace its inner table W_b by B_u at distance at most b, so the full entry is W_R(i,u) (B_u)_{j,v}. Distinct outer columns remain orthogonal by the outer Walsh factor. The total distance is at most R² b=R K. There are exp(Ω(log²(2b))) choices of each B_u. Indeed, for any linear subspace S of the binary label space of W_b, negate exactly the rectangle S × S^⊥ of size b. Every pair of rows on opposite sides of S has products summing to zero over S^⊥ by character cancellation, so the change is valid. Distinct subspaces give distinct changes. For b=2^h, the graphs of all linear maps from floor(h/2) bits to ceil(h/2) bits already give 2^(floor(h/2) ceil(h/2)) choices. Including the unchanged table covers small b. This proves a log count Ω(R log²(2b)).

Taking the larger bound and using R>r/2 and Rb=K proves the claim. The lower examples count completions. Their sparse description and known block location give no selection lower bound.
