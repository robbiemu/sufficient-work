# What exact orthogonality buys in the adaptive raw-table problem

This [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) argument uses the [fourth-moment calculation](majority.md) and gives its proof below. It tests the transcript of a fully adaptive algorithm with unlimited computation. The conclusion concerns a restricted way of certifying the answer.

Write d=2^k, λ=√(2 log(4d)), and let g be the least power of two ≥64λ². Assume d≥128g. Take one dense bank vector x=(1,…,1), and answer every probe with A[t,y]=(−1)^(t·y), t,y in the binary vector space of size d. Even its first row and column may be promised all positive. Let q count all queried signs including setup. Repeated probes can be counted. Suppose

    q ≤ d^(3/2)/(1024√g).

For every proposed mask s satisfying ‖As‖∞≤λ√d, there is a **sign table** C agreeing with every probe and both anchors, with ‖Cs‖∞>λ√d. Moreover C differs in at most P=128gq/d cells from an actual, dephased sign Hadamard B. With δ=2√(P/d), both normalized Gram defects CCᵀ/d−I and CᵀC/d−I have Frobenius norm ≤2δ+δ². Every individual entry has magnitude ≤2P/d.

Thus if q=dL, these tolerances can be as small as O(√(L log d/d)) in Frobenius norm and O(L log d/d) entrywise. A selector which must handle all sign tables satisfying just these relaxed tests, or whose final justification of the mask uses only the transcript and these tests, fails. Exact orthogonality may exclude C. If there are no repairs, C=B itself works. This does not lower bound unrestricted H1 selection. The case s already fails at A needs no construction.

## Choosing the changing rows

Choose a uniform subgroup V of g row labels, and an independent uniform target t. Put R=t+V and a=d/g. For each of the g column cosets D of V^⊥ set

    X_D=Σ_(y∈D) s_y A[t,y],      S=Σ_D |X_D|.

When D is also uniform, E X_D²=a by character cancellation in t. In the fourth moment only quadruples adding to zero survive. Those with repeated points contribute 3a²−2a. Any three distinct binary points are affinely independent, so an ordered, distinct zero-sum quadruple lies within D with probability a(a−1)(a−2)/(d(d−1)(d−2))≤(a/d)³. Its fourth point is determined by the first three. The global signed sum over distinct zero-sum quadruples equals d^(−1)Σ_u (As)_u⁴−(3d²−2d) ≤ λ² d², by the assumed bound and Σ_u(As)_u²=d². Consequently

    E X_D⁴ ≤ a²(3+λ²/g),   E S ≥ √(gd)/√(3+λ²/g),   E S² ≤ gd.

The lower bound follows from Hölder applied to the first, second and fourth moments. The upper bound uses S²≤gΣ_D X_D².

The expected number of probes in R equals gq/d. Discard choices with more than P probes there or with 0∈R. Their total probability is at most 1/128+g/d≤1/64. When q=0 there is no probe event. Cauchy bounds their contribution to E S by √(gd)/8. Some remaining choice has S≥(1/√(3+1/64)−1/8)√(gd) > 0.44√(gd).

## Exact switch and repair

Negate every cell on R times a coset D with X_D<0. If this includes column zero, complement the list of cosets. This last operation merely reverses all rows in R. The resulting table B has |(Bs)_t|=S, and both anchors are positive. For two rows separated by the boundary of R their difference is outside V, so the product character sums to zero over each switched coset. The other row pairs keep their products. This proves BBᵀ=dI.

Restore A at every probed cell of B, obtaining C. At most P signs change and

    |(Cs)_t| ≥ S−2P > (0.44−1/4)√(gd) > λ√d.

Indeed 2P≤√(gd)/4 and λ≤√g/8. For E=(C−B)/√d we have ‖E‖_F≤δ. Expanding the Gram product around the orthogonal matrix B/√d gives the stated Frobenius estimates. Off-diagonal inner products change by at most 2 per changed cell in the pair, and diagonals stay fixed.

## A separate obstruction for exact row-by-row tests

Suppose for each target t a proof chooses a panel J(t) of h or fewer other rows, even after seeing the entire adaptive transcript and s. It tries to guarantee the peak at that target for **all actual sign Hadamards** matching every entry in J(t), all probes in t, and both anchors. Choose the panel before constructing the switching set R. The comparison may additionally insist on the exact values everywhere on each row outside R. This is a separate certificate class. It can use whole panel rows but omits other probes on the remaining rows of R.

Take any power of two g≥64λ² with g≤d/256. If h≤d/(256g) and q≤dg/2^22, such a certificate fails. Use the same construction, discarding t with more than g/2^14 probes, and R meeting {0}∪J(t). The first event has probability ≤1/256. For fixed t, each other row belongs to R with probability (g−1)/(d−1)≤g/d, giving total discarded probability ≤3/256. Here the 0∈R event averages over t. Hence some remaining choice still has S>0.44√(gd). Also E Σ_D X_D²=d. To control the cosets touched at t, discard choices with Σ_D X_D²>256d as well. The total discarded probability remains at most 1/64. We now retain the positive anchor coset and every coset with a probe at t. There are at most 1+g/2^14 such cosets. For the others choose either all the original switch decisions or their complements to make the free contribution align with the retained one. The loss from S is bounded by the sum of absolute retained contributions.

For g≥2^14 that sum is at most √((2g/2^14)·256d)<0.18√(gd) by Cauchy. This gives the strict violation while keeping B itself Hadamard, every probe in t, both anchors, and all rows outside R including J(t). For g<2^14 there are no probes at t, so the original complement trick keeps the anchor with no loss. In particular taking g of order √d rules out this method with h of order √d and q of order d^(3/2), for sufficiently small absolute constants. Coupling evidence from many shallowly probed rows lies outside this test.

## Finite check

Run `python3 -B check_robust.py`. The illustrative order 256 lies below the large-order sufficiency assumptions. Put g=64, t=64, and s_y=(−1)^(y₀y₁+y₂y₃+y₄y₅+y₆y₇). Use diagonal probes and switch rows 64 through 127 on the column cosets where the low six bits give negative bent sign. Restoring the 28 changed diagonal probes preserves the target peak 128. The baseline peak is 16, with threshold √(512 log 1024) between 59 and 60. Direct integer checks give maximum off-diagonal inner product 4 and squared Frobenius Gram error 57024 in each direction. This verifies the switch and repair on one pattern, with no assertion about the existence of another exact Hadamard matching that pattern.
