# Counting and learning Hadamard completions through cofactors

This proof for [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) is independent of the [earlier inverse-series argument](inverse.md). All matrices are labelled. A probe reads a single specified sign and all setup access counts. Computation and storage between probes are unrestricted. The discussion of missing cells assumes the entries outside them are given. For a raw table with no given entries, take all cells to be missing. The selection guarantee then requires no auxiliary information about the input table.

## Bounds

Let E be any set of Kd cells in a d by d sign table. Let A be any sign table, and 0 < r ≤ K. The number of sign Hadamards B agreeing with A outside E and differing from A in at most rd cells is

    exp(O(r² log²(2K/r))).                                               (1)

In particular, the number of completions of any pattern of Kd missing cells is at most exp(O(K²)), independent of d. Any specified family of N ≥ 2 completions has a deterministic adaptive identification tree using

    O(K sqrt(log N) log(2 + K/sqrt(log N))) = O(K²)                       (2)

scalar probes in the worst case. Taking E to be all d² cells gives (1) with K=d as an improvement to [the sampled-cross encoding](local.md). For a family inside one rd-ball in this raw representation, (2) gives O(d r log²(2d/r)) probes. In particular, any proposed obstruction confined to a single known arbitrary pattern of O(d^(3/2) polylog d) missing cells permits identification in d polylog d probes.

Conditionally on the global bound log N = O(d²/log d) from [Blackthorn, Theorem 3.1](https://hexagonmath.org/pdf/2612.00850v1), (2) yields a deterministic adaptive query bound for **any** supplied sign Hadamard of

    O(d² log log d / sqrt(log d)) = o(d²).                                (3)

This last corollary relies on the cited 2026 preprint. The local and decision-tree arguments are self-contained. Identifying the table suffices for mask selection by exhaustive search. For every order, independent uniform signs violate a specified output inequality of a fixed nonzero row with probability at most 2 exp(−log(4md))=1/(2md) by the usual cosh moment bound. A union bound over md cells proves existence. See also [Sao et al., Theorem 7.1](https://arxiv.org/html/2609.05641v1#S7) at power-of-two widths. No implication from an identification lower bound to a selection lower bound is used. Neither the number of probes in (3) nor the uncharged computation meets the near-linear time criterion of H1.

## A noisy sign predictor

Fix the unknown B for the following probability calculation. Put D=(A−B)/2. Its nonzero entries have absolute value one. With C₀=2^16, choose each cell in E independently with probability p=min(1,C₀ r/d). At a sampled cell read B and set Dhat_ij=D_ij/p. Elsewhere set Dhat_ij=0. Form C=A−2 Dhat. Predict entry (i,j) by the sign of

    det(C) cof_ij(C),

where cof_ij is the signed cofactor, and ties predict +1. Outside E use A itself. This uses only the samples. The prediction error at each specified cell is at most 1/64.

To prove it set Q=2(Dhat−D)/d. Its entries are independent and centered. When p<1,

    V = Σ_ij E Q_ij² ≤ 4rd/(p d²) ≤ 4/C₀.

For p=1 we have V=0. Use C=B−d Q and BBᵀ=dI to obtain the polynomial identity

    F(Q) = det(I−Qᵀ B) = det(C)/det(B).
    −∂F/∂Q_ij = d cof_ij(C)/det(B).

The identity holds for formal variables Q, including singular C. Its constant terms for F and for the indicated negative derivative are respectively 1 and B_ij.

The polynomial F is multilinear in the individual cells of Q. Indeed, the expansion of det(I−Qᵀ B) by principal minors, followed by Cauchy–Binet, has the terms

    (−1)^s det(Q[I,J]) det(B[I,J]),   |I|=|J|=s.

Each monomial in the Q cells of degree s uniquely specifies its sets of rows and columns and the matching between them. Its coefficient is a signed s by s minor of B. In the derivative, a monomial of degree s instead has a signed (s+1) by (s+1) minor as coefficient, or zero. By the row-norm determinant inequality the squared coefficients are bounded by (s+1)^(s+1) for either polynomial, at every positive degree.

Distinct squarefree monomials are orthogonal in expectation since some independent centered variable occurs only once in their product. Hence the means are precisely the stated constant terms. For each polynomial the variance is at most

    Σ_(s≥1) (s+1)^(s+1) V^s / s! ≤ Σ_(s≥1) (s+1) e^(s+1) V^s ≤ 36 V.

Here the elementary symmetric sum of degree s in the cell variances is at most V^s/s!, and s! ≥ (s/e)^s. The last estimate uses e < 3 and Σ_(s≥1)(s+1)x^s ≤ 4x for 0 ≤ x ≤ 1/4. If both polynomials are within absolute error strictly less than one of their means, the sign of their product is B_ij. This sign agrees with the predictor since d/det(B)² is positive. Chebyshev and a union bound give error probability at most 72 V ≤ 1/64. The determinant sign of B is never needed by the predictor.

## Counting with sparse replies

For distinct sign Hadamards B and B', the minimum distance is at least d. Indeed, U=(B−B')/2 satisfies U=−B Uᵀ B'/d. A nonzero entry has magnitude one, at most |supp U|/d. See also [Crnković, Egan and Švob, Theorem 6.1 and references](https://arxiv.org/html/2511.07020v2#S6). Thus balls of radius rd for r<1/2 contain at most one Hadamard, even around arbitrary sign tables.

For r≥1/2 repeat the predictor independently T times, where T is the smallest odd integer at least 2+log₂(2K/r). Majority vote at each cell has error probability at most

    2^T (1/64)^(T/2) = 4^(−T) ≤ r/(64 K).

Let A' be the predicted table. For each fixed B the expected distance of A' from B is at most rd/64. The expected number of sampled slots, counting repeated probes, is at most C₀ K r T. The expected number of replies differing from A is at most C₀ r² T. Consequently the simultaneous events

    dist(A',B) ≤ rd/2,
    number of slots ≤ 8 C₀ K r T,
    number of replies differing from A ≤ 8 C₀ r² T

have probability at least 1−1/32−1/8−1/8 > 1/2 by Markov's inequality. Take the mean over all candidates in the ball and fix a common set of sample locations for which at least half the candidates have all three properties. If there are no candidates the assertion is immediate.

For these candidates the sample locations are now fixed. Only the sparse replies must be counted, by listing which positions differ from A. Their number is at most

    exp(O(r² T log(2K/r))) = exp(O(r² log²(2K/r))).

For example take a binary string of length floor(8 C₀ K r T), padding unused slots by zero. For weight at most b=floor(8 C₀ r² T), the count is at most (e times the length divided by b)^b by the binomial expansion. Here b≥1 and the length divided by b is O(K/r).

For each such reply string the predictor gives one A' with unchanged entries outside E. Good candidates with this string belong to a ball of half the original radius about A'. Thus for the worst count M(r) over sign centers with fixed E,

    M(r) ≤ 2 exp(O(r² log²(2K/r))) M(r/2).

The extra factor two counts via the good half at every stage. If necessary cap M below by one. Iteration down to r<1/2 proves (1), since the logarithmic costs are bounded by a constant times

    Σ_(a≥0) (r/2^a)² (log(2K/r)+a)² = O(r² log²(2K/r)).

These random samples establish a count. They need not distinguish all completions simultaneously.

## The adaptive tree

At any node with n≥2 candidates put x=log n. Let u be the largest minority probability in a cell under the uniform distribution on those candidates. The cellwise majority table has expected distance at most u Kd from a candidate, so at least half the candidates lie within radius 2u Kd of it. Also uK≥1/4 since the expected distance between two independent uniform candidates is at least d/2 and at most 2u Kd. Using (1) with r=2u K gives

    x ≤ O((K u)² log²(1/u)).

The additive log 2 is absorbed because uK≥1/4 and u≤1/2. Query a cell attaining u. Whichever sign is received, x drops by at least −log(1−u)≥u. To invert the displayed bound set z=sqrt(x)/K. We have z≤C u log(1/u)≤C' sqrt(u), so log(1/u)≤O(log(2+1/z)), whence

    u ≥ Ω(z/log(2+1/z)).

While x is within [y/2,y], there are therefore at most O(K sqrt(y) log(2+K/sqrt(y))) queries. Sum this for y=(log N)/2^a over a≥0. The square root decreases geometrically while the logarithm increases at most linearly in a, proving (2). Equation (1) at r=K gives log N=O(K²), and t log(2+K/t) increases for t>0, proving the asserted simplification and the substitutions in (3). Exhaustive enumeration builds the tree without probing the unknown input.

## Check and boundary

For order 4 let A be the Sylvester matrix and B its first-row negation. Suppose exactly the first row is missing, so K=1. There are two completions because that row must span the orthogonal complement of all the others. One query suffices. For an illustration of the need to control sampling error, use p=1/4 in the predictor outside its stated high-accuracy regime, and suppose only the first cell of that row is sampled. Then C=A−8e₁e₁ᵀ and 4 C^{-ᵀ}=A−2 A[:,1] A[1,:]. At row 2, column 1 the prediction would be wrong if applied outside E. To see a failure inside E, suppose no cell is sampled. Then C=A and all four missing signs are wrong. With the prescribed probability p=1 at this order the prediction is exact.

For a proposed difficult family the cheapest test is to count the cells on which any two possible inputs can differ. If only O(d^(3/2) polylog d) of them vary, the missing-set bound gives a near-linear adaptive probe tree regardless of how many alternatives the family contains. The tree bound charges no computational cost to recognizing such a class. In the unrestricted setting, all d² cells may vary. A linear-in-r local entropy bound up to polylogarithms would imply a near-linear adaptive query upper bound by the same argument, but taking r=K=d would already imply exp(O(d polylog d)) for the global count. Conversely any super-polylogarithmic factor over d in an unrestricted adaptive probe lower bound would force a family violating such a uniform linear local entropy bound. The counting question and the arithmetic selection question remain open.
