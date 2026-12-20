# Linear local entropy at polylogarithmic binary rank

For the [H1 criterion](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), this proof uses no rank disperser and allows any order of real sign Hadamard. For labels given as raw sign entries, the result concerns the number of probes. It allows exhaustive computation.

## Claim

Let A be any fixed d by d sign Hadamard. For a second sign Hadamard B let E indicate the cells where they differ. Let t be an upper bound on the rank of E over the binary field and K be an upper bound on the number of differences divided by d. At K,t at least one,

    log #{B} = O(t² K log²(2d)).                                    (1)

All matrices are labelled. No assumption on the binary rank of A is needed. In particular the family of all raw sign Hadamards of dephased binary rank at most h admits deterministic adaptive identification with

    O((h+1)² d log²(2d))

individual sign probes. This is near-linear for any polylogarithmic h, including h much larger than log d. All access to the supplied table counts. The decision tree can require extensive computation between probes. There is also a nonadaptive list distinguishing one fixed A from every alternative of difference rank at most t with O(t² d log²(2d)) probes, independent of the distance. Its existence proof uses no upper bound on the rank of A itself. It does not give efficient generation.

Compare the general O(K² log²(2d/K)) local logarithmic count in [the cofactor argument](cofactors.md), and the linear-in-radius criterion in [the adaptive tree](local_tree.md). Here K can grow up to d and the dependence on the rank is polynomial. This addresses the information cost for another large class. The unrestricted H1 criterion requires time including setup. The estimates do not supply it even on this class.

## A weighted estimate for all the lines

Write Δ=(A−B)/2, w_p for the support size of its row p and v_j for the support size of its column j. The nonzero entries of Δ are signs. For a nonempty column j let u_j be the smallest positive w_p among rows p meeting j in the support. Omit the empty columns. A width-sorted greedy basis of rows of E gives

    Σ_j 1/u_j ≤ t.                                                   (2)

Indeed, process rows in order of nondecreasing width. Every row exposing a new column is independent of all earlier rows, since all earlier rows vanish there. A row of width w exposes at most w columns, each contributing 1/w. In particular the union U(s) of the supports of rows of width at most s has size at most t s.

We claim that for every sign vector z, with c=Δz,

    Σ_{p:w_p>0} c_p²/w_p ≤ d Σ_j 1/u_j ≤ d t.                       (3)

The operator norm of Δ is at most √d by the triangle inequality. On rows of width at most s the product Δz agrees with that computed after restricting z to U(s). Thus the sum of their c_p² is at most d |U(s)|. Integrate against ds/s² for positive s to obtain (3). All sums are finite and the integrands vanish below one. Equivalently one may telescope the differences of reciprocal widths.

For any row i expand Δ[i,:] in the orthogonal rows of A. Its coefficients are

    a_p = Δ[i,:] · A[p,:]/d = −B[i,:] · Δ[p,:]/d.

This identity follows by expanding Δ Aᵀ = −B Δᵀ. Apply (3) with z=B[i,:]ᵀ and use Cauchy–Schwarz to get

    Σ_p |a_p| ≤ (Σ_p w_p)^{1/2} (d t)^{1/2}/d ≤ √(K t).             (4)

The identical estimate holds for each column in the column basis of A. Only the proof uses B in (3). The basis in which the decoder interprets the coefficients is always known.

## Encoding and probing

Take L=⌈√(K t)⌉. Every such row can be written as the expectation of L times a signed row of A, allowing also zero. Select row p with sign sign(a_p) with probability |a_p|/L and use zero for the remaining mass. The empirical mean of n=⌈32 L² ln(4d)⌉ independent draws agrees with Δ[i,:] after rounding to the nearest integer with positive probability. Indeed at one coordinate Hoeffding bounds failure at tolerance 1/2 by 2 exp(−n/(8 L²)), and a union bound suffices. Hence some word of length n on 2d+1 letters encodes this entire row, and likewise for columns. No independence between different encoded words is required.

Choose a nonsingular minor E[I,J] of the full binary rank r≤t. Record the index lists and encode Δ[I,:] and Δ[:,J] by those words. Reduce the decoded integers modulo two. The rank factorization

    E = E[:,J] E[I,J]^{-1} E[I,:]

recovers the whole difference and hence B. Rank zero uses empty lists. The words and indices together cost O(t² K log²(2d)) bits. This proves (1). If K<1 every B is equal to A, since Δ=−B Δᵀ A/d and a nonzero entry would require at least d changes.

For dephased rank h the binary rank of the difference of two raw matrices is at most 2h+2. Each dephasing correction is a sum of a row-dependent and a column-dependent bit, and their combined difference is still of that form. Thus (1) applies at every center in the family, all radii, with t=2h+2. In the notation of [the tree](local_tree.md), D=d² and fractional radius p=K/d. Its linear local entropy parameter can be taken to be C(h+1)² d log²(2d) for some absolute C. The decision tree there gives the stated deterministic adaptive probe bound.

There is a short alternative argument losing one logarithm. Among N≥2 surviving candidates take p to be the largest minority fraction of any cell. Two independent uniform candidates have expected distance at most 2 p d². Some center in the family therefore has at least N/2 candidates in its ball of radius 4 p d². Also p d≥1/4 by the minimum distance and the probability of a distinct pair. By (1), log N ≤ C t² p d log²(2d), absorbing log 2. A query where p is attained reduces log N by at least p, so O(t² d log³(2d)) queries suffice. This argument also covers any finite family with a bound on the binary rank of all pairwise differences.

For distinguishing a single fixed A, put the alternatives in shells 2^j d ≤ distance < 2^{j+1} d for j=0,...,⌊log₂ d⌋. In shell j, n independent uniform probes miss a given alternative with probability at most exp(−n 2^j/d). Using (1) with K=2^{j+1}, the sum over shells and over alternatives is below one for n=C t² d log²(2d) with C sufficiently large. Enumerating a list that works, or the family behind the adaptive tree, can be expensive.

## A separate consequence for real rank

The same width argument gives

    rank_R Δ ≤ 4 K t.                                                (5)

Put Q=Δ Aᵀ/d. This matrix is normal since I−2Q=B Aᵀ/d is orthogonal. In particular its row and column spaces coincide, denoted M. Group positive-width rows by 2^j≤w_p<2^{j+1}, j≥0. Let M_j⊆M be spanned by the rows of Q in groups up to j, regarded as column vectors, and M_{−1}=0. The projection of M onto coordinates of groups below j has rank dim M_{j−1}, since M is the column space of Q. Thus at least dim M_j−dim M_{j−1} independent vectors of M_j vanish there. The coordinates corresponding to zero-width rows vanish throughout M. These vectors are supported on the set R_j of rows of width at least 2^j. They are also in the span of columns of A/√d indexed by U(2^{j+1}), by the definition of Q. The dimension of this intersection is at most

    |R_j| |U(2^{j+1})| /d ≤ t |R_j| 2^{j+1}/d.

Indeed the trace of the product of the two orthogonal projections equals the first quantity by flatness and dominates the intersection dimension. Sum over j and use Σ_{j:2^j≤w} 2^{j+1}<4w for positive w. This proves (5). For the skew center A with A+Aᵀ=2I, B=−Aᵀ gives Δ=I at K=1. Here t=d, showing the necessity of a rank factor in this real-rank conclusion for general centers.

## Boundary, synthesis and next test

For one valid switch at Walsh choose any product of paired cosets of dimensions b and k−b, k=log₂ d. At an active row, the expansion (4) has 2^b coefficients of absolute value 2^{−b}. At K=t=1 this attains (4). The number of different possible directions at b=⌊k/2⌋ is at least 2^{b(k−b)} by taking graphs of linear maps from b bits to the remaining bits. Even the entropy at K=t=1 can therefore be of order log² d.

The new ingredient in the linear entropy bound is to charge spectral energy cumulatively in increasing order of the support widths. Directly summing |c_p|≤w_p would recover only the earlier quadratic dependence on K after sampling. No special Walsh action is used. At a general binary pivot where the prediction is Hadamard and the residual binary rank is small, (1) certifies a short distinguishing list even when the known labels occupy a small fraction of their ambient cube. It leaves the uniform generation of that list open. The [weighted flat argument](flats.md) gives one restricted case. The next test is to exploit (4) and the integer sign constraint to generate such a list at a known compact center, starting with Walsh. A short list with uncharged search alone does not resolve H1.

## Finite checks

Run `python3 -B entropy_check.py` in this directory. For each of the order-four Walsh and skew centers the script enumerates all 768 labelled order-four sign Hadamards, checks (2), (3) for every sign vector, (4) in both orientations, and (5). The 52 alternatives at distance four from each center have binary and real ranks 1, 2, 4 with counts 20, 24, 8 respectively. At order 16 it checks nested row groups with one to four successive switches and the skew diagonal change. The (distance, binary rank, real rank) triples are (16i,i,i) for i from one through four, and (16,16,16). It also checks sampled-word decoding of the rank skeleton for these five examples, with seed 20261220 and a ceiling in base two replacing the natural logarithm in the sample count. This replay does not search for the distinguishing list or run a decision tree.
