# Charged general sign selection by row-dependent quadratic envelopes

This approach to [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) starts from [Sao et al., Theorem 7.1](https://arxiv.org/html/2609.05641v1#S7) and only needs quadratic moments. The [gradual walk](walk_all.md) gives a better time exponent with additional steps.

**Claim.** Let m,d ≥ 1, n=min(m,d), and A be any dense d×d sign matrix supplied by entries (A=√d H for a promised normalized Hadamard). For a bank of m real rows, return one shared mask satisfying the peak bound of Sao et al. Theorem 7.1 with H=A/√d, plus the signed transforms. In an exact-real arithmetic model including comparisons and exp, log and square root, if multiplication of an N×N by N×√N matrix and its permutations costs O_ε(N^{2+δ+ε}) for every fixed ε>0, charged work is

  O_ε(d² + md + md² n^{-1/4+δ+ε} log³(4md)).

We mean arithmetic exponents, with no practical timing or bit-complexity claim. In particular m=d gives exponent 11/4+δ+ε after changing ε. Use δ=0 with [Uznański, Corollary 1.2](https://arxiv.org/pdf/2610.10494v2), or δ=0.042994 with [Vassilevska Williams et al., Table 1](https://arxiv.org/pdf/2307.07970). The matrix promise is not validated. The argument works for all d and is distinct from near-linear H1. It reads all d² entries and gives no polynomial speedup for bounded m.

## Proof

Normalize nonzero rows to u_i, set u_i=0 for a zero row, λ=√(2 log(4md)), and t_ij=tanh(λu_ij). Then Σ_j t_ij²≤λ². Let L be the largest power of two with L⁴≤n. Divide columns into consecutive aligned blocks of length L, padding the final short block with zeros in u and +1 in A. The padded width D is at most 2d. Each row independently bisects a block B of length b>1 unless ℓ_iB=Σ_{j∈B}|t_ij|≤1/(4bλ²). All singleton blocks stop. These partitions are fixed before signing. Define ρ_iB=ℓ_iB³ for nonsingleton leaves and 0 for singleton leaves. For each row

  Σ_B ρ_iB ≤ Σ_B ℓ_iB²/(4bλ²) ≤ Σ_j t_ij²/(4λ²) ≤ 1/4.

For a bank row i, output row p, sign σ=±1 and leaf B of row i, put

  y=σ Σ_{j∈B} A_pj t_ij s_j,    v=Σ_{j∈B}t_ij²,
  F_i,p,σ,B=1+ρ_iB+y+(y²−v)/2,
  R_i,p,σ,B=Π_{j∈B}(1+σ A_pj t_ij s_j).

For every full mask, 0<R≤F. The singleton factor is exact. Otherwise 1+y+(y²−v)/2 is precisely the degree-≤2 multiaffine truncation of R on signs. The absolute omitted tail is at most Σ_{k≥3} ℓ_iB^k/k! ≤ e^{1/4}ℓ_iB³/6≤ρ_iB. Its sign need not be favorable. For independent uniform signs, E F=1+ρ_iB. Disjoint leaves of the same row use independent signs, hence

  E Σ_{i,p,σ} Π_B F_i,p,σ,B = 2d Σ_i Π_B(1+ρ_iB) ≤ 2md exp(1/4) < 4md.

Choose signs in increasing coordinate order by conditional expectation of this sum, breaking ties with +1. At the end each product of F is below 4md by positivity. For z_ip=Σ_j A_pj s_j u_ij, the identity exp(λσz_ip)=Π_j cosh(λu_ij) Π_B R_i,p,σ,B and cosh(x)≤exp(x²/2) give

  exp(λ|z_ip|) < 4md exp(λ²/2) = exp(λ²).

Thus the required peak is attained for every row. The zero rows and padded columns do not affect this claim.

## Scheduling and work

For each row i and (p,σ), keep the product of its completed F factors times the expectations 1+ρ of all unstarted factors. At a leaf start divide by 1+ρ for that row. The remaining number W_i,p,σ is fixed throughout the leaf since no other leaf of i overlaps it. At a leaf end multiply by the evaluated full F. Between those events the conditional expectation uses W times the multilinear expansion

  1+ρ + σ Σ_{j assigned in B} A_pj t_ij s_j
        + Σ_{j<k both assigned in B} A_pj A_pk t_ij t_ik s_j s_k.

At each distinct interval B, batch the a rows having this exact leaf. Form coefficients by

  c_j = Σ_i t_ij [ (W_+ − W_−) A_B ]_{ij},
  c_jk = Σ_i t_ij t_ik [ (W_+ + W_−) P_B ]_{i,jk},    P_{p,jk}=A_pj A_pk, j<k.

These sums are over the batch. On coordinate k choose the sign opposing the sum, over open interval batches containing k, of c_k + Σ_{j<k in B} c_jk s_j. Its negative or zero contribution ensures nonincrease. At the leaf end, multiply the signed t submatrix (a×b) by the b×d transposed A_B to evaluate y, and update F for each (i,p,σ). To return the actual transforms, accumulate in the same schedule the corresponding product using signed original rows. This takes a second multiplication of that shape plus O(ad) work per batch. Final scaling and checking add O(md).

Let N=min(d,max(a,b⁴)), so b²≤√N. Tile the a and d dimensions into size N with zero padding, keeping the b or b² dimension intact. This costs O_ε((a+b⁴)d N^{δ+ε}) per batch for the constant number of multiplications, including writing P, coefficient sums, and sign bookkeeping. For a≥d the last factor N^{δ+ε} is at most d^{δ+ε}. For a≤d we have a≤m and b⁴≤min(m,d), so it is at most n^{δ+ε} as well. All row trees, group lists and sorting by interval can be prepared in O(md) using bottom-up sums and indexed lists. The matrix scan costs O(d²).

At width L there are at most D/L root batches, with at most m rows each. Their total Σ(a+b⁴) is O(md/L). At width b<L each occurrence descends from a split parent of length 2b with ℓ>1/(8bλ²), which therefore uses squared mass Σ t²>1/(128 b³ λ⁴). Distinct parents on a level are disjoint within the row. Thus each row has at most 128 b³ λ⁶ such parents and at most 256 b³ λ⁶ leaf occurrences. At most D/b distinct intervals contribute padding, so the sum of (a+b⁴) at this width is O(m b³ λ⁶+d b³). Summing geometrically, and using L⁴≤min(m,d), gives O(md λ⁶/L) over all levels. Since L≥n^{1/4}/2, the displayed claim follows.

## Example and boundary

Take m=d=256. Then L=4 and λ²=36 log 2. Give the first four coordinates of one normalized row the value atanh(1/2000)/λ, the fifth coordinate the positive square root that completes unit norm, and all others zero. In the first block t=1/2000 and ℓ=4t=0.002, below 1/(16λ²)≈0.002505. When A_pj=s_j=σ=1 the exact product (1+t)^4 exceeds 1+y+(y²−v)/2 by 4t³+t⁴=5.000625·10⁻¹⁰. This is positive and less than the reserve ℓ³=8·10⁻⁹. Larger ℓ cannot be treated carelessly. With four t_j=0.9 and signs all positive the same quadratic is 9.46 while the exact product is 13.0321. Here the partition would split the block. The charge is for the actual leaves reached in each row.

For m=1, n=1 and the construction degenerates to coordinate conditional expectation. The [scan construction](scan.md) reaches the separate scan-plus-bank target with large integer registers. The small-bank question remains open.
