# Direct draws from quantized scores

For the original target and native format in the [tilted-sampling theorem](proof.md), the following output-only construction uses 8,192 value draws per active head. It has one known integer ticket table and one rational scalar multiplier per head. No key read or exponential evaluation is needed after its paid halfspace preparation. Its row law is proportional to a quantized score times a rounded value norm.

Let \(J=\lceil\log_2(n+1)\rceil+24\) and \(\eta=2^{-24}\). Divide \([2^{-j-1},2^{-j}]\) into 64 equal subintervals for \(0\le j<J\). List the distinct dyadic endpoints as \(u_0=1>u_1>\cdots>u_{64J}=2^{-J}\). Consecutive upper/lower ratios are at most \(65/64\). Set \(T_0=m\), the exact maximum dot. For each other endpoint obtain an integer cut
\[
 m+C\log u_j-C/4096\le T_j\le m+C\log u_j.
\]
For example, enclose \(C(\log u_j-1/8192)\) to error less than \(C/32768\), floor an enclosed approximation and add \(m\). The unit lattice error is smaller than the remaining margin. Rational log-series bounds from the canonical construction suffice. These cuts decrease strictly because consecutive logarithmic spacings exceed \(1/128\). Emit and sweep their paid spans in the common source permutation. Every maximum receives cap 1. Give each row with \(T_{j+1}\le A_i<T_j\) weight \(c_i=u_j\) and each row below the last cut weight zero. On the kept rows \(H\),
\[
 1\le c_i/w_i\le(65/64)e^{1/4096}<\kappa=63/62.
\]
The removed original softmax mass \(s\) is below \(n2^{-J}/D<\eta\), including when omitted values are extremely large. Multiple occurrences of an input key retain their individual addresses. [Underlying span construction](../canonical/proof.md)

Write \(p_H\) for the conditional retained probability and \(p_c=c/\sum c\). The rational law \(p_c\) can be represented by sums and address tables. Set \(o_c=E_{p_c}v\), \(M_c^2=E_{p_c}r_i^2\). Cauchy–Schwarz with density difference \(1-\mathbf1_H/(1-s)\) gives \(\|o-o_H\|\le\sqrt{s/(1-s)}M\). Also \(M_H\le M/\sqrt{1-s}\). On the retained distribution let \(T=c_i/w_i\in[1,\kappa]\). Its variance is at most \((\kappa-1)^2/4\), by comparison with the constant midpoint. Then \(o_c-o_H=E_H[(T/E_H T-1)v]\) and \(E_H T\ge1\) yield
\[
 \|o-o_c\|\le b_0 M,\quad b_0=\frac{\sqrt\eta+(\kappa-1)/2}{\sqrt{1-\eta}}<0.008309,
 \qquad M_c\le fM,\quad f=\sqrt{\kappa/(1-\eta)}<1.008033.
\]
The measure perturbation controls the error against the *original* RMS even when the omitted set owns nearly all its value energy.

Compute \(C_0=\sum c_i\), \(C_S=\sum c_i S_i\) from span lengths and the scalar prefix sums, including the zero values in \(C_0\). The known rational \(R_c=C_S/C_0\) is the exact first rounded-norm moment under \(p_c\). If \(R_c\le a/1024\), return zero. This includes \(C_S=0\). For \(C_S>0\), \(M_c^2\ge aR_c/k\) and \(\|o_c\|\le R_c\), so this branch's original-RMS error is at most \(b_0+f\sqrt{k/1024}<0.039933\). For \(C_S=0\), \(o_c=0\) directly, including the possibility that the omitted rows supply all the original energy.

Otherwise draw iid row addresses with probabilities \(c_i S_i/C_S\) by the same integer span ticket and weighted prefix selection. The nonzero caps have common denominator dividing \(2^{J+7}\), so the tables and fair-bit uniform integer selections use polynomial bit work in \(\log(n+1)\). The issue vector is the exact rational \(R_c L^{-1}\sum v_I/S_I\), clipped and rounded as in the first theorem. Before rounding, each unaveraged vector has expectation \(o_c\), norm at most \(kM_c\), centered norm at most \((k+1)M_c\), and centered second moment at most \(kM_c^2\). The guard supplies \(M_c>a/(32\sqrt{k})\).

Apply the corrected Bernstein inequality with \(L=8192\) and \(t=0.038\). Including projection and normal/subnormal roundoff, the original-RMS error off the exceptional event is at most
\[
 b_0+f\left[t+2^{-24}k+32\sqrt{128k}\,2^{-17}\right]<0.049410.
\]
The union failure bound across four heads is \(8\exp[-8192(0.038)^2/(2(k+(k+1)0.038/3))]<0.026125\). The proof requires no query-time norm or energy oracle. The number of score cuts excluding the maximum is exactly \(64J\), compared with 2,368 cuts at 4,097 rows and 2,496 at 16,385. Replacing the two-byte scalar codes with exact signed vector aggregates on the same spans would permit deterministic output for the quantized distribution. That alternative buys 128 signed channels and has its own partial-page or node-summary costs. [Existing deterministic range-sum issuer](../../rolling-pilots/length-scaled-regions/paid-query/proof.md)
