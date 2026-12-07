# Actual-query aggregates under weighted value RMS

A shared group contains six post-RoPE BF16 query heads of width 128. Each snapshot covers sealed 128-row chronological tiles visible at publication. New rows use exact tail attention. For one head write $w_i=\exp(q^\top k_i/\sqrt{128}-s)$, $Z=\sum_i w_i$, $N=\sum_i w_i v_i$, and $Q=\sum_i w_i\|v_i\|^2$. The exact target is $y=N/Z$ and its weighted value RMS is $M=\sqrt{Q/Z}$. An upper bound on $\|N-Zx\|$ below $0.05\sqrt{Z^-Q^-}$ certifies the particular emitted vector $x$. The unknown current mass and energy are bounded below by $Z^-,Q^-$ in the same score shift.

## Direct transport of old moments

Write $a_i>0$ for the older weights. Let $A=\sum_R a_i$, $B=\sum_R a_i v_i$ and $C=\sum_Ra_i\|v_i\|^2$. If $l\le w_i/a_i\le u$, the current regional mass is in $[lA,uA]$ and its energy is in $[lC,uC]$. Put $m=(u+l)/2$ and $b=(u-l)/2$. Cauchy–Schwarz applied to $\sum_i a_i(w_i/a_i-m)(v_i-x)$ gives

$$
\|(N_R-Z_Rx)-m(B-Ax)\|
 \le b\sqrt{A\{C-2x^\top B+A\|x\|^2\}} .
$$

Sum the exact tail residual and all regional midpoint residuals before taking their norm, then add the regional error radii. The inequality allows signed values and either sign of the change in weight. A finite implementation must enclose the signed dots, exponentials, radicands and norms outward.

When exact current mass is available, transporting the old mean $\mu=B/A$ gives the centered residual $\sum_i a_i(w_i/a_i-Z_R/A)(v_i-\mu)$. Its norm is bounded by

$$
\sqrt{\left(C-\|B\|^2/A\right)
        \sum_i a_i(w_i/a_i-Z_R/A)^2}.
$$

The numerical oracle also fits linear and quadratic polynomials of the score change under the old weights. It grants current regional weights, directional value moments up to the chosen degree, and the dense weighted normalization for free. Those are diagnostic calculations. Their failures apply to the tested trace/Cauchy–Schwarz bound.

## A feature harvested from the actual previous read

At construction publish the BF16 value center $c_R$, an outward radius $\gamma_0$ for its error relative to the unweighted mean, an FP32 upper bound $\sigma_R$ on the spectral norm of the matrix with rows $v_i-c_R$, and a per-row FP32 lower bound on $\|v_i\|^2$. A Cholesky defect verifies the spectral cap including Gram and centering errors.

Only the first measured query publishes a snapshot. Quantize its six actual query directions and a paid BF16 key tile to signed integers with dyadic scales. Take exact int64 dots, map each drop below the largest tiled dot through a fixed integer table, and average the six resulting integers with deterministic rounding. Set the resulting feature $f_i$ to zero off that earlier query's paid value mask. Retain the six BF16 query directions, one common mask and an approximation $u_R$ to

$$
\frac{\sum_R f_i(v_i-c_R)}{S_R},\qquad S_R=\sum_R f_i .
$$

The stored vector has 128 signed 8-bit coefficients, four signed 16-bit exponents and one FP32 radius $\gamma_a$. Empty support receives a zero coefficient. Later queries reproduce the integer feature from the earlier directions and mask while reading their exact keys. The weighted value association uses only values fetched by that earlier query.

For any chosen binary64 coefficients $\alpha,\beta$, let $r_i=w_i-\alpha-\beta f_i$. The regional identity is

$$
N_R=Z_Rc_R+\alpha\sum_R(v_i-c_R)+\beta\sum_R f_i(v_i-c_R)+\sum_R r_i(v_i-c_R).
$$

Least squares in the constant and $f_i$ chooses the coefficients for each head. The certificate applies to the actual coefficients returned. Write $T_R$ for opened rows and let $\tilde r$ be the quantized signed residual with $\|r-\tilde r\|_2\le e_R$. The error in the regional approximation $Z_Rc_R+\beta S_Ru_R+\sum_{T_R}\tilde r_i(v_i-c_R)$ is at most

$$
128|\alpha|\gamma_0+|\beta|S_R\gamma_a+
\sigma_R\left(e_R+\|\tilde r_{R\setminus T_R}\|_2\right).
$$

The evaluator uses the nonnegative lower weight endpoints as nominal weights and charges the full weight widths against a visible value-norm maximum. It allows for signed numerator arithmetic, the current mass uncertainty and the normalization residual of the emitted vector. Every head must pass. An unusable summary, failed interval or zero RMS lower bound can go to the existing fully read BF16 evaluator, including its exact-integer score-shift retry. An overflowing stored snapshot is discarded. The guarded primitive accepts an empty sealed pool. The frozen panel drivers assume at least 64 visible rows on the first measured query. The tile-stream driver clamps shorter contexts to the exact tail.

For four scalar values $v=(2,-1,-2,3)$, weights $w=(3,1,3,1)$ and feature $f=(1,0,1,0)$, the choice $\alpha=1,\beta=2$ has zero residual. The full numerator is 2 and the mass is 8. Both regional value summaries suffice to give the output $1/4$ with all four current values unread. Reversing the two weight classes gives $\beta=-2$. A constant old feature adds no information to the uniform center.

## Reads and boundary of the result

Each query reads all keys, the exact recent values, the selected BF16 value rows, static centers, scalar bounds and per-row squared-norm lower endpoints. The matched packed alternative charges the lossless key directory, compressed prefixes, suffixes and raw tail. The warm snapshot reader charges its directions, common mask and one regional vector. The first query pays the full snapshot write and one write and read of its one-byte candidate feature per sealed row.

For $p$ tiles, the signed 16-bit residual spool stores $6(128p)$ coefficients and six 16-bit exponents per tile. The model charges one write and two full reads of the aligned arrays, and the later spectral-field and center reads. A pass over the spool accumulates regional error for 257 common priority cuts. The last pass rereads signed residuals, fetches the selected values, applies the signed correction and certifies the returned vector. Each billed old-query projection can add six 128-coordinate integer dots per sealed row. Each static seal reads its full value tile and forms a dense centered Gram and a verified spectral cap. The software replay verifies cache and scratch decisions. Latency, physical cache residency and device throughput remain unmeasured.

In the actual generated continuations, 11 PG-19 and 24 RULER shared calls have over 10% ordinary mass on unread values for every head. At the 24K RULER seed-40 history, generated offset 47, layer 13, group zero, the reader fetches 122 of 23,680 sealed value rows. The six unread fractions are between 22.31% and 35.22%, the largest certified error is 4.8634% of weighted RMS, and the largest dense-audited error is 1.0896%. The reader still accesses every key. The spool and the index grow linearly in context length.

If $\|\tilde v_i-v_i\|\le e_v\|v_i\|$ for every row, then the error of exact attention on the decoded values is at most $e_vM$, and their weighted RMS is at most $(1+e_v)M$. Forming all the moments, projections and residual corrections on those same decoded values gives original-domain bound $e_v+(1+e_v)e_a$ when the coded-domain certificate is $e_a$. Merely changing the opened corrections involves the signed coefficients $r_i$.
