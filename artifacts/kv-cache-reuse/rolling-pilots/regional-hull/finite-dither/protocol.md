# Finite random seed for the dithered reader

Use the checked 160-bit paid policy, its fixed two masks and phase schedules, its original stops rule and all archived original Li marks. Replace the Philox dither digits by evaluations of a random degree-at-most-eleven polynomial over GF(2^32), reduced modulo X^32+X^7+X^3+X²+1. The packed descriptor stores twelve 32-bit coefficients on the existing charged line. The unambiguous field address is 128 times the absolute row ID plus the projected coordinate index. Use the low sixteen output bits as the uniform digit. This covers fewer than or equal to 2^32 distinct coordinate addresses per seeded experiment.

For the sole primary finite-seed replay, take the first 48 bytes of SHA-512 of the exact UTF-8 string `sufficient-work K Li, degree 11 shared dither, first fixed replay v1`. Interpret these bytes as 12 little-endian uint32 coefficients in increasing power order. Keep this seed whatever the outcome. The ideal finite theorem samples these 12 coefficients uniformly and independently before publication and independently of the input and original Li marks.

A weighted sum W of the centered error digits, standardized by the usual variance proxy, has all even moments through degree twelve bounded by the corresponding Gaussian moments. Every odd moment through eleven vanishes. Independence of any twelve distinct coordinates suffices to factor each monomial in these moment expansions. For a single normalized coordinate the continuous centered uniform's 2j-th moment is at most the Gaussian's at equal variance; averaging onto finite-grid midpoints decreases it. Sums with arbitrary signed coefficients inherit the Gaussian moment bounds by the multinomial expansion. The finite per-coordinate residue permutation for each fixed input preserves 12-wise uniformity. For a=2/5 and z≥73/20, shifted Markov gives

    P(W ≤ −z) ≤ E[(a+G)^12]/(a+73/20)^12 < 1/800,    G ~ N(0,1).

This is the exact tail probability needed separately by the true weighted projection and by the fixed true maximizing row. Keep the original radius z=√(2 log 800), mass formula, maximum formula, and 5% per-head total ideal-mark risk.

Compare all endpoint prices, stops, actual emitted FP32 words, true missed count/HT/heavies, and dense fallbacks on the predeclared seed. Use the identical split comparators and report finite-field work separately from byte counts.
