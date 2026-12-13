# Independent arithmetic review of binned halfspace sums

I support the [deterministic output claim](../../proof.md#actual-fp32-certificate) of [the reader](../../bucket.py) for a nonempty prefix of width-128 finite BF16 keys and values, any finite BF16 query of the same width and any fixed number of heads. This check assumes that the paid index supplies exact Python integer counts and immutable 128-tuples of signed integer value sums over the same current prefix for every requested closed halfspace. It addresses the output portion of [K](../../../../../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md). A complete read bound also needs the construction, metadata, update and query costs of that index. The procedure estimates the output from counts and sums of original values in each score bin. The question of recovering the shared-mark sample in [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9) remains separate.

## Query and arithmetic

Decode coordinates as integers in units \(2^{-133}\), so every integer dot \(a_i\) has magnitude below \(128(2^{261})^2=2^{529}\). A nonempty cache makes the lower endpoint \(-2^{529}\) feasible and \(2^{529}\) infeasible. Bisection needs 530 count predicates to identify the largest feasible integer \(A\). With \(h=2^{263}\), a reply at \(A-jh+1\) includes exactly the rows with deficit \(A-a_i<jh\). The reader can initialize the reply at \(j=0\) to zero because the maximum is known. The next reply minus its predecessor gives the count and signed sums in bin \(j\), including the left endpoint and excluding the right. The code stops as soon as the cumulative count reaches the full prefix. All later differences are then zero. The total per head is at most \(530+96p\) queries for \(p=\operatorname{bitlength}(n)+24\).

For \(w_i=\exp(-(A-a_i)/(2^{266}\sqrt{128}))\) the log width is \(\delta=1/(8\sqrt{128})<1/64=\rho\). The right endpoint weight lies between \(e^{-\delta}w_i\) and \(w_i\). I checked the integer exponential in [`_slow_coefficient`](../../../dyadic/terminal.py) against [its derivation](../../../dyadic/issuer-proof.md). It rounds the scaled argument upward, evaluates an odd alternating Taylor polynomial on \([0,1]\) and rounds downward through \(k\) squarings. With \(k=\operatorname{bitlength}(2p)\) and \(b=p+k+3\), the deficit before squaring is at most \(3\cdot 2^{-b}\). The recurrence \(e\mapsto 2e+2^{-b}\) and the last floor give a deficit below \(2\cdot2^{-p}\). The cutoff \(96ph=12p2^{266}\) makes the final bin's coefficient zero, which is safe since its endpoint has weight below \(e^{-p}<2^{-p}\). Every dropped tail row obeys that same small absolute bound.

Write \(c_i\) for the nonnegative dyadic bin coefficient, zero on the tail. Then \(0\le w_i-c_i\le\rho w_i+2\cdot2^{-p}\). **A maximum row receives a coefficient below one.** Positivity follows from \(D=\sum w_i\ge1\) and \(2n2^{-p}<\epsilon=2^{-23}\), which imply \(\sum c_i\ge(1-\rho-\epsilon)D>0\). In particular the denominator exists for \(n=1\).

Write \(o=\sum w_i v_i/D\), \(M^2=\sum w_i\|v_i\|^2/D\) and \(z=\sum c_i v_i/\sum c_i\). Split the deficit into \(x_i=\min(\rho w_i,w_i-c_i)\) and the remainder \(y_i\). Then \(y_i\le w_i\) and \(\sum y_i\le\epsilon D\). Since \(\sum w_i\|v_i-o\|^2\le DM^2\), Cauchy–Schwarz bounds the centered errors from \(x\) and \(y\) by \(\rho DM\) and \(\sqrt{\epsilon} DM\).

Exact integer accumulation and `_emit` give the nearest FP32 vector to \(z\), including ties to even and canonical zero. Convexity keeps each coordinate inside the finite BF16 box. For the true mean, normal rounding costs at most \(2^{-24}|o_j|\). Below the normal range the squared error is at most \(2^{-150}|o_j|\le 2^{-17}\sum_i (w_i/D)v_{ij}^2\) by the minimum nonzero BF16 magnitude. Nearest-word optimality gives \(\|\mathrm{RN}(z)-z\|\le\|\mathrm{RN}(o)-z\|\). Applying the triangle inequality twice gives
\[
 \|\mathrm{RN}(z)-o\| \le
 \left(2^{-17/2}+2\frac{\rho+\sqrt{\epsilon}}{1-\rho-\epsilon}\right)M
 \le 0.036 M.
\]
The last inequality is non-strict to include zero energy, where all values and words vanish. The bound is deterministic across all heads.

The query and the value sums stay on the \(2^{-133}\) lattice. The integer sums require at most \(261+\operatorname{bitlength}(n)\) magnitude bits and the accumulated weighted sums at most another \(p\) bits. The Taylor denominator divides \(2^{bm}m!\) for degree \(m=b\mathbin{\mathrm{OR}}1\), hence its bit length is \(O(p^2)\). Exact integer arithmetic and the fixed number of FP32 rank comparisons per coordinate give polynomial work in \(p\) outside the charged index calls. Even retaining all occupied-bin triples costs only \(O(p^2)\) bits. This is a growing-address bit bound.

## Independent checks

[The test](edges.py) calls the actual head on exact replies from a small multiset. It assigns bins independently by integer division, verifies thresholds, counts and coefficient errors, and tests the emitted words against both neighboring FP32 values using rational distances. Directed decimal enclosures of the original weights give an independent bound on the weighted residual. The [nine cases](edges.json) cover both extreme dot signs, a count exceeding 64 bits, zero energy, subnormal ties and a value carried only by a weight below binary64.

* At \(n=2\), take \(q=(1,2^{-133})\), keys \((0,0),(-1/8,2^{-133})\) and scalar values \(1,-1\), padded with zeros. The second deficit is \(h-1\). Both keys land in the first bin and the emitted vector vanishes. The dense output has norm between \(0.0055M\) and \(0.0056M\). Exact range sums still leave binning error.
* At \(n=8,\ p=28\), two maximal products cancel and a minimum BF16 product shifts an unscaled dot by \(2^{-266}\). The nonempty included bins are \(0,1,2687\) with counts \(2,2,1\). Three rows are in the tail. The first three FP32 words are `3e7e95f7 00000000 00003fa5`. Moving an exactly-on-boundary row to the previous bin would change the receipt.
* One row with coordinates \(\pm 2^{-133}\) among \(2^{17}\) equal-score rows of otherwise zero values gives squared relative rounding error \(2^{-17}\) exactly.

## Large integer receipt

The original decimal conversion of the weighted count failed under CPython's default 4,300-digit cap. At \(n=2^{7200}\), all zero keys and \(p=7225\), the true top-bin coefficient exceeds one half. Thus the integer weighted count exceeds \(n2^{p-1}>10^{4300}\). For this receipt check alone I substituted one independently enclosed top-bin coefficient to avoid thousands of large Taylor terms. I reproduced the conversion failure on SHA-256 `816f28a221e431796dedf271a2d96763217f5790d3f0c07c31ac7ea7656a1ab5`. The revised code returns the 14,425-bit count in 3,607 hexadecimal digits. This checks the in-memory receipt. Exporting arbitrary-size counts through a decimal JSON encoder would need its own conversion policy.

## Reproduction

Run from the repository root using assertion-enabled CPython 3.12.10 and NumPy 2.5.5. The inherited import chain reads a [fixed exponent dictionary](../../../../../../kv_decoder_exact_exponents_16k.json) at module initialization. This file is independent of the query and current cache.

~~~sh
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/review/numerics
python3 -B "$P/edges.py" | cmp - "$P/edges.json"
~~~

I checked these SHA-256 digests. I used no native trace or timing.

| File | SHA-256 |
| --- | --- |
| [Proof](../../proof.md) | `39517db063308e6bad58977c816927baf8311d1eb38080e87b0c5b3365f70004` |
| [Head](../../bucket.py) | `b267c07e55e30530041ac9946f8481302f81ce23b51837bd8dcc72309903a1d5` |
| [Numerical functions](../../../dyadic/terminal.py) | `18bbdf81ab6c3643892d81c7345eaf534eb40adb9972b3b01d525183e5ac594d` |
| [Rounding and approximation](../../../dyadic/issuer-proof.md) | `d9f59e5a3bd244e87fd9208cf40f5c70c577c9a0c9ba1edee1fff257f5d44a5e` |
