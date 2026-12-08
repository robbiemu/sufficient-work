# A rolling certificate for nested value reads

The reader starts with an exact local suffix, visits 128-row sealed tiles newest first, and scores every exact BF16 key. It chooses one value mode per physical tile for all six query heads in a group. Each key record, value prefix and value refinement is separately addressed. This answers the output-error question in K through value reads. RefineKV identifies updated quality bounds in mixed states and progressive refinement as follow-up directions. Here the weights use exact keys throughout and the certificate updates as each tile joins the accumulator. [K](../../../investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [RefineKV §7](https://arxiv.org/html/2611.28171v1#S7)

ReadKV uses progressive key and value codes and calibrates allocation at a fixed read budget. Its canonical conversion to an attention-error bound needs the original operands. Retained-State Certificates independently develops online value refinement with per-row residual bounds. This reader uses a centered quantization-error matrix and a rolling weighted-RMS budget. Its complete comparator uses the same exact keys and full value codes. [ReadKV](https://arxiv.org/html/2610.11245v1) · [Retained-State Certificates](https://openreview.net/forum?id=ezYCsakKyn)

## One value code with an optional refinement

At seal the complete codec selects the smallest supported four-, six- or eight-bit signed code that certifies 4.9% relative value-row error, or stores the exact BF16 row. The mixed-width records use 32 bytes of row tags and one binary32 scale per coded row. The candidate stores the same widths, scales and full numerical values. Its prefix bank keeps the raw rows or the scales, signs and three highest magnitude bits. Its refinement bank keeps zero, two or four more magnitude bits per coordinate. The coarse decoder uses the midpoint of the represented magnitude interval with the stored sign. Integer zero takes positive sign. A fully refined decode reconstructs the original complete-code vector bit for bit.

Each candidate bank and the complete comparator's original row-interleaved record use either the aligned raw payload or the aligned level-1 Deflate payload with a two-byte length, whichever is smaller. An unused low bit of an aligned address stores the compression tag. The candidate charges an outward certificate containing 128 downward binary16 original squared norms, 128 upward binary16 full-mode row error norms, a 128-coordinate BF16 error centroid, and two upward binary64 radii. The frozen format pads the 784 bytes of fields to one 896-byte stride per tile. [Byte formats](split_values.py) · [Wire round trips](check_split_wire.py)

## Seal bounds and the rolling gate

For one head, write $w_i=\exp(s_i-a)$ with a fixed tail-derived score shift $a$. For a set of rows $P$, write $Z_P=\sum_{i\in P}w_i$ and $Q_P=\sum_{i\in P}w_i\lVert v_i\rVert^2$. The error scale is the weighted value RMS $\sqrt{Q/Z}$.

For a sealed tile $R$, let $E_i$ be original value $v_i$ minus coarse decoded value $c_i$. Write $\mu$ for the exact unweighted mean of the error rows and $\widehat\mu$ for its stored BF16 approximation. The coarse reconstruction uses $c_i+\widehat\mu$. The writer stores a bound $\gamma$ on $\lVert\mu-\widehat\mu\rVert$ and a bound $\sigma$ on the operator norm of the centered error matrix $E-\mathbf1\mu^\top$. For any scalar $b$, the numerator error is bounded by

$$
\left\|\sum_{i\in R} w_i(v_i-c_i-\widehat\mu)\right\|
\le Z_R\gamma + \sigma\lVert w_R-b\mathbf 1\rVert_2.
$$

The centered rows sum to zero, so subtracting a common $b$ from the weights in the spectral term is exact. The reader uses the mean of its lower weight endpoints for $b$. The writer bounds the spectral norm with the maximum absolute Gram row sum and adds the Frobenius bound on rounding in the centered matrix. The full mode uses an upper weight sum of the stored upper row error norms.

Keep the accumulated numerator-error upper bound $A$ and directed lower bounds $Z^-$ and $Q^-$. Read the prefix alone when the tile has a refinement and $A+A_{\mathrm{coarse}}\le .049\sqrt{Z^-_{\mathrm{new}}Q^-_{\mathrm{new}}}$ for all six heads. Otherwise read the complete nested code and add $A_{\mathrm{full}}$. The actual gate uses outward arithmetic. With exact norms the row-wise full-code bound and Cauchy–Schwarz give $A_{\mathrm{full}}\le .049\sqrt{Z_R Q_R}$. The superadditivity of $\sqrt{ZQ}$ on nonnegative pairs explains why the reader can spend slack from previously processed rows and why a full tile preserves an existing feasible budget in exact arithmetic. The final gate handles any looseness from stored endpoints and numerical arithmetic.

For example, an exact suffix with $(Z,Q)=(1,1)$ adds no numerator error. A tile with the same $(Z,Q)$ and coarse error bound $.07$ exceeds its own allowance $.049$ and fits the rolling allowance $.098$. This is how a tile can skip its refinement even when it would fail a tile-only test. [Streaming decision](rolling_replay.py)

## Emitted vector and complete retry

Score and exponent intervals enclose the true weights. The computed numerator and denominator use the lower weight endpoints. For each tile, the reader adds the weight-interval width times an upper norm of the reconstruction. An absolute magnitude sum bounds binary64 numerator rounding in the presence of cancellation. For the emitted vector $x$, the reader encloses the actual rounded quotient residual and adds the denominator interval width times $\lVert x\rVert$. Its final upper bound on $\lVert N-Zx\rVert$ divided by the directed lower bound on $\sqrt{ZQ}$ must be at most 5%. This compares the returned vector with dense original-value attention on the same operands.

An unusable shift or final bound triggers a charged complete-code retry, which can also take the existing exact-score retry. Successful calls include each attempt in the ledger. If the complete-code retry also exceeds its directed tolerance, the archived replay raises `ArithmeticError` and returns no certified vector. A finite-BF16 fixture with an extremely large low-weight value exhibits this boundary. A serving path that guarantees a response needs a terminal recovery with its own backing-state and byte contract. [Unavailable-certificate witness](check_unavailable.py) The independently reproduced large common-score fixture also shows where the binary64 dense audit observer loses a real score difference, so the review checks it with exact dots and high-precision reference attention. Half-precision certificate fields can become too wide for the coarse gate at other BF16 magnitudes. [Numerical review and fallback fixtures](review/README.md)

If every value coordinate equals BF16 7, the complete code uses four bits at scale one. There are no refinement bytes to omit. The candidate still pays for certificate fields and a larger value directory even though its value approximation error is zero. This is a byte-cost boundary independent of the final error gate.

## Serialized state and traffic

The query uses the published key and value directories, the local suffix, one sealed tile and per-head sums. The instrumented replay also holds the capture tensors and records a tile mask for validation. The reader has no off-chip scratch spool. A compiled implementation could reuse the tile work buffers, with peak local workspace depending on the decoder and compressor implementation. The reported bytes charge directories, the exact raw tail, cold and seal reads and writes, appends, certificate access and complete fallback. Persistent storage includes the full refinement bank even when a query leaves part of it unread. The compact variant keeps one shared 128-byte certificate line across adjacent tiles in the reverse scan. Its writer charges the aligned touched lines and the old partial boundary read. [Persistent storage and scratch accounting](space.json) · [Independent line ledger](review/README.md)
