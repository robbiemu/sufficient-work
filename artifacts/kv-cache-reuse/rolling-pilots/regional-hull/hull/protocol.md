# Paired template and residual-norm bounds

The native 64K reader buys 3,441,152 B of K cold and 2,755,968 B at the final seal of SmolLM3 PG-19 layer 17 group 0. It uses 256-row regions and skips all fine codes in 1 of 254 regions cold and 11 of 256 at seal. Both calls buy their exact pivots, reproduce the archived shared-mark and heavy decisions, and issue all four original FP32 head vectors. The largest directed error ratios are 4.8771% and 4.8756% of original weighted value RMS under the ideal row-mark law. The matched split K bills are 3,609,984 and 3,418,240 B. The demands of 62,192 out of 65,024 fine row codes cold and 55,728 out of 65,408 at seal still account for most of the cache. [Native replay](physical64-v4.json)

## The 384-byte record

Each frozen phase and head has an external template \(a\) and residual transform \(M\), serialized on the \(2^{-12}\) signed integer lattice. A region's stored FP16 native center is \(c\). For each key \(k\) in that region the writer computes outward ceilings on the following pair at spacing \(2^{-8}\).

\[
s=a^T(k-c),\qquad r=\|M^T(k-c)\|_2.
\]

It removes coordinate-dominated points and takes the concave upper chain in \((r,s)\). If eight or more vertices remain, it partitions the sorted chain into seven contiguous batches. For each batch it stores the corner with the greatest radius and greatest projection in that batch. One 384-byte record holds the shared center, the largest absolute native-coordinate offset, the four counts, and seven projection-radius pairs per head. Of the initial 2,032 width-128 region-head records for the cold phase, one required this compression.

The reader proposes nonnegative dyadic \(\lambda\) and dyadic \(u\), then verifies the exact signed integer remainder in \(q=\lambda a+Mu+e\). It evaluates

\[
 q^Tc+\max_{(r,s)}(\lambda s+\|u\|_2r)
       +\|e\|_1\max_{k\in R}\|k-c\|_\infty
\]

outward, including the native logit scale. The two support coefficients are nonnegative. A coordinate-dominated point cannot maximize their linear objective. A point below a hull chord cannot exceed both chord endpoints, and each upper-right batch corner bounds every point it replaces.

For pairs \((r,s)=(0,7),(4,1),(2,5)\) with both coefficients one, the paired upper is 7. Taking both maxima separately gives 11. The seven-corner test also includes nine points on a strictly concave chain. [Boundary fixtures](boundary-v4.json)

The training calculation de-rotates independent queries and transports them to the two planned positions, then computes a key-whitened mean direction and a metric from its residual covariance. Both phase-specific banks are published before either evaluated query. Quantization changes the prediction geometry while the support proof uses the actual serialized lattice words. [Reader and writer](paired_hull.py)

## Growing discovery costs

For a sealed pool of \(m\) rows, the growing width is the largest power of two at most \(2\lfloor\sqrt m\rfloor\), with a minimum of 128. The writer seals every completed dyadic region from width 128 to this width. A newly enabled level can read retained historical keys once to construct its completed regions. Across a growing history each row participates in at most one build per dyadic width. The regional space is linear and the amortized construction work over the stream is logarithmic per row at fixed head count and dimension. Raw K is retained for exact reveals.

The reader buys the selected-phase frontier in address order, followed by a disjoint dyadic cover of its incomplete rightmost region. The number of touched records and local ancestor maxima in this setup is \(O(m/W+\log W)\). Full-width ownership is determined arithmetically. A binary search locates the last few trailing nodes. The original size-16 fine codes open under a touched 16-row candidate in either paid pivot search or the shared chronological mark walk.

For a sufficient expected-cost regime, let \(L_h\) be a pivot lower bound from the bought suffix. Let \(S\) be the total number of rows in frontier regions with some upper logit at least \(L_h\). Let \(u_{Rh}\) upper-bound normalized weight for head \(h\) in region \(R\), and \(\tau_h\) be a deterministic horizon threshold. Write \(a_R=\max_h u_{Rh}/\tau_h\). A queried 16-row block can require its fine codes for sampling only if its smallest mark is at most \(a_R\). A union bound on those marks gives

\[
 \mathbb E B_{\rm sample}
 \le \sum_R (|R|/16)\min(1,16a_R).
\]

Each bought block costs a bounded number of K and V lines at fixed width, and its containing fine-page metadata can be charged to the first touched block. The sufficient conditions for sublinear expected bytes include \(S=o(m)\), the displayed sum \(o(m)\), a sublinear suffix, and probability \(o(1)\) of needing a dense replacement or crossing the assumed horizon. Pivot ties illustrate a boundary. With 128 identical sealed scores and one equal suffix score, the inclusive pivot search buys all 129 raw keys and returns the earliest address. With fixed finite native operands and a fixed finite threshold, normalized weights have a strictly positive lower limit, which eventually gives linear expected exact per-row sample counts. A length-scaled threshold requires its own issuer and error proof.

## Measured scope

The direct 128-row mode buys 3,445,760 and 2,725,888 K bytes and skips 16/508 and 49/511 complete regions. A two-level variant buys the 256-row frontier and reached 128-row children. It opens fewer fine rows but costs 3,537,920 and 2,806,656 K bytes. The query bill charges the 128-byte directory, 132,096 B selected calibration bank, actual coarse and fine lines, and raw BF16 reveals. Common sampled and suffix V remain 148,224/97,536 B and the norm costs 128 B. The pooled coarse metadata retains 585,216 B of regional records cold and 588,288 B at seal, 264,192 B of shared banks, and a 128-byte directory, in addition to the fine backing and raw K. Cold standalone regional construction reads 33,292,288 B across the two widths. A fused cold writer can use the arriving words. The middle of the three individual seals rereads 32,768 B of old raw K to complete its new 256-row region.

The growing-width ordinary unopened-mass bounds are at most 30.7066% across the four cold heads and 19.1730% at seal. The audit multiplies each residual region's row count by its purchased weight ceiling, uses the individual caps in already-opened fine blocks, and encloses the mass of bought raw keys using their exact dot products. It divides the unopened upper by that upper plus the bought lower. This computation scans the compact frontier and paid operands and adds zero K or V reads. The dense verifier measured worst-head actual ordinary unopened fractions of 1.9153% and 1.3068%. [Ordinary-mass audit](ordinary-final.json)

An independent RULER-only training policy placed both phases prospectively at each tested length. Its 16K frontier opens all 15,872 and 16,256 sealed row codes, with query K of 1,925,120/1,374,080 B. Its 32K frontier opens all 32,256 and 32,640 codes at 1,801,216/2,019,584 B. At 64K it opens 63,088/56,720 codes at 3,522,688/2,772,224 B. These are six selected calls across disjoint histories. Full-workload p95 and device timing remain open. [RULER-only calibration ladder](ladder-v4.json)

An unsupported query or disabled producer buys a separate dense K/V reread as well as sunk acquisitions. The sparse issuer requires a unique sample, heavy and first-entry classification, an unambiguous deterministic anchor and a usable positive energy lower bound. Dense replacement handles zero energy on the zero-vector fixture. The interval, tied-pivot, zero-energy, off-lattice and empty-suffix tests record the actual replacement bills. [Fixtures](check_hull.py)

## Reproduction

From the native experiment worktree root, use assertion-enabled Python 3.12.10 with NumPy 2.5.5 and set OPENBLAS_NUM_THREADS, OMP_NUM_THREADS and VECLIB_MAXIMUM_THREADS to one. Set PACKET to this directory, RAW to the authenticated raw/smollm3 archive root, CFG to the matching SmolLM3 config.json, PY to the interpreter and OUT to a fresh scratch directory. The capture manifest, source hashes and supporting reader versions are pinned in the [review manifest](../review/hull/pins.json). See the [capture procedure](../../../rolling-generalization/capture/README.md) for the archive inputs.

~~~sh
rtk proxy "$PY" -B "$PACKET/paired_hull.py" "$PWD" "$RAW" "$CFG" "$OUT/physical64-v4.json" --lengths 65536 --modes base frontier pyramid
rtk proxy "$PY" -B "$PACKET/paired_hull.py" "$PWD" "$RAW" "$CFG" "$OUT/ladder-v4.json" --lengths 16384 32768 65536 --external ruler --modes frontier
rtk proxy "$PY" -B "$PACKET/check_hull.py" "$PWD" "$CFG" "$OUT/boundary-v4.json"
rtk proxy "$PY" -B "$PACKET/ordinary_hull.py" "$PWD" "$RAW" "$CFG" "$OUT/physical64-v4.json" "$OUT/ordinary-final.json"
rtk proxy "$PY" -B "$PACKET/lifecycle.py" "$OUT/physical64-v4.json" "$PACKET/../../projected-bounds/screen/lifecycle.json" "$OUT/lifecycle.json"
~~~
