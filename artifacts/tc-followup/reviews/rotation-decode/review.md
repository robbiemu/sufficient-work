# Paid rotation packets at equal price

**Supported as a numerical demonstration on 14 development maps.** This
internal Codex check covers the [sampling plan](../../plans/rotation-sample.md),
[implementation](../../calibration/rotate_sample.py) and
[receipt](../../calibration/rotation-sample.json) at the
[pinned revisions](inputs.sha256). It supplies no outside-author review.
The [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
requires conclusions across several coding regimes. This check covers a
single joint encoder with two fixed batches and a shared weight packet.

## Receipt and losses

All 19 sampler code pins match. The two clipping and Gram pins agree with
the corresponding [layer 0](../../calibration/rotated/bound-00.json.gz) and
[layer 12](../../calibration/rotated/bound-12.json.gz) rotated archives. The
projection order, recalculated header, active rank and packet sizes agree
throughout. Both sign searches succeeded on the first recorded attempt in
every case. The largest input and weight ratios to the limits were 0.018865
and 0.399300 when rounded upward. With both sign vectors fixed positive,
positions 4 and 11 exceeded the weight limit. All fixed inputs passed.
That comparison leaves the separate effect of changing only the outer
signs unmeasured.

The sampler checks the mean of the two analytic losses against (22).
The [independent check](check.py) compares each component with both the
saved numerical equal-price pair and another calculation from the small
integer Gram. Let $\lambda_j,V_j$ be eigenpairs of $C^\top C$,
$h_j=\max(1,\sqrt{\lambda_j/(2\sigma^2)})$ and $a_{ij}$ the squared length
of the 32 entries of $V_j$ in batch $i$. Ridge shrinkage leaves $1/h_j$
of each singular amplitude as bias. Adding the input penalty converts
$1/h_j^2$ to $1/h_j$. The common term is $\sigma^2(64+\sum_j(h_j-1))$.
Thus
$$
  \mathrm{bias}_i^2=\sum_j a_{ij}\lambda_j/h_j^2,\qquad
  D_i=\sigma^2\sum_j h_j+\sum_j a_{ij}\lambda_j/h_j .
$$
The eigensolve uses binary64, guarding the square root at tiny negative
computed eigenvalues. Maximum relative discrepancies were below
$1.61\cdot10^{-13}$ against the saved pairs and $6.20\cdot10^{-14}$ against
the Gram calculation. The squared biases agreed within $2.10\cdot10^{-11}$.
These checks do not certify floating arithmetic or a minimax solution.

## Fields, seeds and limits

The supplied transform, packet and reconstruction tests matched their
transcript. Additional checks used direct cosine sums, an independent
field parser, nonconstant shifts, a parity-built Hadamard and a diagonal
target with distinct singular values. The four seeded stages reproduced
the centers, output signs, external shifts and finite words in that test.
Missing headers and a deliberately undersized step exercised the refusal
and 32-attempt paths. The witness assumes $m\ge64$ for its thin SVD and
the byte packer requires $8\mid m$. The receiver knows the shape and
which dither convention applies. It relies on the correct shared array
for the external convention. Length checks alone cannot detect incorrect
external randomness. A malformed decode exception would stop the script
before saving a receipt.

The formula $16+m+64(4m+512)$ gives 6,972,384 bits over the 14 maps.
Sending 128 extra 16-bit words per map gives 7,001,056 bits. All 28
draws report zero wraps and reconstruction residual below $9\cdot10^{-15}$.
The archive omits centers and payloads by design. I checked the saved
summaries and small examples only. I did not reload source factors,
reconstruct any development draw, reproduce timings or run a worker.

**A binary64 boundary failure.** Set $d=1$ and take a weight center
$7.5-2^{-50}$ and input center $127.5-2^{-46}$. With shifts $2^{-50}$
and $2^{-46}$ respectively the half-up integers are 8 and 128. After
subtracting the shifts both values are strictly inside the coarse cell.
Adding the half-period before taking the remainder rounds them up to 16
and 256. The decoder wraps both. Increasing each shift by $2^{-53}$
reproduces the failure even away from exact mathematical ties. The
[regression](check.py) keeps both examples. The saved centers have ample
margin. A universal machine-arithmetic guarantee would need extra care.

**The finite illustration can be biased.** At weight center $2^{-17}$,
only the largest of the 65,536 midpoint shifts rounds to 1, on a tie.
All others round to zero. The shifts average to zero, giving mean
reconstruction $2^{-16}$. The continuous moments used for the analytic
losses require their own [contract](../../lattices/rotation.md).
The [later 16-bit construction](../../plans/finite-shifts.md) uses a
different law and lies outside this review.

## Reproduction

From the repository root in zsh. Local Python 3.11.15 and NumPy 2.3.5
produced the [transcript](check.txt). The sampler receipt lists NumPy
2.2.6. Last digits from the eigensolve may vary by numerical library.

~~~sh
set -e -o pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH=$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV
X=artifacts/tc-followup
D="$X/reviews/rotation-decode"
shasum -a 256 -c "$D/inputs.sha256"
python3.11 -B "$X/calibration/test_rotate_sample.py" | diff - "$X/calibration/test_rotate_sample.txt"
python3.11 -B "$D/check.py"
(cd "$D" && shasum -a 256 -c SHA256SUMS)
~~~
