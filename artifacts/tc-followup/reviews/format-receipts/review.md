# Paid DCT receipts at fixed headers

**Reproduced the scalar census.** This internal Codex check matched the
[rotation](../../calibration/rotation_summary.json) and
[finite](../../calibration/finite_summary.json) summaries byte for byte
at the [pinned revisions](inputs.sha256). It covers the same 14 development
and 154 comparison maps in the [rotation](../../plans/rotation.md) and
[finite comparisons](../../plans/finite-prices.md). These are repeated
measurements on previously observed inputs.

| Decoder convention | Shift bits per map | Sufficient passes | Bracket passes | Total bits | Largest upper | Largest gap |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Continuous shared source | 0 | 168 | 168 | 83,668,608 | 0.113248 | 1.027e-10 |
| Four states | 16 | 168 | 168 | 83,671,296 | 0.130105 | 1.162e-10 |
| One state | 0 | 0 | 166 | 83,668,608 | 0.334013 | 2.434e-10 |
| Two states | 14 | 164 | 168 | 83,670,960 | 0.174074 | 1.492e-10 |
| One state with subspace bound | 0 | 162 | 167 | 83,668,608 | 0.290641 | 2.217e-10 |

The two right columns round upward. All 840 headers satisfy the weight
and input tests, their predecessors fail, and the weight bound dominates.
Every map pays 16 step bits, $m$ signs, $64m$ four-bit weight labels and
$64^2$ eight-bit input labels, plus the listed shifts. Each packet beats
the size of the $1024m$-bit raw reference, totaling 311,427,072 raw bits.
The receiver knows the shape and convention. Adapting the convention
per map would require signaling it. Eight and 64 states have
[screen results only](../finite-matrix/review.md).

[The check](check.py) ties positions and hashes to all 24 layer archives,
reads the Gram diagonals for both energies and the largest squared column
norm, and tests the header inequalities with rational arithmetic. It
checks the subspace root enclosure from the saved scalar norms. Every
upper endpoint at or below $1/4$ passes. Every remaining lower endpoint
strictly exceeds $1/4$. Numerical equal-price decisions agree throughout.
The summary field `minimax` is a numerical weighted ratio. The rational
endpoints supply the decisions.

All 168 subspace headers shrink, each new upper endpoint below the old
one-state lower endpoint. Position 101, layer 14 `o_proj`, moves from
about 0.251894 to 0.177761. Position 157, layer 22 `o_proj`, moves from
0.334013 to 0.290640 and remains excluded. It has the largest upper and
widest gap in all five formats. The exclusions apply at those
headers. Whether a smaller legal one-state step suffices there stays open.

## Paid two-byte example

All 14 [four-state examples](../../calibration/finite-sample.json) report
one trial per sign stage and zero decode errors. The input and weight
ratios to their limits were below 0.019730 and 0.434062. Each expected
loss agreed with the equal-price proposal within $1.25\cdot10^{-13}$
relative error. The largest observed single-draw ratio was below 0.077467.
The two state bytes cost 16 extra bits per map. The
[earlier illustration](../rotation-decode/review.md) uses 2,048 extra
bits for midpoint shifts under a different law.

[Synthetic checks](packets.py) matched 256 affine words and all 4,328
mesh and shift pairs, including both boundaries. A diagonal example
checks seeds `[20261226,9,j]` for stages 4 through 8, little-endian fields,
direct cosine inversion and both losses. At weight center $2^{-52}$,
binary64 rounds $7.5+2^{-52}$ to $7.5$. The private probabilities become
those for zero. The mean is zero even with ideal uniform draws. This
limits the numerical implementation. The [scalar](../finite-scalar/review.md)
and [product](../finite-matrix/review.md) results assume exact arithmetic
and the prescribed independence.

## Limits and reproduction

The census assumes the original products and stored matrix calculations.
It cannot validate a proposed matrix from its endpoints. Use the separate
[rotation](../../calibration/rotated.py) and [finite](../../calibration/finite_prices.py)
replays for that obligation, including the [subspace](../subspace-prices/review.md)
norms and [bracket certificates](../brackets/review.md). No source products,
saved matrix proofs, development draws or timings were regenerated here.
The generation clocks include trial work. A standalone subspace cost
also needs the prior continuous proposal. This check supplies no speed
claim, outside-author review or general [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
resolution.

The receipts pin whole layers. The optional manifest hashes each archived
proposal's `price`, `Q` and `X` together in compact sorted-key JSON, generated
during this review. Its digest appears in the [transcript](check.txt).
From the repository root, Python 3.11.15 and NumPy 2.3.5 reproduced the
following checks. The numerical sampler receipt lists NumPy 2.2.6.

~~~sh
set -e -o pipefail
export PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
R=artifacts/tc-followup/reviews/format-receipts
shasum -a 256 -c "$R/inputs.sha256"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
(python3.11 -B "$R/check.py" && python3.11 -B "$R/packets.py") | diff -u "$R/check.txt" -
python3.11 -B "$R/check.py" --trial-hashes | shasum -a 256
~~~
