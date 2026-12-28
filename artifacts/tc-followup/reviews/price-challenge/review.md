# Fixed-bank price and loss storage

**15,928 bits is the exact worst-case minimum for returning an optimal mask and its exact first loss at every rational second-loss ceiling on the specified public bank.** Recovering both losses of every mask has the same minimum. This internal Codex check targets the frozen price result with manifest `05c7ad9774ba76d86f1a080db1907b6aa6f3ece303ca91f9ecc3320dd3773c86`. A priced witness determines every labelled mask loss on this entire bank, including tied prices. [Reviewed result](../price/review.md) · [Proof for ties](ties.md)

## Counts and realizability

* **Lower bound.** The sparse tensors give the 11 low gain rates, the 76 further interval extensions and the four independent square roots on the claimed grid. Each compensated stage fits the preceding loss interval for every signed prefix. Direct enumeration of all 4,166,649 prefix pairs recovers 380,223 shared shifts. Counting cubes in order with the 6,144 exterior shifts included gives more than $1.013822\cdot2^{15927}$ distinguishable tables. Intersections with any earlier cube lie in the immediate predecessor. Membership in the first containing cube therefore assigns each vector a single public choice of private words and shift. At fixed words the loss labels are separate aligned baselines. The two activation batches can be chosen independently. Allowing repeated second prices yields a strictly larger lower count with the same bit width. [Integer and interval checks](lower.py)
* **Upper bound.** An independent nearest-even quantizer using exact binary16 levels reconstructs the public cells, including their endpoints. The fixed bank gives $Y\in2^{-40}\mathbb Z$ and $Q_8\in2^{-41}\mathbb Z$, so $E_8-\sum Q_8^2$ is a multiple of $2^{-80}$. This fixes the residue of $E_7$ given the gains. Checking the corners and the stationary point of each edge gives bounds for all 98 coefficient pairs on each task. For an enclosing gain vector the continuous source intervals have a simultaneous realization because the common linear form and all tile-private forms have disjoint variables. The resulting baseline bounds have nonnegative span throughout the enclosing cubes. Summing one upper and one lower affine expression per group gives a two-task index count at most $0.957120\cdot2^{15928}$. Both task capacities and the lower count match the frozen integers exactly. Four additional full-shape sources attain the extrema of the common and private forms and satisfy every baseline inequality. [Independent count](capacity.py) · [Endpoint sources](ties.py)
* **Endpoint correction.** A 511-entry prefix has special-row weight sum $(255+129)/128=3$. The strict inequality below 3 in the [lower proof](../price/lower.md) should include equality. Its required displacement bound holds since $3/16<1/4$. A 76-tile tensor at each extreme shared shift attains this prefix, stays in the public bank and agrees with the absolute predicted gains on every tile. The full-shape case has three distinct second prices and nine distinct price-and-gain pairs. Recovery succeeds through 58 nonnested mask transitions. Across sizes one through four, all 4,218 forced transcripts on 1,554 small assignments decode, including 810 nonnested transcripts. [Boundary checks](ties.py)

The lower count requires fixed-length storage or a prefix-free code with a worst-case cap. A packet can answer the priced query by choosing the least exact first loss among feasible masks. Conversely the [tie proof](ties.md) recovers both loss tables from priced queries. A single first-task square root changing from zero to one adds $2^{-80}$ to the first loss of every mask, with the same public data and optimal masks at all ceilings. Returning only a mask loses this distinction. [Tensor check](ties.py)

The original strictly interior lower family still gives 15,914 bits. The 15,928-bit lower family uses nearest-even endpoints at the zero and 64 activation codes. The result fixes the source weights, both W4 encodings and both full A8 banks. The width is 896. One shared /7-or-/8 decision per 64 rows covers 4,864 rows and two 32-column batches. The loss is exact unnormalized squared error. The result establishes zero query error at the stated retained size. The broader calibration question also asks for the work of setup and use. This audit measured neither calibration time nor a reduction in total work on model data. [Registered policy](../../../tc-overnight/plans/shared.md) · [Calibration question](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)

## Reproduction

From the repository root with Python 3.11.15, run the following. The original construction and refinement checks also matched all three saved outputs. Their commands are in the [frozen reproduction record](../price/review.md). [Inputs](inputs.sha256) · [Challenge output](output.txt)

```sh
set -eo pipefail
p=artifacts/tc-followup/reviews/price
r=artifacts/tc-followup/reviews/price-challenge
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
(
  python3.11 -B "$p/counts.py"
  python3.11 -B "$p/packet.py"
  python3.11 -B "$p/replay.py"
  python3.11 -B "$p/small.py"
) | cmp - "$p/output.txt"
(
  python3.11 -B "$r/lower.py"
  python3.11 -B "$r/capacity.py"
  python3.11 -B "$r/ties.py"
) | cmp - "$r/output.txt"
```
