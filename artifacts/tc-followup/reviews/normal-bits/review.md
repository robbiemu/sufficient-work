# Internal review of exact calibration storage

The priced lower bound of **15,879 bits** and the fixed-bank upper bound of **15,942 bits** hold at 76 tiles and width 896 under the stated envelope. The lower bound already gives the reader the weights and both encoded banks. The upper covers every bounded BF16 source with those public data. The original ordered-family caps are 7,940 bits for a mask with infeasibility and 15,509 bits when the exact first loss is also required. The [review refinements](refinements.md) narrow the priced interval on the same public data to **15,914 through 15,929 bits**.

This is an internal Codex check of the [construction package](../../normal-bits/README.md) at manifest `4fae75dfae4017af0867c9a2e346cc51e3c28988736ffd993d6f13a1782e56f6` in the checkout at `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. The claims use the exact, unnormalized squared losses for two 32-column BF16 batches, nearest-even W4A8 quantization and one shared /7 or /8 choice per 64 rows. They charge fixed-length packets or the worst case for prefix-free packets. The witness protocol accepts repeated rational second-loss ceilings and includes equality.

## Checks on the claims

* The independent scale replay chooses the nearest actual binary16 bit pattern and applies nearest-even code rounding. On the saved matrices, the 11 digit increments run from $2^{-83}$ to $2^{-13}$ in steps of seven exponents. Every high-field gap fits the preceding interval at each of 76 extensions. The signed union therefore contains exactly $M=12{,}305{,}204{,}616{,}640{,}233{,}586{,}667{,}439{,}521{,}792$ consecutive values in the published interval. The overall gain has a public additive constant.
* Opposite perturbations of a drive pair cancel on all regular rows. The offset row has zero decoded product. Its root intervals cover every integer from zero through $2^{45}-1$ in units of $2^{-40}$. The independent dot-product replay checks 1,527 coarse-boundary cases. Lagrange's four-square theorem gives every offset below $2^{90}$, independently on each task. At the upper endpoint, $(35{,}184{,}372{,}088{,}831,8{,}388{,}607,1{,}058,3{,}957)$ has squared sum $2^{90}-1$.
* For two switch sets of adjacent sizes, removing their intersection leaves $h+1$ and $h$ switches, with $h\le63$ through 128 tiles. The smallest first gain exceeds 63 full within-input gain spreads. All second prices are positive and distinct. Thus the least ceiling permitting $j$ switches forces exactly the cheapest $j$ labels. Consecutive forced answers identify every tile, its exact first gain and its second price. Subtracting the two reconstructed all-/8 baselines recovers the two offsets. The proof works with arbitrary tie choices between thresholds. With two tiles and opposite gain orders, the next affordable singleton can improve the first loss by one tick, as in the [original replay](../../normal-bits/check.txt).
* For the full fixed public fiber, the activation scale identifies one BF16 maximum in each column. The activation anchor has zero weight and can take the maximum while the weighted coordinates vary within their public cells. The repeated regular rows give one common gain contribution plus a private contribution for each tile. Independent summation of signed row coefficients over the actual BF16 cell extrema reproduces both spans and both baseline capacities. The size of the union of diagonal cubes counts an enclosure. The number of realized sources may be smaller.

Both published programs reproduced their saved output byte for byte. The [additional arithmetic checks](check.py) use the original tensor builders and independent quantization, dot products, BF16 cell enumeration and interval accounting. They cover smaller matrices and exact integer formulas at the reported dimension. They include six additional sources at cell extrema and direct priced-witness checks after both refinements. [Output](check.txt)

For the [original calibration question](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md), this establishes zero loss error for the stored table, with setup still evaluating the reference and two decoded alternatives. A decoded mask requires at most $2g$ additions. The storage result is a worst case for exact repeated queries. It supplies no empirical checkpoint distribution, time saving or bound for approximate prices. General budget search may still enumerate exponentially many masks.

## Reproduction

Run from the checkout root with Python 3.11.15 and the standard library.

```sh
set -eo pipefail
p=artifacts/tc-followup/normal-bits
r=artifacts/tc-followup/reviews/normal-bits
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
OPENBLAS_NUM_THREADS=1 python3.11 -B "$p/check.py" | cmp - "$p/check.txt"
OPENBLAS_NUM_THREADS=1 python3.11 -B "$p/fiber.py" | cmp - "$p/fiber.txt"
OPENBLAS_NUM_THREADS=1 python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
```
