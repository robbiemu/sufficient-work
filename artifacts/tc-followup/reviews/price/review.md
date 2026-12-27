# Exact fixed-bank storage for priced W4A8 calibration

**The worst-case minimum is 15,928 bits on this fixed public bank.** This holds both for returning one optimal shared W4 mask with its exact first loss at every rational second-loss ceiling and for recovering both exact losses of every mask. The reader knows the source weights, both W4 encodings and both complete A8 code-and-scale banks. There are 76 tiles of 64 output rows, width 896 and two batches of 32 columns. The comparison uses the registered, unnormalized squared projection losses and the stated normal BF16 envelope. The packet is fixed length or prefix-free with a worst-case length cap. The output includes infeasibility and admits equality at the budget.

The reviewed refinement has manifest `076e67004d9994920806b66cd75e381c73a1f1239c80d8266fc32ac3bc77c684`. The underlying construction has manifest `4fae75dfae4017af0867c9a2e346cc51e3c28988736ffd993d6f13a1782e56f6`. Both match and their input inventories and contents verified. Their three programs reproduced the saved outputs byte for byte. This is an internal Codex review and further derivation. [Reviewed refinement](../normal-bits/refinements.md) · [Original construction](../../normal-bits/README.md) · [Input hashes](inputs.sha256)

## Audit of the 15,914 through 15,929 interval

| Scope | Reviewed count in bits | Check |
|---|---:|---|
| Expanded priced family with strictly interior hidden zero-code values | 15,914 | Translated gain cubes, distinct second coordinates, two independent baseline labels and forced budget thresholds |
| Ordered part, mask and infeasibility | 7,957 | The longest affordable sorted prefix is unique and the second thresholds identify its order, prices and offset |
| Ordered part, mask and exact first loss | 15,545 | Coordinate permutations are symmetric, giving the second vector count times the first distinct vector count divided by $76!$, with both offsets |
| Fixed fiber, all losses | 15,929 | Public square residue and an affine recentering with coefficients $25/64$ and $39/64$ |
| Envelope-wide public packet, then standalone packet | 17,659 and 18,959 | Baseline steps $2^{-80}$ given the bank and $2^{-82}$ given the total gain alone |

The original private low digits have successive rates $2^{-83+7j}$ for $j=0,\ldots,10$. Each added BF16 field spans integer gain ticks and its greatest adjacent spacing fits the current interval. The overlap induction makes every interior tick reachable. In the four original square columns the special row's true root runs from zero through $(2^{45}-1)2^{-40}$. The four-square theorem gives every loss label from zero through $(2^{90}-1)2^{-80}$. Rebuilding a source uses a fixed representation for a label, so possible nonuniqueness of a representation affects neither the count nor the price decoder.

In the reviewed refinement a one-coordinate prefix change lowers every tile gain by $1,560$. Subtract the known intercept and choose the first containing translated cube to determine the prefix and private words. A separate path in six zero-code columns changes only the baseline. A single step is smaller than the available interval, and its endpoint has a public lower bound on the increase. Bounding the absolute step size also covers temporary decreases in the special row's square.

The least ceiling permitting $j$ switches forces the unique cheapest $j$-tile set because the second prices are positive and distinct. The first gain bias exceeds $63$ full within-source spreads on the reviewed family. This makes every feasible larger count strictly preferable to every smaller count. Consecutive forced outputs recover the labels and exact prices of all tiles. At arbitrary intermediate budgets an inverted ordering can favor a later affordable singleton. Two tiles with first words $(0,1)$ and second words $(1,0)$ give such a strict improvement by one gain tick. Requiring a cheapest prefix at all budgets on this larger family would discard a valid answer.

For the public upper bound the gains split into one shared contribution and one private contribution per tile. Both spans follow from signed coefficients on the input cells after combining the repeated rows. Re-enumerating the BF16 endpoints and binary16 scales gives the two published affine baseline capacities exactly. The new count also recovers 15,942 bits before exploiting the residue and 15,936 after changing the residue alone. A nonzero /8 scale in this envelope is the BF16 maximum divided by eight, so $Q_8$ is a multiple of $2^{-41}$ and the shift in residue is valid. [Integer calculations](output.txt)

## Closing the fixed-bank interval

The priced lower count exceeds $1.013822\cdot2^{15927}$. Moving the four exact squares into early zero-code columns releases the later drives for two common displacements. These can offset one another in the tile gains while exposing more values of the observable price. The additional family uses the specified nearest-even A8 cell endpoints. The review's strictly interior lower family still supplies 15,914 bits on its narrower source set. The new lower bound applies to the full fixed fiber, which permits those endpoints. [Lower bound and price decoder](lower.md)

The full-fiber all-loss count is at most $0.957120\cdot2^{15928}$. After decoding a gain vector, the set of common shifts compatible with that vector is short on average. Bounds on the common and private contributions separately give a conditional interval for the first baseline. The sum of the interval sizes admits an exact public upper bound over all gain vectors. Only the ceiling of the base-two logarithm is exact here. The integer cardinality of the entire fiber's distinct loss tables remains undetermined. [Upper bound and packet](upper.md)

The replay evaluates the original sparse weight matrices and actual quantization patterns on 60 states of the new construction. Sixteen threshold recoveries include both extreme shared shifts, signed tail anchors, midpoint ties, repeated first words and distinct second words. Six further off-family sources use boundary values of public cells and eight padding coordinates. The full packet encoder and decoder also recover all masks on 3,240 small two-column inputs. A two-tile example uses 838 baseline-and-gain indices, within its proved bound of 863. The dimension-76 count uses proved coverage and exact formulas, with every common shift enumerated as an integer. [Tensor replay](replay.py) · [Small full packets](small.py)

This settles the retained-bit question at the specified public data and query precision. Setup still needs exact reference and decoded losses. The explicit upper packet may enumerate a set of gain vectors of cardinality above $2^{7858}$ per task. Finding a general constrained optimum from its decoded loss table may enumerate $2^{76}$ masks. The storage minimum gives no measured reduction in calibration time. A remaining question is whether a packet this small admits efficient ranking and decoding. [Calibration criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)

## Reproduction

From the checkout root use Python 3.11.15 and the standard library. The checks run sequentially on one CPU thread.

```sh
set -eo pipefail
p=artifacts/tc-followup/normal-bits
r=artifacts/tc-followup/reviews/normal-bits
q=artifacts/tc-followup/reviews/price
shasum -a 256 -c "$q/inputs.sha256"
shasum -a 256 -c "$p/inputs.sha256"
shasum -a 256 -c "$r/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
(cd "$q" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$p/check.py" | cmp - "$p/check.txt"
python3.11 -B "$p/fiber.py" | cmp - "$p/fiber.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
(
  python3.11 -B "$q/counts.py"
  python3.11 -B "$q/packet.py"
  python3.11 -B "$q/replay.py"
  python3.11 -B "$q/small.py"
) | cmp - "$q/output.txt"
```
