# Exact calibration information with ordinary BF16 magnitudes

At 4,864 output rows and inner width 896, **15,879 bits can be necessary** to return one optimal shared W4 mask and its exact first loss at arbitrary rational second-loss ceilings. The reader already knows the weights, both W4 encodings and the two complete A8 code-and-scale banks. For those same public inputs, **15,942 bits suffice** to recover both losses of *every* mask for every allowed source that produces the public banks. The 63-bit interval compares two different interfaces on a common public input. It also brackets the minimum for either interface separately, since an all-loss reader can supply a priced witness.

Every nonzero source weight has magnitude in $[2^{-12},2)$ and every nonzero activation lies in $[2^{-14},16)$. Every stored scale is normal binary16 and at least $2^{-12}$, four times the smallest positive normal. All A8 inputs in the construction lie within the decoded endpoints, and every deliberately hidden zero-code input is strictly inside its rounding cell. The /8 prescription still clips its largest W4 level as specified. The dimensions match a feed-forward expansion in the earlier trial. The constructed tensors are synthetic and sparse. Their frequencies, masks and prices give no estimate of checkpoint entropy or storage on typical traffic.

| Scope at 76 tiles, 896 inner coordinates | Interface | Bits |
|---|---|---:|
| Constructed family, exact worst-case minimum | One optimal mask and price | 15,879 |
| All bounded inputs with the construction's fixed weights and two public encoded banks | Both losses of every mask, sufficient | 15,942 |
| All weights and activations in the stated envelope, with weights and encoded banks public | Both losses of every mask, sufficient | 17,665 |
| Same envelope, with only the shape and format needed to decode the packet | Both losses of every mask, sufficient | 18,971 |
| Ordered subfamily, exact worst-case minimum | One optimal mask and infeasibility | 7,940 |
| Same ordered subfamily, exact worst-case minimum | One optimal mask and price | 15,509 |

The ordered subfamily therefore charges exactly 7,569 additional worst-case bits for returning the price. All counts are fixed-length payloads, or worst-case lengths of prefix-free encodings. The two uniform upper bounds use mixed radices. Simpler fields with separate bit widths use 17,722 and 19,104 bits respectively.

## Where the precision comes from

Two moderate weight entries can have a /7 versus /8 change of one binary16 scale tick in their combined decoded drive. Two normal-sized activation columns can differ by one such tick in their combined decoded input. Small BF16 residuals within the unchanged A8 cells then expose a gain difference of exactly $2^{-83}$. Additional columns fill one contiguous interval of **12,305,204,616,640,233,586,667,439,521,792** gain values per task and tile. A known first-task bias makes every extra switch profitable in preference to any smaller switch count. The first budget that permits each count identifies the newly switched tile, its price and its gain. [Construction and counting proof](construction.md)

For two tiles take gain indices $(0,1)$ on task one and $(1,0)$ on task two. The first tile is cheaper by $2^{-83}$. At the first budget that fits a singleton, switching that tile is forced. At the budget that first fits the second singleton, switching the second tile gives a strictly better first loss by the same tick. Both switches together still cost too much. This example falsifies an all-budgets cheapest-prefix rule on the larger family. The counting argument uses only the forced thresholds, whereas an ordered subfamily has a unique cheapest-prefix optimum at every feasible budget. [Exact oracle replay](check.txt)

The fixed-bank upper uses another feature of the same construction. Each hidden tile gain has a common scalar contribution and a tile-specific contribution. In integer units the vector belongs to a union of diagonally shifted cubes. Indexing that union jointly saves the per-field rounding overhead. For two coordinates, an initial three-by-three cube and its shift by $(1,1)$ have 14 lattice points in their union. The enclosing four-by-four square has 16. [Bounds and indexing proof](bounds.md) · [Fixed-bank replay](fiber.txt)

## Relation to the calibration question

These bounds apply to exact, unnormalized squared projection losses with two batches of 32 columns, one /7-or-/8 decision per 64 output rows, and identical choices for both products. Rational ceilings may be queried repeatedly and equality counts. They quantify the retained information after setup. The ordinary sufficient construction still sums exact losses for the reference products and both decoded alternatives. Its scalar operation count is $O(64mk)$ plus quantization and coding. A decoded mask price uses at most $2g$ additions. Constructing the compressed fixed-bank index also requires the public intervals and integer encoding described in the proof. General budget optimization can still require an exponential search. No construction time or inference speed was measured here. [Registered policy](../../tc-overnight/plans/shared.md) · [Earlier unrestricted result](../../tc-overnight/shared/theory/loss-information.md) · [Calibration criterion](../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)

If every activation equals its A8 decode, the public bank already supplies the complete source and the reader can recompute the losses with zero extra retained bits. A finite set of budgets or an allowed price tolerance can also erase distinctions used by the proof. A practical follow-up would measure the public rounding-cell widths and the amount of shared variation in recorded banks, then compare the resulting information bounds to the stored packets under the same query precision.

## Reproduction

The inputs are pinned to the saved revision `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. Both new programs use Python 3.11 and its standard library. The largest actual matrix replay has four tiles. The large dimension counts use the proved parameter formulas and integer arithmetic. No checkpoint or external data is required.

```sh
set -eo pipefail
d=artifacts/tc-followup/normal-bits
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
python3.11 -B "$d/fiber.py" | cmp - "$d/fiber.txt"
```

The arithmetic checks cover the 11 low digit positions, 76 interval extensions, 18 exact two-batch instances, 60 recovered thresholds and six additional sources drawn from the public rounding cells. A separate enumeration checks the cube index on 36 small parameter triples. The information statements and the coverage of every 90-bit offset additionally use the proofs.
