# When separate clipping rules matter

Allowing the two activation batches to choose their own clipping rules reduced the first squared error at the original midpoint in **129 of 168** projections. A stronger comparison asks whether matching the two clipping choices could do just as well. On 56 projections some budget requires **different** choices in every optimum. At the original midpoints that count is 26.

[Supplemental plan](../plans/private-menus.md) · [Mask theorem](../shared/theory/private-words.md) · [Repeated-column test](../shared/theory/activation-counts.md) · [Results](private.json) · [Independent calculation](../reviews/private-data/review.md)

## Contract

Use the [two original calibration batches](shared.md) of 32 columns each. Each 64-output weight tile has the two W4 reconstructions from divisors 7 and 8 on the original rows. Each A8 input batch has two complete reconstructions. Bit 0 divides each column maximum by 127 and bit 1 by 128. Use the [same zero, binary16 scale, clipping and ties-to-even rules](../shared/solver.md). Dividing by 128 can saturate the top entry to gain resolution elsewhere.

Both batches are known to the joint encoder. It may choose a single invertible real $G$ to round $AG$ on the weight tiles and $G^{-1}B_j$ on each batch by nearest Frobenius distance to those **frozen** options. Prefer bit zero at equality. The rounded array pair is sent once per batch and the rounded weight once overall. At $m$ outputs and inner width $k$ the length is $m(4k+16)+64(8k+16)$ bits. No transform is transmitted. The products are compared with $AB_j$ before clipping. This is nearest to a two-option vector menu. Applying elementwise nearest rounding to arbitrary transformed entries or handling a future unknown batch would change the problem.

## A precheck before computing the errors

Count nonzero distinct input columns. Verify their independence and the two activation comparisons on each active class, and check the [weight response rank](shear.md). Widths of 896 or 4,864 leave room to move the weight comparisons while fixing at most 64 input columns. An ordinary attention bank often has multiple consumers of the same activation. This is why the check treats repetitions explicitly.

Under these tests one can specify an affine preference per independent active column. Batch preferences sum them with the multiplicities in the two batches. Independent count rows allow all four pairs. Identical nonzero rows permit only 00 and 11, including at a tie. To combine the choices, interpolate the prescribed transformed columns toward the originals. A full minor of the simultaneous weight and column conditions is nonzero at the original endpoint, so it is nonzero somewhere inside the strict activation region. Solve the linear constraints at such a point. An invertible completion can then be approached along the constraint space so that a determinant is nonzero while preserving all strict comparisons. The linked proof gives rational constructions for rational data. One transform works for a particular joint choice. The [bounded-shear radii](shear.md) need not work for this construction.

* 165 projections permit all four pairs. Three share the same first-layer input with 64 identical active columns. Only 00 and 11 work on these three. The original response test certified 167 projections by minors and used the conditional Gram enclosure for projection 87. The [later basis repair](../shared/shears/deficiency.json) provides an exact alternative at that position. Restricting to the original 167 minors still gives 132 strict gains with both policies feasible and all 56 mixed necessities.
* The independence test matters. Let one batch repeat $e_1$, the other $2e_1$. The A8 candidates for the second double the first here. Every inner change multiplies the second comparison by four relative to the first. Independent counts alone would incorrectly permit mixed choices.
* Verify the rank and word tests on the actual factors. Rank is an existence check within this model. Measuring an optimum by choosing a mask need not construct the inner map.

## Sharp answers at every budget

For each admissible activation pair form the [tiled staircase](../shared/solver.md). Below all initial second coordinates report infeasible. Otherwise choose the smallest first cost among the affordable prefixes in the separate staircases. Its mask is a witness. Every feasible code has an admissible pair and is lower-bounded by the corresponding prefix. A tie can start even when the combined objective does not change. Retain each policy's changes when answering which policies are necessary.

```sh
python3.11 -B ../shared/joint_menu.py 8 middle
python3.11 -B ../shared/joint_menu.py 8 below
```

Supply a rational squared loss or use a named test value. At projection 8 the best weight mask is 1 for all four policies. Batch one prefers bit 1. Batch two prefers bit 0. At the smaller second loss only 10 wins. At the larger loss 11 joins, yet the first optimum stays fixed. This is a one-step value curve with a changing answer to the necessity question. At either unconstrained endpoint a uniform policy can always attain the relevant minimum by copying the relevant bit to the other batch with the weight fixed.

| Comparison with 00 or with a common bit | Count |
|---|---:|
| Lower feasibility threshold | 128 |
| Lower unconstrained first minimum | 124 |
| Gain somewhere counting new feasibility | 152 |
| Strict gain somewhere with 00 feasible | 133 |
| Both uniform choices feasible and mixed necessary somewhere | 21 |
| Mixed necessary somewhere with 00 feasible | 35 |
| Mixed necessary somewhere in the full domain | 56 |
| Mixed necessary at original midpoint | 26 |

The original midpoint is the arithmetic mean of the two efficient second-coordinate endpoints. It coincides with both on 89 projections. Among the 129 improving cases the median relative gain was 0.2678%, with range 0.00719% to 4.70644%. The study includes all projections on the same model and panels. It gives no independent sample of future workloads.

## Charges and verification

The [independent verifier](../reviews/private-data/check.py) reconstructed 672 mathematical policy curves including the excluded assignments, with 2,247 steps total. The six excluded curves account for the difference from 2,241 permitted masks in the [fusion study](fusion.md). There are 564 combined steps and 1,362 marks including midpoints. The original solver charges 8,295 expansions and the proof checks 794,557 nodes. Peak reservation was 3,696 points and recorded peak process memory 916,064 KiB.

Add the original 24.682 s capture, 329.578 s plus 1.935 s setup for the full original measurement including row work, and 77.726 s for the tiled shear study if reproducing all dependencies. Incremental time was 66.688 s including 1.968 s setup. Encoding took 23.929 s, eligibility 1.206 s, verification 1.226 s, additional costs 30.677 s, assembly 7.034 s, and solving and checking 0.039 s. Charge publication, readback, the later alternate rank proof and any actual transform construction separately. The offline audits check the recorded numbers and code. They did not regenerate the raw factors. [Resource totals](resources.md) include guarded interruptions.
