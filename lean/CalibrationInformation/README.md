# Calibration information

[Manuscript](../../drafts/information-cost-of-tiled-calibration.tex) · [PDF](../../drafts/information-cost-of-tiled-calibration.pdf) · [Calibration question](../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) · [Entry point](../CalibrationInformation.lean) · [Axiom audit](../CheckCalibrationInformationAxioms.lean)

What can the reader answer after the original activations have gone? All three quantitative statements now start at the represented matrices. The public data differ across the two lower bounds.

| Domain and service | Result in bits | Main theorem in `CalibrationInformation` |
| --- | --- | --- |
| Any finite BF16 operands, all mask losses, including a short last tile | 83,792 suffice for 4,864 rows, width 896 and two batches of 32 | [`Payload.Native.sufficiency`](Payload/Native.lean), [`Payload.Native.shape`](Payload/Native/Packet.lean) |
| Fixed public weights and encoded inputs with extreme exponents, one optimal mask and its price | 76,622 necessary at that shape and sufficient on the separating family | [`Necessary.necessary_information`, `necessary_width_76622`](Necessary.lean) |
| All BF16 activations with nonzero magnitudes in $[2^{-14},16)$ consistent with the two specified A8 banks | Exactly 15,928 for all losses or one priced mask, 15,559 for the value alone | [`Normal.fixed_bank`](Normal.lean) |

The gap between the two universal bounds spans two services. The 369-bit price of labels is exact on the specified normal-scale bank. Neither comparison measures the time to build or search a table.

## Reader and representation

An entry belongs to exactly one output tile. Its owner selects the bit controlling its squared residual. This gives an additive table, with the empty mask and singleton masks determining all coefficients. Losses and budgets use exact rationals. The first coordinate of the ordered pair in Lean is the second loss, the budgeted quantity. The next coordinate is the first loss. A switch contributes the pair `(price, -gain)`. The reader accepts equality at the ceiling and returns infeasibility when no mask is affordable. [Disjoint tiles](DisjointTiles.lean) · [Table](Table.lean) · [Reader contract](Budget.lean) · [Complete scan](ExactReader.lean)

The [format](Necessary/Format.lean) represents finite BF16 words by sign, exponent and fraction. It defines nearest-even integer rounding, binary16 scale words by binade, clamping, zero rows and signed W4/A8 codes. The proof takes those mathematical definitions as the quantizer. Its [integer field bridge](Payload/Native/Fields.lean) tracks the BF16 unit $2^{-133}$ and scale tick $2^{-24}$. [Dot products](Payload/Native/Cell.lean) and [squared residuals](Payload/Native/Residual.lean) connect the fields to the loss. A tile change in units of $2^{-313}$ becomes an integer multiple of $2^{219}$ on the baseline lattice of $2^{-532}$. The [packet](Payload/Native/Packet.lean) uses one 1,084-bit unsigned field and 76 biased signed fields of 537 bits per task at the example shape, before framing. [`physical_loss`, `tie_agreement` and `optimize_serves`](Payload/Native.lean) prove the real loss identity, agreement under a common deterministic choice and correctness for any complete mask order.

## Proof in paper order

### Lemma 2 and Theorem 3

| Step | Declaration and evidence |
| --- | --- |
| Find the first ceiling for each count. A run of equal pairs has a forced end mask even when intermediate masks are nonnested. At a run end, removing a chosen tile gives the preceding minimum in its own table. Compare this with the same deletion in a second table sharing all replies, then interchange tables. | [`Necessary.priced_identifies`](Necessary/Recovery.lean) uses strict increase of second cost under inclusion and strict separation by count **only on first gain**. [Ordered masks](OrderedMasks.lean) · [Tie examples](../../artifacts/tc-followup/reviews/price-challenge/ties.md) |
| Under the strict spread bound and a positive number of tiles, round the improvement divided by mean gain to recover the count. The first thresholds reveal the sorted pairs with repetitions. | [`Value.countRecovery_of_spread`](Value/Rounding.lean), [`Value.first_count_threshold`](Value/Thresholds.lean), [`Value.identifies_sorted_pairs`, `Value.replies_overlap_iff`](Value/SortedPairs.lean) |
| Encode five independent words per tile and task, a permutation and two independent four-square offsets. Realize the same public weight choices and A8 encodings throughout. | [`Necessary.tile_gain`](Necessary/Tile.lean), [`OffsetFields.squared_offset`](Necessary/Offset.lean), [`Sparse.full_channel`](Necessary/Physical.lean), [`real_loss_exact`](Necessary/RealLoss.lean) · [Construction](../../artifacts/tc-overnight/shared/theory/loss-information.md) |
| Recover the choices, separate with finitely many queries and bound fixed, prefix-free and pointwise zero-error packets for $1\le g\le128$, $k\ge6g+88$. | [Channel](Necessary/Channel.lean), [`necessary_width`, `necessary_prefix_width`](Necessary.lean), [`ExactFamily.zero_error_bound`](Necessary/Services.lean) |
| With first words fixed at zero, freeing the first offset adds exactly 1,038 bits to a priced witness and none to a mask alone. | [Longest prefix and forced masks](Necessary/Subfamily/Prefixes.lean) and [`Necessary.Subfamily.first_offset_release`](Necessary/Subfamily.lean). The whole normal bank's mask-only width is open. |

### Theorem 4

The two numbers in [`Normal.fixed_bank`](Normal.lean) have **no site, capacity, separation or input-realizability premises**. The following links use the namespace `CalibrationInformation.Normal`.

| Step | Declaration and evidence |
| --- | --- |
| Identify the bounded BF16 input domain, including ties at A8 cell boundaries. Prove exact real losses on that domain. | [`rational_consistent_iff`](Normal/Bank/Domain.lean), [`table_physical_losses`](Normal/Bank.lean), [`physical_bijection`, `record_real`](Normal.lean) · [Public construction](../../artifacts/tc-followup/normal-bits/construction.md) |
| Derive the public spread bounds. Recover the whole table, or the pairs up to a common permutation. | [`separated`](Normal/Upper/Constants.lean), [`recovers`](Normal/Readers/Recovery.lean), [`assemble_injective`](Normal/Readers/Tables.lean) |
| Correct a common rounding residual with private words. One maximal digit locates the shift and label. | [`Lower.round_common`](Normal/Lower/Rounding.lean), [`allocate`](Normal/Lower/Allocation.lean), [`draw_consistent`, `draw_gain`](Normal/Lower/Words.lean), [Gain labels](GainWords.lean) |
| At fixed gains start with a four-square interval. Join 513 aligned origins, allowing movement in both directions. Average the signed endpoint change over shifts and private words. | [`Lower.earlyInterval`](Normal/Lower/Early.lean), [`energy_jump`](Normal/Lower/Jumps.lean), [`endpointMean`](Normal/Lower/Mean.lean), [`remainder_difference`](Normal/Lower/Remainder.lean), [`endpoint_energy_mean`](Normal/Lower/EndpointEnergy.lean), [`paths`](Normal/Lower/Paths.lean) |
| Count sites on average across distinct vectors and take the product of two independent tasks. The value reader can lose at most a factor of $76!$. | [`Lower.many_of_paths`](Normal/Lower/CountPaths.lean), [`many`](Normal/Lower.lean), [integer comparisons](NormalBankCount.lean), [permutation argument](Value/Packets.lean) · [Corrected calculation](../../artifacts/tc-followup/reviews/value-bit-recheck/review.md) |
| Cover all physical tables with public bins. Each candidate plane bounds the physical rectangle. Selection affects only the size. Check a full tick of mass even on words with no physical preimage. | [`Upper.enclosing`](Normal/Upper/Enclosing.lean), [`plane_bounds`](Normal/Upper/Planes.lean), [plane selection](Normal/Upper/Selection.lean), [`full_tick_in_bins`](Normal/Upper/Numerics.lean), [`prefix_room`](Normal/Upper/Sites.lean) |
| Count labelled and nondecreasing words, including repeats. Derive both capacity inequalities and construct readers by embedding the finite table sets into packet indices. | [`Upper.labelled_moments`](Normal/Upper/Labelled.lean), [`ordered_moments`](Normal/Upper/Ordered.lean), [`book_covers`, `book_card`](Normal/Upper/Library.lean), [`books`](Normal/Upper.lean), [fixed-length encoders](Normal/Readers/Upper.lean) |
| Intersect pointwise good events on finite separating queries. Padding an at-most-$k$ prefix-free code gives an injection at length $k$. | [Services](Normal/Readers/Services.lean), [`Service.finite_queries`](Normal/Readers/Sources.lean), [`zeroError_lower`](Normal/Readers/Converse.lean), [`exact_width`](Normal/Readers.lean) |

In units of the repeated-row factor, the initial interval contributes 1,199. The common and private averages contribute at least 7,057.383 and 251.730 before a deduction of 27. The proof uses the resulting aggregate bound of 8,481. Individual intervals can be shorter. For the value service the decisive ratio exceeds 1.0053515, so the correction for repeated high rows matters. The upper product bounds are strictly below 0.957120 and 0.610393 times the respective powers of two. [Lower arithmetic](Normal/Lower/TotalMean.lean) · [Upper arithmetic](Normal/Upper/Numerics.lean)

The theorem concerns the number of retained bits. The finite embeddings need no hidden per-source information. Lean checks the cardinalities and the room at every rounded prefix. The [archived executable codec](../../artifacts/tc-followup/codec/README.md), its binary search, byte packing, hardware floating point and [trained-model timing receipts](../../artifacts/tc-followup/reports/calibration.md) have separate evidence. The mathematical model begins with the quantizer definitions.

## A boundary of the guarantee

The envelope for original activations is a separate promise. Take task 0, column 0 of the zero-word, zero-root source. Its coordinate 584 starts at $2^{-14}$. Make two copies, setting that entry to zero in one and to $2^{-133}$ in the other. Both give scale 0x0f7f and exactly the same 896 A8 codes. Only the zero variant is in the permitted range. The tile-0 gain changes by $31{,}438{,}977\cdot2^{-195}$, a nonintegral number of $2^{-83}$ ticks. Thus the gain lattice in the proof cannot simply be reused for unrestricted BF16 sources with the same public data. This example gives no new optimum on that larger domain.

[Lean boundary cases](Boundary.lean) check the scalar exclusion and equal code, the 32 entries of a one-row final tile, both signed zeros, midpoint parity, and scale saturation. The [Python replay](reference.py) independently checks the two full public columns and the gain change by exact arithmetic.

## Build and replay

This edition uses Lean and Mathlib 4.36.0 and Python 3.11.15. The archived constructor uses strict zip. The repository manifest pins Mathlib to `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. The [calibration report at e85be964](https://github.com/robbiemu/sufficient-work/blob/e85be96422dd9fd5492f8dcf40a97f9f6d93cd09/artifacts/tc-followup/reports/calibration.md) has SHA-256 `3d838ba236a9a4958870a70bae05d12f15087a243e6cf4ce8585bd52dd51c91d`. [Entry point](../CalibrationInformation.lean) · [Manuscript Lake configuration](../tc-manuscripts.toml) · [Axiom audit](../CheckCalibrationInformationAxioms.lean)

Run from the repository root in a shell with `pipefail` support.

```sh
cd lean
set -o pipefail
lake -f tc-manuscripts.toml --wfail build CalibrationInformation ManuscriptAudit
lake -f tc-manuscripts.toml env lean -DwarningAsError=true CheckCalibrationInformationAxioms.lean
printf '%s\n' 'import CalibrationInformation' '#eval CalibrationInformation.ExactReplay.emit' |
  lake -f tc-manuscripts.toml env lean --stdin |
  python3.11 -B CalibrationInformation/reference.py
printf '%s\n' 'import CalibrationInformation' '#eval CalibrationInformation.Normal.BankReplay.emit' |
  lake -f tc-manuscripts.toml env lean --stdin |
  python3.11 -B CalibrationInformation/reference.py --bank
```

The clean project build passed. Its audit covered 2,807 declarations across 147 source modules. The dependency allowlist is `propext`, `Classical.choice` and `Quot.sound`. The proof uses kernel reduction for the large integer comparisons. Computed plane choices propose indices in a public list. The kernel checks the bounds for the resulting choices. No correctness assumption about the search or about external data is needed. [Audit implementation](../ManuscriptAudit.lean)

Python directly enumerated the eight masks in each three-tile example and matched all 11 Lean replies. At budgets 16 and 17 in the report example, the returned masks have binary encodings 3 and 6 and first losses 11 and 10. In the identical-pair example, successive optima can be `{0}` and `{1,2}`. In the boundary example, either of those masks is optimal at the same inclusive ceiling 3. This last case exhibits the role of strict count separation. [Lean fixtures](ExactReplay.lean) · [Python reference](reference.py) · [Archived examples](../../artifacts/tc-followup/reviews/price-challenge/ties.md)

The [bank replay](Normal/BankReplay.lean) emits 109,577 records. Python rebuilds the row multiplicities, sparse weights, decoded products and cell endpoints from the [public construction](../../artifacts/tc-followup/normal-bits/construction.py). All records matched. This binds the bank used in the proof to the archived instance. The replay does not enumerate every hidden input. The bijection and universal bounds above cover that domain.
