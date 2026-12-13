# Frozen evaluation design

This design was written before generating the query panels or running the reader. All fixtures are synthetic. No trace from a decoder is available for this comparison.

Use one published order throughout. Set the scalar anchor to the first key coordinate, project along the public all-ones vector, and sort by the scalar anchor, exact sum of key coordinates, then original row ID. Spend one exact signed checkpoint every 64 ranks. Store a dyadic residual box down to 64 ranks. Use a physical score-width cutoff of 1/32, rank tolerance 1/16384, and the existing exact 0.039 dense-weighted-RMS test. Switch to the paid dense branch when buying one more distinct original key for the attempted reader would exceed the larger of 256 and one eighth of the prefix length. Count reference keys toward this limit. Index and source acquisitions made while choosing that branch remain chargeable.

## Keys and values

1. Reuse the original shuffled, full-affine-rank cycling-axis BF16 fixture at 4,096, 16,384 and 65,536 rows. This permits a matched comparison to the independently reviewed monotone reader.
2. At each of the same three sizes, generate a second path with native positive BF16 scalar anchors spanning the 512-word interval starting at 0x3c80. Give coordinates 1 through 127 independent descriptor offsets drawn uniformly from −1, 0, +1 BF16 ordinals around the anchor. At every 503rd rank after the first 129, use an independent randomly signed 16-ordinal offset on one non-anchor coordinate. Force the first 129 unshuffled keys to be one constant vector and its 128 independent single-coordinate next-word perturbations. Use NumPy PCG64 with seed 41041 for noise, and seed 52000 plus size for the independent physical permutation. Use independent signed values, a two-level signal, and four rare signed 64-valued entries, following the first fixture's unshuffled value pattern with seed 61001.
3. At 4,096 rows use an isotropic control with independent signed quarter-integer coordinates from −2 through 2, forcing a zero origin and 128 coordinate-unit keys to establish affine rank. Use seed 73001. Reuse the independent second fixture's values.

## Queries and controls

The writer receives only rows and the fixed order. After publication, form 12 native queries using NumPy PCG64 seed 80587. Draw the sign of every coordinate independently and uniformly; draw its magnitude independently from 1/2, 3/4, 1, 5/4, 3/2 and 7/4. Draw fresh four-head groups in fixed order at scales 1, 8 and 64. Reuse the identical 12 vectors on all families and sizes. No tuning, rejection or choosing among orderings based on held-out outputs.

On every group price the actual new and previous monotone readers with in-call retention, and compare with a dense read of the same original K/V. Report individual branches and cold costs. Check the actual returned FP32 words against directed original dense arithmetic. Include the original four deliberate monotone queries at 65,536 rows as a separately labeled control. Record the index and the writer costs, including actual binary carries and previously published directories. Preserve failure cases, cancellation, small or zero value energy, wide queries, and version stability separately. The counts are 128-byte backing lines. They do not measure latency.
