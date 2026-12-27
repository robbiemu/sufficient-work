# The sparse-product development result and fallback rule

26 December 2026, 00:22 UTC. Only the designated layers 0 and 12 have been measured. On all 14 development projections the median of nine packed dense contractions beats the median of each sparse method. Even the smallest fraction of changed activation codes, 1,770 of 311,296 on the layer-zero down projection, loses. The small contraction time is usually dwarfed by source handling and exact checks. We have no evidence of a positive crossover.

For the [frozen comparison](clipping-clock.md), [try activation correction](../calibration/clip-choice.json) when at most one code in 400 changes. Otherwise try the same cutoff on the weights, else use the stacked dense product. This is a deliberately conservative stress test for unseen extreme sparsity, outside the support seen in development. The rule may always fall back. In that case its counting cost is pure overhead. Keep the full direct baseline and both rotations. Report product decisions, realized speed with checks, and the clock through packet creation even if unfavorable. No inferred benefit on unobserved shapes. Do not change this rule after looking at comparison results.

A subsequent engineering study may examine a cheaper exact original-product certificate. Keep its measurements separate. It must not choose options for this test.
