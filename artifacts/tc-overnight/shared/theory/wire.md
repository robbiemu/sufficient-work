# A transfer ceiling and two product errors

Use the [registered products](../../plans/shared.md), [activation menus](../../plans/private-menus.md) and [transfer protocol](../../plans/low-bits.md). For each permitted **pair** of activation recipes, freeze their actual activation words. On each 64-row group $i$ the encoder may choose one of two W4 recipes $j$. The decision is shared across both products. The triples
$$
                (\ell_{ij}, b_{ij}, a_{ij})
$$
are the number of unpadded bits for low words and their side information, second squared product error and first squared product error. All are nonnegative. The errors here are integers in a common exact unit for that projection, even when activation scales differ. Disjoint row groups give genuinely additive losses and lengths. In particular a 16-weight block consumes 50, 54, 57 or 66 bits when there are zero, one, two or more exceptions. A fixed decoder and dimensions are preinstalled.

With $m$ output rows and inner width $k$, convert the **total** length $z$ to weight bytes
$$
             C(z)=1+2m+\min\{mk/2,\lceil z/8\rceil\}.
$$
The byte selects low-word delivery or direct W4. The $2m$ bytes are the scales. The minimum uses the direct body in a tie. The activation payload on a link carrying all three factors adds $64(k+2)$ bytes for these measurements. It is independent of the chosen arm and mask. There is no free side message for clipping or choice of book. Actual codes and scales are transmitted. The stored mask indices help the encoder and are charged separately. This is a **lossless transfer** problem for fixed quantized words. It does not reduce the size of unpacked W4A8 computation.

## Lower bound, construction and sharp rate

For one arm start with the singleton $(0,0,0)$. Add each of the two triples of the next group to each retained tuple, retaining one mask for each distinct componentwise minimal result. A dominated prefix cannot improve any completed objective since the same suffix is available. This proves by induction that every possible tuple is weakly dominated by one saved tuple, itself attained by its mask. Monotonicity of $C$ permits applying the byte map at the end. Prune again because padding and the direct ceiling can turn strict comparisons into ties. For the multi-arm case take the union of the final arm answers and prune. Do not combine parts of different activation arms.

Given weight ceiling $L$ and second budget $B$, scan this final list for $c\le L$ and $b\le B$, in consistent units. The smallest $a$ is attained. Any better answer would be dominated by an entry passing the same two tests with no larger first loss, contradicting minimality. An empty list proves infeasibility. This solves every deterministic request for which the precomputation completes. A cap gives no conclusion on a missing arm. In particular a per-draw bound on both constrained coordinates does not benefit from randomizing the first loss.

Now retain the nondominated **pairs** $(b,a)$ ignoring $c$. For each such pair let $c_*(b,a)$ be the least bytes of any of its witnesses. The least rate preserving **every** first-loss optimum at its original second budget is
$$
                L_*=\max_{(b,a)} c_*(b,a).
$$
Sufficiency follows by using those witnesses. For necessity query exactly $B=b$. A cheaper witness with smaller second loss and the same first loss would dominate the pair, so an equal answer requires the pair itself. This also covers singleton frontiers. Pruning triples preserves these cheapest witnesses. In particular the least rate for the whole curve can be smaller than the least rate covering every mask.

For a small example consider attainable triples $(5,0,3),(7,1,1),(6,1,1),(9,2,4)$ already expressed in bytes. A six-byte ceiling preserves all answers. Five bytes still serve every nonnegative second budget but miss the improvement at one. Four bytes give no feasible answer. Charging every mask would instead require nine.

## Work and verification

[Implementation](../wire.py) · [Worker](../measure_wire.py) · [Study plan and limits](../../plans/wire-frontier.md) · [Offline verifier](../wire_report.py)

For $h$ retained prefixes the next expansion has $2h$ rows. The main sweep sorts by length and keeps a decreasing envelope over the second coordinate using bisect and array splicing. Splicing costs up to linear time per accepted point, so this implementation can take quadratic time per pass. The independent sweep sorts by second loss and maintains prefix minimum lengths over ranks of first loss in a binary indexed tree, with logarithmic operations. Both reduce exact ties by witness ID. The comparison is of retained sets at each prefix. Exhaustive enumeration through 14 groups compares the triples after payment, where different optimal masks can survive a tie. The worker keeps previous arm summaries, input arrays, old and new rows, sort and verification workspace and the compressed offline indices. The retained limit alone would understate memory. The state count can grow exponentially.

A saved tag contains the two arm bits and $m/64$ clipping bits, padded to whole bytes, then compressed offline. [Queries](../wire.py) unpack that index and recompute the triples from costs before scanning. This takes $O(hm/64)$ work for $h$ entries, plus reading the tables and building proposals, and $O(h)$ index space. The measured calibration step includes this verification at creation. A new request requires the decode or a retained decoded index. The [word builder and transfer check](../measure_low_bits.py) measures actual packing and decoding on the original four recipes per projection. The exact length checks for other recipes use the additive format rule. They do not time a transmission or establish a faster inference kernel.
