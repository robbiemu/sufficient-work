# Independent review of the two-batch loss packets

**Verdict.** The [packing census](../../reports/pack.json) reproduces. All 168 packets preserve both archived objectives exactly on every tile mask. This meets the [C criterion](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) for the [fixed calibration problem](../../plans/shared.md), conditional on the saved row costs. The accounting supports savings in retained calibration bytes. A reduction in total time remains unestablished.

The [review inputs](inputs.sha256) identify the version based on commit 40977a929f31b931c4372f2c9e1d462c6d3c5b1b. The [plan](../../plans/loss-sketch.md) reuses the same 24 blocks and seven maps per block. The two batches each have 32 columns. The W4 row scales use /7 or /8, with one choice per contiguous 64-row tile shared by both products. A8 column scales use /127 and stay fixed across masks. This review covers the [packet construction](../../shared/loss_sketch.py), [measurement](../../shared/pack_study.py) and recorded results. It takes the original arithmetic as input. It does not repeat capture, product evaluation, frontier search or the [information lower bound](../../shared/theory/loss-information.md).

## Evidence of equality

The [independent checker](check.py) imports only the Python standard library. The three measurement logs pin each compressed archive. The clock and census pin the packets. The checker verifies sizes, digests, capture references, the measurement scripts used for costs and curves, and the projection order. It decodes each stream as one little-endian integer, divides out consecutive fields and checks padding, signs, common shifts and width limits. It lifts each archived tick to integer units of $2^{-532}$.

For task $j$ let $E_j$ be the sum at mask zero and $d_{ij}$ the change from switching tile $i$ alone. The checker matches all **4,920** zero and single-switch loss pairs against the original row sums. Squared errors add over disjoint rows, so the value on any mask $S$ is $E_j+\sum_{i\in S}d_{ij}$. Equality of these coefficients preserves feasibility and every tied optimizer at every rational ceiling. Taking expectations preserves the same identity for distributions on whole masks. Cross-tile error terms or mask-dependent activation encoding can break the identity.

All 540 stored deterministic and 382 mean vertices have the stated losses. For each of 214 adjacent mean segments the checker evaluates the supporting linear objective by minimizing it separately on each tile. Both supplied endpoints attain that lower bound. Deterministic completeness relies on the [earlier census check](../census/README.md). The new check uses the saved curves and verifies all six registered requests per projection in both modes. Those slots contain 784 distinct projection and ceiling pairs. Of 2,016 answers, 336 are infeasible and 1,680 feasible, including 79 two-mask mixtures. The latter have a guarantee in expectation.

## Retained storage

| Representation | Total bytes |
| --- | ---: |
| BF16 columns counted once per projection | 31,457,280 |
| BF16 columns counted once per distinct captured bank | 23,199,744 |
| Dimension-only packet bound | 693,432 |
| Signed changes and two offsets | 115,420 |
| Four unsigned costs per tile | 264,994 |
| Deterministic curve with masks | 28,058 |

The capture receipt has 96 distinct bank hashes. Each bank costs $64\cdot 2k$ raw bytes. Even summed over all projections using each bank, the dimension-only bounds fit below that bank's bytes in all 96 cases. The three packet sizes include a 24-byte header, a 32-byte digest and separate byte rounding per stream. The two alternative sizes are calculated from the same exact losses and common shifts as the temporary encodings checked in the replay. Only the signed packets were retained. At position 9, two 102-bit offsets and four 79-bit changes use $56+26+40=122$ bytes, below the shape bound of 595 bytes. The curve uses 108. Only position 59 favors signed storage over the curve, 370 versus 395 bytes.

A curve suffices for budget lookups, with the lower hull supplying mean answers. To see what else can be lost, use one row $W=(7,0)$ and repeat one column $(32\pm1/4,127)$ across both batches, fixing the same sign throughout each instance. These are BF16 inputs. Both banks encode as $(32,127)$ at scale one. The targets are $224\pm7/4$, while the decoded products are 224 and 196. Both instances have the same single-vertex curve at mask zero with both losses 98. Mask one costs $32(28\pm7/4)^2$ per task, either 22,050 or 28,322. The curve alone loses that distinction even with the original weights and coded activations.

## Timing limits

The [transcript](check.txt) checks the [recorded stage totals](../../reports/pack-clock.json). The original capture took 24.682 s and exact table construction 45.045 s, with activation processing repeated per projection. Original tile grouping, reduction and baseline evaluation took 0.06774 s, mean construction 0.00180 s and deterministic merges 0.00150 s. The supplementary 0.41761 s interval includes all three alternatives, loading, checks and other work. Its named stages sum to 0.40519 s.

Packing took 0.01328 s for the sketch, 0.01003 s for the grouped table and 0.00122 s for the curve. Sketch unpacking took 0.00486 s. The coefficient check includes both alternative decodes. Sketch and grouped reductions took 0.00478 s and 0.00308 s. The shared 0.00201 s lookup used already loaded curves. Both witness paths used those same decisions. Sketch checking took 0.01517 s including comparison to saved answer strings. Grouped checking took 0.01066 s in archive ticks. A full query from packed bytes and separate curve-only verification were not timed. These observations leave deployment payload, inference speed, new traffic and the unrestricted encoder problem outside the claim.

## Replay

From the project root with Python 3.11, both supplied replays and the independent transcript matched byte for byte on 3.11.15.

~~~sh
set -o pipefail
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base=artifacts/tc-overnight
review="$base/reviews/pack"
shasum -a 256 -c "$review/inputs.sha256"
(cd "$base" && python3.11 -B shared/pack_study.py | cmp - reports/pack.json)
(cd "$base" && python3.11 -B shared/test_sketch.py | cmp - shared/test_sketch.txt)
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
~~~
