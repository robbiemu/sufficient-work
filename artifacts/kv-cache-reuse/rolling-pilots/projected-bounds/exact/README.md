# Phase-trained signed projection cells on the two 64K queries

This page describes the frozen initial prototype on the authenticated operands. The reviewed range checks and the dense completion fixture live in the [checked packet](checked/README.md).

A single bank of 128 calibrated directions supports a 32-byte code for each native key row. The query pays for the packed codes, the calibrated bank, the page ranges, and the exact keys it reveals. At SmolLM3 PG-19 64K layer 17 group 0, the direct BF16 version reduces key reads by 306,688 B at cold and 569,344 B at seal against the frozen split-prefix reader. Every pool row's code is opened on both calls. This establishes a leaf backing for these two calls. The measured discovery pass grows linearly in the number of sealed rows.

| Paired measure | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Direct raw K query, B | 3,303,296 | 2,848,896 |
| Same exact reveal addresses on the signed backing, B | 5,653,120 | 4,184,832 |
| Frozen split-prefix K, B | 3,609,984 | 3,418,240 |
| Frozen signed-selective K, B | 4,611,840 | 4,534,272 |
| Code lines, B | 2,080,768 | 2,093,056 |
| Page range and error-radius lines, B | 261,120 | 262,656 |
| Basis, bit widths and raw range lines, B | 33,408 | 33,408 |
| Blocks with 16 code records | 4,064 | 4,088 |
| Individual code records | 65,024 | 65,408 |
| Distinct exact pool keys revealed | 3,560 | 1,732 |
| Exact sealed keys bought for pivot | 5 | 11 |
| Common sample and suffix V, B | 148,224 | 97,536 |
| Common norm, B | 128 | 128 |

The addressed reader earns levels 39/39/31/38 and 32/36/32/43 from its paid inputs. The funded pivot winners are [0,0,0,0] and [0,0,65457,0]. The transcript, per-head hit and heavy lists, and all 1,024 FP32 words agree with the frozen receipts. An exact integer comparison after retrieval checks 521,728 pool row/head inequalities against the final published cell bounds, including score signs and the factor of 1/√128. [Exact replay receipt](physical-ext-256.json)

## Publication and bound

The trainer de-rotates the four captured query heads in five independent traces and transports these directions to two scheduled phases, positions 65,088 and 65,471. It pools both phases into one basis. Page-centered key covariance and the bit allocation use the independent RULER 64K capture. The test PG-19 64K query words enter the reader only. The published integer basis uses step 2⁻⁹. The phase transport is a training operation. The serving proof uses the integer basis actually stored.

For native key k, let x = Bk. Each page publishes signed lower and upper ranges in x at step 2⁻⁶. A predeclared bit allocation divides each coordinate range into dyadic cells. A row's code records the cell index in every coordinate. Zero-bit coordinates use their whole page range. The total is 256 bits per row. A 128-row page publishes one FP16 upper radius R for the normalized cell error t of every row in that page. If a cell has midpoint c and halfwidth s, then x = c + s ⊙ t, with |tᵢ| ≤ 1 and ∑tᵢ² ≤ R². Collapsed coordinate ranges have exact cell coordinates. The radius comes from the native key words at publication.

The query proposes dyadic coefficients β and checks the exact identity q = Bᵀβ + ε. The small signed remainder ε is capped against the published global native coordinate ranges. Write wᵢ = |βᵢ|sᵢ. For any η > 0 the cell error satisfies

```text
β · (x − c) ≤ ηR² + Σᵢ ψ(wᵢ, η)

ψ(w, η) = w²/(4η) if w ≤ 2η, and w − η otherwise.
```

This follows by maximizing wᵢ|tᵢ| − ηtᵢ² on [0,1]. Bisection proposes η, and the reader evaluates the corresponding upper bound outward. It chooses the smaller of this result and the signed cell box cap. For two unit halfwidths, β = (1,−1) and R = 1, the box allowance is two. The joint bound gives √2. The direction of the coefficient changes the maximizing signs and leaves the norm restriction intact.

The page cap uses the signed axis ranges. The best-first exact pivot opens page records and addressed code blocks, then buys exact keys whose individual caps still permit the pivot. The sampler uses the original chronological tape and exact BF16 operands on proposals. One block buys all 16 code records on their aligned lines. Coarse page caps still cause a dense code pass in these two calls. The test contracts a compact exact reveal set behind that pass.

The added retained sidecar is 2,375,296 B and 2,389,120 B, including the shared bank. Exact raw sealed-key backing retains 16,646,144 B and 16,744,448 B. A standalone cold build rereads 16,646,144 raw K bytes. Fused construction can use the incoming words. Its cold sidecar line publication is 2,375,296 B. Each seal takes another 32,768 incoming key bytes and writes 4,096 code bytes and 640 page line bytes. A page-stream append can reread one partially filled 128-byte line. The global raw rails write an additional 512 B when they change, which occurs twice in the tested three seals. The phase bank and allocation are reused for all three seals. Width is fixed at 128, with 514 page-record bytes per 128 rows and 32 code bytes per resolver row. The Python replay separately verifies this accounting. Native device latency, timing percentiles, and out-of-band layouts remain open. The checked implementation enforces arithmetic budgets before issuing a cap.

## Coarse page grant and directional LP controls

Using exact live page maxima as an explicit grant while retaining the paid row code backing opens 1,761 and 749 code blocks. The lookup is priced at 16,256 B and 16,384 B, and the screen still pays every original page range line. Direct K becomes 1,832,704 B and 996,480 B. That leaves 1,777,280 B and 2,421,760 B below split for computing the coarse caps. The cold signed-address variant exceeds split by 7,936 B at zero slack. The seal signed-address variant crosses at 4.0888671875–4.08984375 added logits. This is a terminal address screen with the earned stops and matched tape supplied. Maxima computation is unpriced.

The calibration-only regional LP uses signed projection slabs and completes an approximate nonnegative dual with an exact signed lattice remainder on the coordinate rails. At rank 16 with 32 extra learned directions, the fully paid complement lifts direct K to 16,502,016 B and 14,455,424 B. The exact outside-span support grant instead gives 2,077,312 B and 1,614,720 B with acquired rank records. A rank-8 LP plus row-associated projections with the outside-span support granted gives 989,312 B and 827,648 B direct. These receipts supply the original terminal stops. They do not charge a source for the granted current-direction support. [Rank-16 directional LP](polytope16-np255.json) · [Rank-8 directional LP](polytope8-np255.json)

## Fresh replay

Run from the native-buckets research worktree containing the archived bound-slack, native-buckets, split-prefix, and directed-sampled-output receipts. Use assertion-enabled Python 3.12.10 with NumPy 2.5.5. Set `SCRATCH` to this directory, `OUT` to a writable fresh directory, `RAW` to the verified SmolLM3 raw directory, `CONFIG` to the checkpoint's pinned config, `PACKET` to the repository's bound-slack directory, and `PYTHON` to the interpreter. The config hash is verified against the capture manifest. The packed replay requires NumPy. The directional LP screen additionally requires SciPy 1.15.3. If SciPy is installed separately, set `K_SCIPY_PATH` to its site-packages directory.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export K_BOUND_EXACT="$PACKET/exact" K_SMOLLM3_CONFIG="$CONFIG"
rtk proxy "$PYTHON" -B "$SCRATCH/physical_rows.py" "$RAW" "$OUT/physical-ext-256.json" --basis external-ends --bits 256
rtk proxy cmp "$OUT/physical-ext-256.json" "$SCRATCH/physical-ext-256.json"
~~~

Audit the paid-address union, including line alignment and phase reuse, the signed dyadic remainder and midpoint, the outward ball support and score comparison, and every original FP32 word. The byte comparison is on the two named development endpoints. A coarse grant and a terminal screen are independent from the physical addressed reader's own decisions.
