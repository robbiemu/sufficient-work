# Independent review of the frozen ablation and native replay

At revision `c3e7a2e92e588482f7be78c79c4c92c814156fdd`, spectral rolling was the unique lowest-traffic policy certifying all 4,368 development heads. Repricing every line item and capacity from the page lengths, mask bits, positions and strides reproduced all 56 layer ledgers and 728 group calls per arm. The complete reader cost 9,313,892,480 B. The three rolling arms changed that cost by −294,596,352 B for plain rows, −243,575,168 B for centered rows and −341,497,728 B for spectral. The three tile-local arms omitted zero refinement bytes. [Independent totals](development-audit.json) · [Ledger reconstruction](audit_development.py)

## Which error bound the gate establishes

For a tile with nonnegative true weights, weighting upper row-residual norms by upper weights bounds the norm of the error sum by the triangle inequality. This applies both to the plain coarse vectors and to the coarse vectors corrected by their stored center. For the spectral gate, subtracting the exact mean residual makes the rows sum to zero. The weight mean can then be subtracted from every weight in the centered term. The coarse numerator error is at most tile mass times the stored center-error bound plus weight dispersion times the centered matrix's operator-norm bound. All sharing heads must pass before one physical refinement is omitted.

The local test uses the tile's own lower mass and original-value energy. The rolling test uses the processed prefix's lower mass and energy, including the exact suffix, and carries forward already incurred error. A full tile adds its certified row residual. Binary16 storage can loosen those quantities. The final gate bounds the actual output after the score intervals, numerator rounding and returned quotient residual are included. Dividing that numerator bound by a lower bound on the square root of original mass times original energy gives the error relative to original weighted RMS. The complete route transfers its arithmetic bound using the encoder's per-row 4.9% contract and the resulting factor of 1.049 on coded RMS.

On PG-19 development layer 0, group 0, offset 16, exact BF16 dot products and 55-digit Decimal weights reproduced all six masks across 255 tiles. Plain, centered-row and spectral rolling omitted 55, 51 and 69 respectively. The three serialized certificate hashes and all seven emitted-vector hashes matched. The Decimal original-value target satisfied every emitted head's stored bound. [Development replay](development-replay.json)

## Native physical and numerical checks

| Native history | Layer, group, offset | Phase | Sharing heads | Sealed tiles | Refinements omitted |
| --- | ---: | --- | ---: | ---: | ---: |
| [Qwen2.5-1.5B PG-19 16K](qwen2-16k-replay.json) | 4, 1, 127 | First seal | 6 | 125 | 56 |
| [Qwen2.5-1.5B RULER 16K](qwen2-ruler-16k-replay.json) | 3, 0, 255 | Second seal | 6 | 126 | 107 |
| [Qwen3-0.6B PG-19 32K](qwen3-32k-replay.json) | 10, 5, 16 | Warm | 2 | 252 | 149 |
| [Qwen3-0.6B PG-19 32K](qwen3-32k-tagged-replay.json) | 0, 3, 0 | Cold | 2 | 252 | 54 |
| [SmolLM3-3B PG-19 64K](smollm3-64k-replay.json) | 11, 3, 383 | Third seal | 4 | 511 | 308 |

The archived one-tile reader agreed with the frozen masks, emitted binary64 vectors, directed bounds and query read charges at all five calls. Exact-integer dots followed by 55-digit Decimal attention independently reproduced the 1,266 native tile decisions and checked both returned vectors for all 20 heads. Exact rational checks on three tiles in each of six native and development calls verified the directional row fields, centroids and Gram-matrix bounds. These calls cover each group geometry and all three seal offsets. The six-arm development replay also checks the other five candidate outputs. [Physical decoder and numerical checks](audit_native.py)

The complete control was serialized with one tagged offset per tile and reopened from its chosen bytes. Address alignment leaves space for the format and compression flags. An uncompressed first bank carries its lengths in its row tags, and a compressed bank has a length stamp. In the Qwen3 cold check, 50 tiles chose original interleaved bytes, 198 chose separately framed banks and four chose the joined restart. Every full decode equaled the archived full values bit for bit. At seals the old-directory read is priced at the new aligned directory length. The split directory grows one 128-B line on the second seal of each native history. This conservatively adds 128 B per layer/group compared with reading the old-sized directory. Both readers use the same convention.

The all-zero fixture triggered a charged 41,472-B complete read for each mixed policy and returned zero. The common-score fixture recovered a dense attention weight of 0.9976743679 via exact-score retry. In the 192-row terminal fixture, all seven arms reported `excess pressure` after recovery and emitted no vector. The complete stream read 41,600 B on the first attempt and 66,432 B on the exact-score retry. These are conditional CPU binary64 certificates for fixed original BF16 operands. The modeled line counts exclude codec computation, implementation scratch, device scheduling and accumulated error across subsequent model decisions. [Retry witnesses](retry-audit.json) · [Physical retry replay](audit_retries.py)

## Signed-key index frontier

At SmolLM3 PG-19 64K, layer 17, group 0, offset 383, 65,408 keys were sealed and 64 remained in the raw tail. Recomputing the stopping predicates directly from the sets at each level and independently evaluating the BF16 scores reproduced 317 primary first-entry rows. An independent draw at the realized levels has expectation 308.969. The signed selective reader took 4,534,272 B, including 3,528,448 fixed bytes and 7,858 distinct additional 128-B lines. The full signed reader took 10,854,144 B. Both figures price keys only. [Direct stop and tree check](index-smollm3-64k-audit.json) · [Literal signed-byte address ledger](index-smollm3-64k-frontier.json)

Two separate cap measurements illustrate the remaining index cost. The chronological boxes proposed 62,118 rows and read 8,167 headers costing 4,181,504 B. With that header charge, the 317 ideal hits and the raw suffix, there is room for 996 more raw key rows while remaining strictly below the selective reader. One further row ties its cost. Half-logit bands grouped by the first query and bounded by coordinate boxes proposed 65,406 rows. These are descriptive results at sampled calls. A second endpoint check on Qwen2.5 RULER 16K also reproduced all three seeds' Li and Bennett stops, all 11 fixed-level expectations and both freely pivoted tree footprints. [RULER endpoint](index-ruler-16k-audit.json) · [Index check](audit_index_sample.py) · [Signed and band checks](audit_index_frontier.py)

The initial index protocol named Qwen3-1.7B. The captured and hashed checkpoint for the Qwen3 results was Qwen3-0.6B, with two query heads per KV head.

## Reproduction

Use Python 3.12 and NumPy 2.5.5 with the pinned repository sources. For a recapture, set NATIVE_RAW to `$STAGED/raw` after verifying and staging it with the published manifests. The driver needs the native cases `qwen2-pg19-16384`, `qwen2-ruler-16384`, `qwen3-pg19-32768` and `smollm3-pg19-65536`. Pass the all-layer development capture root, the holdout ledger directory and the index directory containing `rows`, `paid_signed`, `margin` and `bands`. The driver compares every regenerated receipt against the included reference. Repricing the development arm totals alone needs only the committed packet and the Python standard library. [Verified recapture staging](../capture/README.md#stage-a-verified-recapture) · [Replay driver](reproduce.py)

```sh
rtk proxy "$PYTHON" -B reproduce.py "$REPO" "$NATIVE_RAW" "$DEVELOPMENT_RAW" "$HOLDOUT" "$INDEX" "$OUTPUT_DIR"
rtk proxy "$PYTHON" -B audit_development.py "$REPO/artifacts/kv-cache-reuse/rolling-generalization" "$OUTPUT_DIR/development-audit.json"
```
