# Exact reuse during growing Qwen decode

Two pinned Qwen2.5-1.5B-Instruct continuations each use the first 960 tokens of a public evaluation input, PG-19 book 26239 and RULER multikey seed 40. The decoder processes three cached prefill chunks of 384, 384 and 192 rows, then consumes 385 tokens selected by greedy argmax in single-token forwards. The capture taps native pre-RoPE K before rotation, K after insertion into the live cache, and V. It verifies that the observed append stream equals the final native K/V cache. The input lengths in the prompt IDs identify the source prompts. Each experimental trace has 1,345 rows. [Prompt pins](../../rekv-engineering/panel/pins/middle-manifest.json) · [Native capture](capture.py) · [Evidence](evidence.json.gz)

## Whole-row equality

Each row contains both KV heads. K and V each have 256 BF16 words per row. Joint rows concatenate the pre-RoPE K and V words in that order. Equality uses the full little-endian BF16 words, including the sign of zero. The receipt contains hashes and distinct counts for each complete operand and distinct counts for the prefill, decode and final sealed spans. It also records per-head counts and separate post-RoPE K hashes. All captured post-RoPE K words match the existing position-dependent BF16 reconstruction.

| Prompt | Layer | Distinct K pre-RoPE | Distinct V | Distinct joint rows | Distinct K post-RoPE |
| --- | --- | ---: | ---: | ---: | ---: |
| PG-19 | 0 | 544 | 545 | 545 | 1,345 |
| RULER | 0 | 447 | 449 | 457 | 1,345 |
| Each prompt | Each of 1, 2, 4, 8, 13 and 27 | 1,345 | 1,345 | 1,345 | 1,345 |

## Repeated seals

The layer-zero writer consumes the captured operands as they arrive in chronological order. It places actual post-RoPE K and V in a circular raw tail and stages the observed pre-RoPE K and token ID for sealing. At 192 raw rows it seals the oldest 128, leaving 64 in the raw tail. A fixed open-addressed table looks up the token and a SHA-256 prefix of the observed prototype. Full prototype comparison on tag and token matches keeps the lookup exact. A new class appends its 1,024-byte prototype and token ID, including same-token numerical variants. Each seal appends 128 chronological 16-bit class IDs. Published readers use the header, class IDs, row positions, prototype data and raw tail.

There were seven prefill seals and three decode-triggered seals per input. At the first decode seal, the 128 sealed rows included the last 64 prefill rows and the first 64 decode rows. Of the 320 generated rows sealed by the end, 268 PG-19 rows and 301 RULER rows used prototypes from earlier seals. The writer added 1 and 13 distinct new same-token variant prototypes originating in generated rows. The cold-table and 256-entry bounded readers each recovered 9,241,600 BF16 words across all seal snapshots and the two final scans. [Append and reads](append.py) · [Snapshot hashes and byte counts](evidence.json.gz)

In PG-19, token 374 at positions 534 and 960 uses the same prototype. Head 0 coordinate 0 has pre-RoPE key word `0x3fb6` and rotates to `0x3fa6` and `0xbfa0` at the two positions. Token 323 at positions 6 and 995 has value words `0x374b` and `0x374a` at head 0 coordinate 21. Both variants were sealed under different class IDs.

| Modeled bytes | PG-19 | RULER |
| --- | ---: | ---: |
| Writer reads, all forwards | 2,401,408 | 2,496,128 |
| Writer writes, all forwards | 2,985,088 | 2,879,232 |
| Decode reads, dense | 454,558,720 | 454,558,720 |
| Decode reads, cold table | 254,298,496 | 221,542,784 |
| Decode reads, 256-entry bounded reader | 257,846,656 | 237,248,896 |
| Bounded decode reads and all writer traffic, relative to dense | 57.73% | 53.21% |

The dense denominator in the last row includes 1,377,280 B of raw append writes. Writer counts include raw and pending writes, reads of pending K and raw V at seal, a 64 KiB table initialization, a 128-byte line for each table probe or update, prototype comparisons and writes, the chronological ID stream, the padded token book and header publications. Each hash sees 1,028 B. The raw and pending rings reserve 319,488 B together. Reconstructing a sealed position uses 64 FP32 phase multiplies, 64 sine and 64 cosine values, 512 BF16 multiplies and 256 BF16 additions. The bounded reader keeps 256 KiB of prototype payload and at most 2,688 B of compact lookup state, with a separate 2 MiB tile reservation. The CPU replay materializes outputs for the equality checks. The ledger models a serial append and scan implementation with 128-byte lines and a cold-start cache on each decode scan. Native model capture and codec replay ran separately.

The fixed 4,096-slot writer keeps the table at most half full and raises on the 2,049th class. The six original long greedy prefixes use 2,698–4,833 classes. A growing writer for those histories needs more slots or a priced resize. [Writer limit](append.py) · [Long-prefix counts](../layer0/greedy-joint.json)

## Smaller exact chunks and lossless residuals

At the final seal, each treatment covers 1,280 sealed positions and 65 raw positions. The fixed-chunk formats intern exact chunks of 1 to 512 BF16 words in first-occurrence order with a 128-byte header, 1-, 2- or 4-byte IDs and an aligned payload. Chunk alignment divides each row into nonoverlapping equal-width segments. Identical chunks can share an ID across coordinates. Cold traffic pays the complete prototype bank once, and bounded traffic pays each missing 128-byte prototype line using 256 KiB of cache payload. Separate full K and V dictionaries also have a matched split test with 128 KiB of payload per operand. [Physical formats and replay](exact_formats.py) · [Exact counts and modeled byte ledgers](evidence.json.gz)

On PG-19 layer zero, the 512-word joint format gives the lowest cold and bounded chunk traffic at 625,280 and 634,496 B. On RULER, 256-word chunks reduce the joint format from 531,072 to 526,976 B cold and from 659,072 to 658,560 B bounded. Separate full K and V dictionaries with 128 KiB each take 527,104 B cold and 658,176 B bounded on RULER. Across the twelve deeper prompt-layer pairs, the cheapest fixed-chunk representation uses 512-word joint rows and pays 100.20% of dense. For example, the layer-1 PG-19 and RULER dictionaries have 4 and 16 repeated 8-word chunks among 81,920 references. The IDs and payload exceed the dense scan even with one load per prototype line.

The complete exact baseline takes the least traffic among a joint literal codec, separate literal K/V codecs and the archived lossless packed post-RoPE K codec with literal V. Each literal page chooses raw BF16 or deflate with a serialized choice of row-major bytes, byte planes, transposed byte planes or transposed exponent and sign/mantissa planes. The predictor arms XOR the exact words with the prior row or the prior same-token row on that page, storing back references for the latter. The decoder uses already decoded rows in a bounded 128-row buffer. It pays a directory, aligned residual records and the exact raw tail, and reports the fast workspace reads and XOR operations. The hybrid chooses the smallest aligned option per page. The receipt includes residual-width histograms and exact round trips for all treatments. [Lossless packed K](../../kv-key-discovery/check_mass_formats.py) · [Physical formats and replay](exact_formats.py)

Across the twelve deeper prompt-layer pairs, the strongest complete exact baseline takes 69.33–71.25% of dense traffic. The best hybrid effect is on PG-19 layer 1, where two pages use predictors and the separate K/V hybrid saves 2,304 external bytes, about 0.24%, with 199,680 B of additional predictor-row reads in fast workspace. The other eleven deeper pairs have equal best external traffic with the literal baseline. These short contexts establish the measured boundary for these exact codecs and predictor choices.

## Reproduce

From the repository root, use the pinned checkpoint directory, the crossover panel's middle tokens, a scratch directory and a Python environment with the recorded MLX and NumPy versions. The middle token preparation script uses the archived sixth-panel PG-19 token inputs and the RULER assets. The native step uses Metal, then the CPU step verifies operand hashes and compares the full regenerated evidence against the published receipt. This strict comparison includes the capture device, OS, Python and zlib versions. The published native capture used Apple M3 Max, macOS 27.2.1 and Python 3.12.10. [Middle token preparation](../../rekv-engineering/panel/middle_contexts.py) · [Environment and source hashes](evidence.json.gz)

    rtk proxy bash artifacts/kv-cache-reuse/generalization/reproduce.sh /absolute/checkpoint /absolute/middle-tokens /absolute/work /absolute/python

With the captured NPZ files, the CPU audit can be run directly from the repository root.

    rtk proxy env PYTHONPATH=scripts:artifacts/kv-cache-reuse/layer0:artifacts/kv-key-discovery:artifacts/kv-bridge:artifacts/kv-lazy-tree:artifacts/kv-summary-sprint "${PYTHON_BIN:-python3}" -B \
      artifacts/kv-cache-reuse/generalization/replay.py /absolute/work/native /absolute/work/replayed.json.gz \
      --expected artifacts/kv-cache-reuse/generalization/evidence.json.gz
