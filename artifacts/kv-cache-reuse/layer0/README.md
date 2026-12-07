# Exact layer-zero Qwen K/V storage

The replay covers layer zero of the pinned Qwen2.5-1.5B-Instruct model. A row enters the dictionary under its token ID and its actual BF16 pre-RoPE key and value for both KV heads. The reader takes a 16-bit class ID at each chronological position, loads its 1,024-byte prototype, and regenerates the key using the capture's FP32 phase and trigonometric factors, BF16 factor rounding, BF16 products and BF16 sum. It uses the original absolute position and the unchanged BF16 value from the prototype.

The sealed prefix ends at `128 * floor((p0 + 1 - 64) / 128)` for first query position `p0`. Each call at `p` also loads every exact raw BF16 key and value from the raw suffix through `p`, including the local pair. The first query replay reads the exact output from a separate store with the tail file truncated at that query and without the append-only token book. The format header records only the sealed prefix length, number of prototypes and prototype record width.

## Results

Whole-trace SHA-256 checks reproduce both captured tensors on six actual greedy continuations and 16 teacher-forced capture panels across nominal 16K, 24K and 32K contexts. Those 22 histories come from 16 source-prompt IDs, including overlapping prefixes between some teacher-forced and greedy histories. The pooled p95 describes these histories. The two readers each reproduce 291,424,768 BF16 words across those 22 prompts. The one-load reader reproduces all 146 primary query outputs bit for bit under the same chronological FP64 softmax. The bounded reader also reproduces both endpoint outputs on each trace, totaling 44 endpoint checks. The read model charges 128-byte lines at the stored-format boundary.

| Workload | Calls | Cold / dense BF16 | Cold / packed K + coded V | Bounded / dense BF16 | Bounded / packed K + coded V |
|---|---:|---:|---:|---:|---:|
| Both | 146 | 23.73% | 42.08% | 48.86% | 87.02% |
| PG-19 | 73 | 23.88% | 42.28% | 48.92% | 87.04% |
| RULER | 73 | 17.75% | 31.64% | 38.06% | 68.00% |

Ratios use nearest-rank p95. The packed-key comparator losslessly decodes each key from the first-seal dictionary and deflated prefix format. The coded value baseline keeps the same raw suffix and uses the established 4/6/8-bit row-relative scheme with a BF16 escape, FP32 scales, two-bit tags and aligned page directory. Its reconstructed value records and every greedy byte count and width count were verified. The receipts also price the same packed keys with exact BF16 values.

The cold reader pays one complete prototype table load and keeps up to 6,247,424 B of prototypes in fast storage. The bounded reader keeps 256 prototypes (262,144 B of payload plus replacement bookkeeping) and pays each load on every miss. The evaluator reserves 2 MiB for explicit arrays and reductions on 128-row tiles. Whole-context operand and score spills are zero in the recorded schedule. The byte ledger does not measure the memory bus or establish a latency gain. A compact implementation can map the class ID to a 16-bit cache slot and keep 16-bit tags and previous/next pointers per slot. At most 6,101 classes appear in a sealed prefix here, so those arrays and sentinels fit within 14 KiB in addition to the payload and tile buffers.

For a sealed prefix of length `m` with `D` prototypes and a call using `n` rows, the cold reads are `128 + align128(2m) + 1024D + 1024(n-m)` bytes. The bounded reader replaces `D` by the cold-start chronological LRU miss count. The writer emits a padded four-byte token ID per prototype to help recover append bookkeeping. The reader never opens that file. The writer observes and hashes the actual input projection words at append, with no further projection required by the codec. The open-addressing or dictionary overhead for that construction depends on implementation. The seal writes prototypes, IDs, the 128-byte header and exact raw words for the tail. RoPE reconstruction does 64 FP32 phase multiplies, 64 FP32 sine and 64 FP32 cosine values, 512 BF16 products and 256 BF16 adds per reconstructed position. The original replay fixes one sealed prefix per history and grows its raw tail. Per-position IDs and key reconstruction are linear in the prefix length. Materializing BF16 sine/cosine factors in a shared table instead would add 256 bytes read per regenerated position for both KV heads combined.

## Example and boundary

In actual greedy PG-19 28988, token 279 at zero-based positions 113 and 136 has identical complete pre-RoPE key and value rows. Head 0 coordinate 0 has BF16 word `0x3f4a` in both pre-RoPE keys and `0xbc41` in both values. Rotation changes that same key coordinate to `0x3f33` at position 113 and `0xbf96` at position 136. One physical prototype and two paid row IDs suffice.

A single stored key for each token would fail in some generated positions if those positions were dictionary coded. Batch and single-token projections round differently in the pinned decoder. In actual 16K greedy PG-19 26239, token 1933 at position 16333 produces `0x403c` at head 0 coordinate 5 after rotation, while rotating the first-seen token prototype produces `0x403b`. The format compares actual pre-RoPE BF16 words on each append and keeps these positions in the raw suffix in this replay. A row-per-token argument also fails at deeper layers, whose attention inputs can depend on the preceding context. One final rounding instead of BF16 product roundings changes almost every position in the controls.

The review requested a case where one token has several exact operand variants and a case with poor access locality. A synthetic 768-row seal cycles through 257 prototypes with a 256-entry cache. It includes a K-only and a V-only variant of one token. All 768 requests miss, and the first query uses 853,632 bytes against 851,968 bytes for dense BF16. The independently rotated operands and all three attention outputs agree bit for bit. The first-query check also passes with a physically truncated tail and no token bookkeeping file. [Fixture](review_fixture.py) · [Receipt](review-fixture.json)

## Reproduce

From the repository root, use the local checkpoint, the actual greedy
BF16 inputs, both original teacher-forced capture directories and a
Python 3.12 environment with NumPy and MLX. The first stage needs Metal
to reproduce the original projection words. The byte accounting and
attention replay run on CPU. The original teacher-forced captures
projected an entire sequence at once. The greedy capture used the
prefill shape and subsequent one-token projections.

    rtk proxy bash artifacts/kv-cache-reuse/layer0/reproduce.sh /absolute/checkpoint /absolute/greedy-bf16 /absolute/seventh-bf16 /absolute/middle-bf16 /absolute/python

The CPU reader also checks its first query on a separate store truncated
at that position. The final comparison checks every parsed field in the
three regenerated per-history receipts and the regenerated summary
against the committed archives. It checks attention hashes, byte ledgers
and source provenance. JSON formatting has no effect on the comparison.
The archive commands pin the original capture and packed codec dependencies. [Joint reader](joint_v2.py) · [Context ladder and per-history ledger](joint-summary.json)

The all-miss fixture's archived rotated-key and attention hashes use arm64 macOS 27.2.1, Python 3.12.10 and NumPy 2.5.5 with the driver's single-thread settings. The driver compares those reference hashes. The fixture also compares operands and outputs bit for bit within the current runtime and records the byte bills. On Linux x86-64 with NumPy 2.3.5, the follow-up review reproduced those internal equality checks and byte bills. The digest values varied with the math build and CPU dispatch. [Fixture](review_fixture.py) · [Reference receipt](review-fixture.json) · [Portability review](https://github.com/robbiemu/sufficient-work/pull/15#issuecomment-7483281357)
