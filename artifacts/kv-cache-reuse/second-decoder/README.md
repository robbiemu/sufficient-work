# Exact layer-zero K/V in SmolLM2

SmolLM2-135M-Instruct ran in BF16 through the stock Transformers Llama decoder and Torch CPU SDPA on arm64 macOS. The model has nine query heads, three KV heads, 64 coordinates per head, and a default RoPE base of 100,000. Hooks captured the actual K and V linear projections and the BF16 cosine and sine factors. The decoder's `DynamicCache` independently supplied the post-RoPE K and stored V words. [Checkpoint and license](https://huggingface.co/HuggingFaceTB/SmolLM2-135M-Instruct/tree/ee72e5415c002e8fc0566a191a07c0b2b708875a)

Each history prefills 4,096 tokens and follows the stock cached greedy trajectory for 16 single-token forwards. Two histories use the same text and tokenizer with 4,096-row and chunked prefill schedules. A third uses a different book with 1,024-row chunks. The locality control cycles through token IDs 3,000–3,256 in the prefill. The first book's chunked schedule and the locality control each include one singleton during prefill. Both book inputs start at token offset zero with the checkpoint tokenizer and special-token insertion disabled. [PG-19 source 26239](https://storage.googleapis.com/deepmind-gutenberg/test/26239.txt?generation=1568646214804082) · [PG-19 source 28988](https://storage.googleapis.com/deepmind-gutenberg/test/28988.txt?generation=1568646214411391)

## Native verification

Both readers reproduced all 6,316,032 layer-zero BF16 K and V words across the four complete histories. The restart check replaces the stock layer-zero cache history with the bounded reader's output and feeds the same query token to the full native decoder. It reproduced all 393,216 BF16 logits at the eight query endpoints. The first check reads a tail file that ends exactly at its query. The two schedules on book 26239 produced identical prefill projection and cache words at layers 0, 1, 2 and 4. Their stock greedy token IDs first differ at generated offset 1. [Operand hashes and continuation receipts](receipt.json)

At layer zero the two books had 2,544 and 2,626 repeated joint pre-RoPE K/V rows in the sealed prefix, respectively. The cyclic input had 3,711. All four histories had distinct post-RoPE key rows. Layers 1, 2 and 4 each had distinct pre-RoPE K and V rows throughout every history. The first-seen token control exactly recovered each layer-zero K and V row here, including the singleton prefill and greedy forwards. The format still keys on actual projection words, which preserves the Qwen projection variants. [Native row census](receipt.json) · [Qwen projection variants](../layer0/README.md)

## Replay and accounting

The writer interns each observed triple of token ID, complete pre-RoPE K row, and complete V row. It seals the first 3,968 positions in all four histories and appends the remaining native cache rows as an exact raw tail. The first query has 129 physical tail rows and the last has 144. The fixed boundary matches the layer-zero Qwen reader's 128-row seal and 64-row minimum tail. [Qwen layout](../layer0/README.md)

Both readers pay a 128-byte header, the 128-byte FP32 inverse-frequency table, two bytes per sealed position, 768 bytes per prototype load, and 768 bytes per visible raw row. The cold reader loads the entire prototype table once. The bounded reader starts a fresh 256-entry chronological LRU at each query, uses 192 KiB of prototype payload space and charges every reread. The receipt also reports compact cache bookkeeping and writer bytes, including the writer's token-ID file. The reader computes each position's 32 FP32 angles, sines and cosines, rounds 64 factors to BF16 and evaluates 384 BF16 products and 192 BF16 adds. It scans the whole position stream. The byte ledger describes a tiled read at the store boundary. The oracle and native continuation checks materialize the emitted rows for comparison.

The packed control losslessly decodes the same post-RoPE K and V rows with the same raw tail. Each sealed 128-row page chooses the smallest aligned encoding among a literal layout, previous-row XOR, and same-token within-page XOR with stored back-references. The comparator includes its metadata and padding and verifies every decoded word. Its back-references use the decoded page in fast storage. The receipt reports those reads and the page workspace. [Exact page codec](../generalization/exact_formats.py)

| History | Prototypes | Bounded loads | Cold / dense | Bounded / dense | Bounded / exact packed |
| --- | ---: | ---: | ---: | ---: | ---: |
| PG-19 26239, whole or chunked | 1,424 | 1,821 | 38.17% | 47.86% | 76.21% |
| PG-19 28988, chunked | 1,342 | 1,753 | 36.16% | 46.20% | 74.04% |
| Cycle of 257 token IDs | 257 | 3,968 | 9.68% | 100.26% | 143.22% |

The table prices the first query at position 4,096. The final query on each prose history used 46.39–48.05% of dense bytes and 74.19–76.34% of exact packed bytes with the bounded reader. On the cyclic input 256 other classes intervened between successive uses of each class. Every bounded access missed, so the header, frequency table and IDs added 8,192 bytes to the dense bill. The cold reader held all 257 prototypes. [Per-call ledger](receipt.json)

## Example and numerical boundary

In book 26239, token 198 at positions 2 and 13 shares one joint prototype. At KV head 0 coordinate 0 its pre-RoPE key and value are `0x3f76` and `0xbc66`. Rotation gives key words `0x3ec7` at position 2 and `0x3f9e` at position 13. With BF16 sine and cosine factors held fixed, rounding once after the FP32 products and sum changes a key word in 4,111 of 4,112 rows in each history. For token 16980 at position 1 of book 26239, that control emits `0xbe4a` where the native forward emits `0xbe48`. This decoder's separate BF16 product roundings are part of the exact format contract. A fused RoPE implementation needs its own native operand check. [Examples and controls](receipt.json)

## Reproduce

Use Python 3.12.10 with Torch 2.15.0, Transformers 5.24.1, NumPy 2.5.5, Tokenizers 0.23.3 and Safetensors 0.8.0. Download `config.json`, `model.safetensors` and `tokenizer.json` from the pinned checkpoint into `checkpoint`. Place the two PG-19 source files under `pg19` as `26239.txt` and `28988.txt`. The runner checks the content hashes before use. Raw operands, factor arrays and native logits are written to the scratch directory. The checked-in receipt provides hashes and byte totals. A same-backend rerun can compare every receipt field.

```sh
rtk proxy /absolute/python artifacts/kv-cache-reuse/second-decoder/run.py \
  /absolute/checkpoint /absolute/pg19 /private/tmp/new-second-decoder-run \
  --expect artifacts/kv-cache-reuse/second-decoder/receipt.json
```
