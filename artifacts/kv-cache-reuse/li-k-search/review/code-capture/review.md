# Independent review of the CPython decoder capture

The capture in manifest `41ed59bfd7f053c6d0ffc51f4ab325721513b55bb18fa70a7c66a42a6ec60bb0` is reproduced. A new forward pass on the pinned CPU model reproduced all 24 archived query vectors and every word in all 12 complete key/value prefix pairs. The check observes the actual PyTorch scaled dot-product attention (SDPA) call and also compares each selected prefix with the cache returned by the model. All 560 calls applied the causal restriction for their input batch. [Native replay receipt](receipt.json)

## Source and token history

The official CPython `v3.12.0` annotated tag resolves to commit `0fb18b02c8ad56299d6a2910be0bab8ad601ef24`. I fetched each file from its declared tag URL and separately fetched its blob through GitHub's contents API at that commit. Both copies of each file matched the deposit byte for byte, including the complete upstream license. The license is retained alongside the text. [Upstream receipt](upstream.json) · [CPython commit](https://github.com/python/cpython/tree/0fb18b02c8ad56299d6a2910be0bab8ad601ef24)

| File at the CPython tag | Bytes | SHA-256 of the archived source |
| --- | ---: | --- |
| `Lib/ast.py` | 63,951 | `0bc493501788e16842d082da908f8348e1e5d6112bb2c04f5ece6f69738a24a9` |
| `Lib/asyncio/base_events.py` | 76,247 | `479734b19a02aa49a3f79e19b57816ad3dce13b6f5e5a47988f4fc92cae9386c` |
| `LICENSE` | 13,936 | `3b2f81fe21d181c499c59a256c8e1968455d6689d269aa85373bfb6af41da3bf` |

I reconstructed the specified headers, file order, original bytes and separator. The frozen assembler also appends two LF bytes after the second file. Using the separator only between files gives 140,292 bytes. The archive has 140,294 bytes. Both inputs produce 29,154 token IDs. Their first 16,386 IDs match the archived uint32 words exactly, with no special IDs or chat template. Those IDs decode to the same 73,969 bytes, including the entire first source and the first 9,924 body bytes of the second source. The effective input differs from each earlier prose input starting at token zero. [Input reconstruction and comparisons](receipt.json) · [Frozen assembler](../../aggregate-native/prepare_inputs.py)

## Checkpoint and causal replay

The nine local snapshot files match the recorded SHA-256 values for `Qwen/Qwen3-0.6B` revision `c1899de289a04d12100db370d81485cdf75e47ca`. All nine also match the official revision's individual Git blob IDs or LFS digests. The 1,503,300,328-byte weights file has SHA-256 `f47f71177f32bcd101b7573ec9171e6a57f4f4d31148d38e382306f42996874b`. Its header accounts for 311 contiguous BF16 tensor payloads. The replay used Python 3.12.16, PyTorch 2.7.1+cpu, Transformers 4.51.3, Tokenizers 0.21.4, four intra-op threads, one inter-op thread and seed zero in evaluation mode. The receipt also records the installed Qwen3 and SDPA adapter source digests. [Runtime and snapshot receipt](receipt.json) · [Official revision metadata comparison](upstream.json)

The producer hooks the Qwen rotary operation and value projection. My replay reuses the sealed, independently written Holmes review's SDPA hook and archive inspector. It executes neither capture producer. The hook checks the layer index, Q/K/V shape, device, dtype, scale, dropout and causal restriction at every operator call, then forwards the original operands to PyTorch. [Code-panel replay](capture_check.py) · [Independent SDPA hook](../heldout-capture/capture_check.py) · [Archive inspector](../heldout-capture/provenance_check.py)

| Batch | Batches | SDPA calls | Causal restriction observed |
| --- | ---: | ---: | --- |
| Initial 1,024 tokens | 1 | 28 | Square attention, causal flag set, no explicit mask |
| Later multi-token batches | 15 | 420 | Every additive entry is zero through the row's absolute query position and the most negative BF16 value for each later key |
| Measured single-token batches | 4 | 112 | Causal flag clear, no explicit mask, and the last available key belongs to the current token |

For example, the query at zero-based position 4,096 has exactly 4,097 keys, spanning columns 0 through 4,096. The other three measured prefixes have 4,098, 16,385 and 16,386 rows. At all four positions and layers 0, 13 and 27, both 128-word query heads match the archive. The two repeated SDPA K/V heads match each other and the archived group-zero prefix, and the returned eight-group native cache matches that prefix at group zero. The checker compares uint16 words. Its controls detect the single-bit difference between BF16 positive and negative zero in both the repeated-head and archive comparisons. [Per-call word digests, mask counts and controls](receipt.json)

## Selection record and scope

The producer comparison permits only the exact source-related edits between the three versions. From Holmes to the code capture these edits update the description, source URL, prepared filename, handling of a missing input, and the source-manifest field. The decoder, hook code and batch schedule match across the three panels byte for byte where those edits are removed. The earlier manifests also agree on the checkpoint files, runtime and attention geometry. [Producer and protocol check](provenance_check.py) · [Comparison results](provenance.json)

| Phase on December 12, 2026 | Recorded UTC | Files linked by the record |
| --- | --- | --- |
| Before source download and decoder capture | 08:14:30 | The primary design, assembler and capture producer |
| After decoder capture began, before readers | 08:16:37 | The source manifest, original design, separate sensitivity plan and both sealed reader policies |
| Reader start | 08:19:36 | The completed capture manifest and registration, with pre-execution policy and dependency checks recorded |
| Reader completion | 08:23:21 | The final input and result indexes, successful return codes and all 15 payload digests |

I verified the hash links, registered policy file lists, model and input files, result payload digests and ordering of the recorded UTC values. The final input index includes the result index and belongs to the completed run. The source selection and later sensitivity registration have separate records. Their chronology and the participants' reported access to outcomes are within-session evidence. External timing and information isolation would require independent attestation. [Capture freeze](../../aggregate-native/capture-freeze.json) · [Reader registration](../../aggregate-native/reader-registration.json) · [Start](../../aggregate-native/execution-start.json) · [Completion](../../aggregate-native/execution-complete.json)

The code panel contributes one teacher-forced history on the same checkpoint as the two prose panels. Adjacent query positions have nested prefixes, the two query heads share a KV group, and layers see the same token sequence. Reader accuracy and byte accounting require the separate reader review. Cross-model behavior and the original SmolLM3 device comparison remain open. [Panel design](../../aggregate-native/design.md)

## Reproduction

Run from the repository root. The paths below match the review workspace. Paths in `inputs.sha256` are relative to the repository root. Paths in the review's `SHA256SUMS` are relative to this review directory. Use the pinned local snapshot for the offline model replay.

~~~sh
set -eu
S=artifacts/kv-cache-reuse/li-k-search
R="$S/review/code-capture"
PY=../native-capture-venv/bin/python
REV=c1899de289a04d12100db370d81485cdf75e47ca
SNAPSHOT=../native-model-cache/models--Qwen--Qwen3-0.6B/snapshots/$REV
T=$(mktemp -d)
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
export OPENBLAS_NUM_THREADS=1 TOKENIZERS_PARALLELISM=false
sha256sum -c "$R/inputs.sha256"
(cd "$R" && sha256sum -c SHA256SUMS)
"$PY" -B "$R/provenance_check.py" "$T/provenance.json"
cmp "$R/provenance.json" "$T/provenance.json"
"$PY" -B "$R/capture_check.py" "$SNAPSHOT" "$T/receipt.json"
cmp "$R/receipt.json" "$T/receipt.json"
~~~

To repeat the public-source comparisons as well, use the same variables and internet access. The upstream check requests the three CPython files and Qwen revision metadata.

~~~sh
"$PY" -B "$R/provenance_check.py" "$T/provenance.json" --upstream "$SNAPSHOT" "$T/upstream.json"
cmp "$R/upstream.json" "$T/upstream.json"
~~~
