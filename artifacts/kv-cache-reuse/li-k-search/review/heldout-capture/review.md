# Independent review of the held-out Holmes capture

**Reproduced.** An offline forward pass of Qwen3-0.6B on *The Adventures of Sherlock Holmes* recovered each of the 24 archived query vectors and the complete native key and value prefixes at all 12 layer/position pairs, word for word. The model received each of the four selected tokens individually. I checked the causal mask or causal flag at every one of the 560 calls to PyTorch scaled-dot-product attention. [Forward replay](capture_check.py) · [Per-head and per-prefix receipts](receipt.json)

## Frozen inputs and book identity

The review base was `84dc3ffb9df67e4bdc0b21b729fc7ca4d601b026`. The held-out producer is byte-identical to the reviewed Alice producer after three substitutions on lines 1, 23 and 59. They change the opening description, Gutenberg URL and local text filename. All 21 named review inputs and all 16 entries in the final reader manifest matched their SHA-256 digests. The run record says the final freeze was verified before invoking the readers on this capture. The timing rests on that procedural record. The digests identify the frozen content. [Source comparison and integrity checks](provenance_check.py) · [Input manifest](inputs.sha256) · [Execution record](../../heldout-native/execution.json)

| Frozen item | SHA-256 |
| --- | --- |
| Held-out design | `14bea2e3dfee9de023c835a612deb68351a1302dac3c682139367c7f1e4eec60` |
| Held-out producer | `6ce229db466a072f3946b25bc04cc63e553ab0c119874a172915933a8e738cf7` |
| Held-out capture manifest | `82cf6b3e8a3e096b359278b262de7b0a86f21125ce68cad17925d41a9dabf536` |
| Final reader manifest | `a79271a295b9403acc59cd997cd276d9bc1685dbccdea1d606b7d910ebc396d5` |
| Development capture manifest | `a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686` |

The held-out source identifies itself as Gutenberg ebook 1661. Its 607,606 archived bytes hash to `922e2a12ccb43a4c9544c260b2166c6ad2097aeb5957faeee113f173bb857cd0`. Python's UTF-8 text reader translates 12,310 CRLF pairs to LF before tokenization. With the pinned tokenizer and no added special tokens or chat template, the whole book yields 141,671 IDs. Its first 16,386 match the deposited little-endian uint32 array exactly. The NPY file hashes to `369ccb7bb3fd827a254ed841f72e2932b20a16cd1fb783469d5657e37be8cd37`. [Held-out text and arrays](../../heldout-native/capture/) · [Raw and normalized text digests](provenance.json)

I retokenized ebook 11, *Alice's Adventures in Wonderland*, using the same tokenizer. The two inputs first differ at zero-based position 5 and differ at 16,136 of the 16,386 aligned positions. Looking across all offsets in the two consumed prefixes, the longest common contiguous run is 100 tokens. It starts at position 10 in both Gutenberg preambles. Of the 16,386 K rows, 250 are word-identical across books at layer 0, five at layer 13 and five at layer 27. The counts for V are the same. Every one of the 24 held-out query vectors differs from its aligned Alice counterpart. Both sets of archives have the declared shapes, integer storage and finite BF16 entries. [Development text and arrays](../../native-screen/capture/) · [Token and physical-word comparisons](provenance.json)

## Model and causal replay

All nine local snapshot files matched both manifests at revision `c1899de289a04d12100db370d81485cdf75e47ca` of `Qwen/Qwen3-0.6B`. The 1,503,300,328-byte weight file has SHA-256 `f47f71177f32bcd101b7573ec9171e6a57f4f4d31148d38e382306f42996874b`. Its header covers 751,632,384 BF16 words in 311 contiguous tensor payloads. The model ran in evaluation mode on CPU with BF16 parameters, four intra-op threads, one inter-op thread and seed zero. [Weight-header check](provenance.json) · [Snapshot and software digests](receipt.json)

The checker adapts the earlier independent SDPA replay. It loads the tokenizer and model from the local snapshot, intercepts the actual PyTorch call after the Transformers adapter repeats the KV heads, and forwards the original tensors to the native operator. It identifies the attention layer from the active module and checks every layer's mask, scale, dropout and tensor shapes on all 20 consecutive input batches. For a batch starting at position \(s\), query row \(i\) can attend through key column \(s+i\). [Earlier independent checker](../native-screen/capture_check.py) · [Held-out checker](capture_check.py)

| Model batch | Batches | SDPA calls checked | Causal restriction at the operator |
| --- | ---: | ---: | --- |
| First 1,024 tokens | 1 | 28 | Square Q/K input with the causal flag |
| Later multi-token batches | 15 | 420 | Every additive bias equals zero through the query position and the most negative BF16 value after it |
| Measured single-token batches | 4 | 112 | The last available key is the current token. Every available column belongs to the prefix |

At positions 4,096, 4,097, 16,384 and 16,385, the compared prefixes contain 4,097, 4,098, 16,385 and 16,386 rows. At layers 0, 13 and 27, I compared both 128-word native query heads to the archive, checked both repeated K/V heads as uint16 words, and checked the complete group-zero prefixes again in the native cache returned by the model. A two-word control verifies that the repeat comparison distinguishes BF16 positive and negative zero. Across the three layer archives the final prefixes cover 12,584,448 K/V entries, and the four calls supply 3,072 query entries. [Per-call word hashes, masks and signed-zero control](receipt.json)

## Reproduction

Run from the repository root with the pinned snapshot and the capture environment. The paths below match the review workspace. The replay receipt records Python 3.12.16, PyTorch 2.7.1+cpu, Transformers 4.51.3, NumPy 2.3.5, Tokenizers 0.21.4, Hugging Face Hub 0.36.0 and Safetensors 0.6.2.

~~~sh
set -eu
S=artifacts/kv-cache-reuse/li-k-search
R="$S/review/heldout-capture"
PY=../native-capture-venv/bin/python
REVISION=c1899de289a04d12100db370d81485cdf75e47ca
SNAPSHOT=../native-model-cache/models--Qwen--Qwen3-0.6B/snapshots/$REVISION
T=$(mktemp -d)
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
export OPENBLAS_NUM_THREADS=1 TOKENIZERS_PARALLELISM=false
sha256sum -c "$R/inputs.sha256"
sha256sum -c "$S/local-envelope/frozen-panel.sha256"
"$PY" -B "$R/provenance_check.py" "$SNAPSHOT" "$T/provenance.json"
"$PY" -B "$R/capture_check.py" "$SNAPSHOT" "$T/receipt.json"
cmp "$T/provenance.json" "$R/provenance.json"
cmp "$T/receipt.json" "$R/receipt.json"
(cd "$R" && sha256sum -c SHA256SUMS)
~~~

The result establishes a separate, teacher-forced text history on the same model and decoder configuration. The 24 query vectors share one book, overlapping prefixes and GQA groups. Reader traffic and output guarantees require the separate reader-ledger review. The original SmolLM3 Metal/CUDA comparison still requires its missing captures. [Held-out design](../../heldout-native/design.md) · [Original benchmark scope](../../native-screen/design.md)
