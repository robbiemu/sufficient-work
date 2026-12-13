# A negative native decoder screen

All **24 selected native queries** took dense completion with the approximate-order
reader, the previous exact-order reader and the fixed-axis projection reader.
The approximate-order attempts added 1.60–2.07% backing traffic to a dense K/V
read. On a separate key-only SVD diagnostic, no tested rank through 96 met the actual
residual-score condition on any selected head. This evidence limits the practical
interpretation of the successful full-rank synthetic examples. It does not
contradict their conditional mathematical certificates.

The [design](design.md), SHA-256
`00dd8883a42a5a0c9e2790f2653a7ac4bf1afc314ae7be24d8f99421bccfe880`, was written
before loading weights, capturing queries or checking any gates. All selected
heads and all rejected calls are included. The later averaged-ratio experiment
below is labeled separately.

## Original words and provenance

This is a **new Qwen3-0.6B capture**, not the missing SmolLM3 Metal/CUDA archives
from PR 18. It cannot supply the original packed-versus-packed comparison.
The public model revision is `c1899de289a04d12100db370d81485cdf75e47ca`. The
native head dimension is 128 and the native GQA group has **two heads**. We use
KV group zero and query heads zero and one at layers 0, 13 and 27. The source
text is the unmodified Project Gutenberg ebook 11, *Alice's Adventures in
Wonderland*, starting at its first token without a chat template. [Model and
license](https://huggingface.co/Qwen/Qwen3-0.6B) · [Model configuration](https://huggingface.co/Qwen/Qwen3-0.6B/blob/c1899de289a04d12100db370d81485cdf75e47ca/config.json)
· [Text and public-domain notice](https://www.gutenberg.org/ebooks/11)

The CPU run used PyTorch 2.7.1+cpu, Transformers 4.51.3, NumPy 2.3.5,
Hugging Face Hub 0.36.0, and Safetensors 0.6.2. Weights and activations were
BF16, with SDPA attention and four CPU threads. The decoder consumed 4,096
tokens and then the next two tokens individually; after reaching 16,384 tokens
it again consumed the next two individually. These are teacher-forced causal
decoder calls. The corresponding cache sizes are 4,097, 4,098, 16,385 and
16,386. We did not select calls by an observed output or index decision.

[capture.py](capture.py) wraps the installed rotary function and records its
actual Q/K outputs and each V projection. It asserts the BF16 dtype and checks
every saved K/V prefix against the model's actual cache at each selected call.
The archive contains the exact uint16 words, token IDs, source text and hashes
of the model files and installed model implementation. The [capture manifest](capture/manifest.json)
has SHA-256 `a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686`.
Its elapsed times describe capture progress, not a sparse-attention timing result.

The error target is real softmax attention on these original captured words.
It is distinct from agreement with all intermediate rounding in the model's
BF16/SDPA implementation. A fresh backend capture may contain different words;
replays below use the deposited words exactly.

## Paid readers

[readers.py](readers.py) executes every append of the approximate-order writer
and purchases its actual published objects at each query. Meters are shared
within each native two-head group. The previous exact-order reader uses the
same source and its own paid index. A failed previous gate performs dense
completion; that acquired source also defines the matched dense-read bill.
The observer runs only after output and never supplies a weight, maximum or
ordering to the reader. [Layer 0](receipts/reader-00.json) · [Layer 13](receipts/reader-13.json)
· [Layer 27](receipts/reader-27.json)

| Layer | Cache rows | Approximate-order group | Previous exact-order group | Dense K/V |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 4,097 | 2,137,728 B | 2,098,816 B | 2,097,664 B |
| 0 | 4,098 | 2,135,168 B | 2,099,328 B | 2,098,176 B |
| 0 | 16,385 | 8,536,448 B | 8,390,272 B | 8,389,120 B |
| 0 | 16,386 | 8,523,904 B | 8,390,784 B | 8,389,632 B |
| 13 | 4,097 | 2,141,056 B | 2,098,816 B | 2,097,664 B |
| 13 | 4,098 | 2,141,568 B | 2,099,328 B | 2,098,176 B |
| 13 | 16,385 | 8,561,280 B | 8,390,272 B | 8,389,120 B |
| 13 | 16,386 | 8,559,488 B | 8,390,784 B | 8,389,632 B |
| 27 | 4,097 | 2,133,376 B | 2,098,816 B | 2,097,664 B |
| 27 | 4,098 | 2,133,888 B | 2,099,328 B | 2,098,176 B |
| 27 | 16,385 | 8,537,088 B | 8,390,272 B | 8,389,120 B |
| 27 | 16,386 | 8,539,904 B | 8,390,784 B | 8,389,632 B |

Every new and previous output passes its directed dense observer. The
approximate-order resident indices at the final prefix are 393,344, 395,648
and 412,800 B in the three layers. Their extra all-append backing traffic is
51,959,040, 51,979,008 and 52,008,960 B, respectively, beyond common K/V ingress
and retention. These include directory reads and writes, source reads during
seals and complete root publication. The previous comparator's receipt gives
its individual seal costs, not a claimed incremental all-history implementation.

[fixed_projection.py](fixed_projection.py) separately runs the published rank-one
reader with its preselected original axis zero and checkpoint spacing 64.
It rejects every query and buys dense K/V plus 640 B per two-head group. Its
own construction and resident storage are recorded. [Layer 0](receipts/fixed-projection-00.json)
· [Layer 13](receipts/fixed-projection-13.json) · [Layer 27](receipts/fixed-projection-27.json)

## Does a better key-only subspace satisfy the premise?

For each selected prefix, [projections.py](projections.py) chooses an SVD basis
using centered keys only. It tests ranks 1, 2, 4, 8, 16, 32, 64, 96 and 127
without retuning those ranks or the error threshold. The basis's stored binary64
words define an exact dyadic matrix. Integer arithmetic then computes the
actual range of the residual scores on each supplied query. No approximate
dot or floating-point tolerance decides a gate.

The paid-box diagnostic is outward. If the exact represented projector is
\(P=UU^T\), round each entry exactly to a multiple of \(2^{-20}\), obtaining
\(\widehat P\) with entrywise error at most \(2^{-21}\). For an original key
\(k\), every coordinate of \(k(P-\widehat P)\) has magnitude at most
\(2^{-21}\|k\|_1\). Integer minima and maxima of \(k(I-\widehat P)\), expanded
by the largest such allowance, therefore enclose every true residual. The
script verifies its int64 products cannot overflow. It also checks the actual
query residual width against this outward width. Stored factor bytes and each
gate's aligned width metadata are reported. This is a dense writer/observer
diagnostic, not an implemented lower-dimensional sparse-query index.

| Tested ranks | Actual residual width at most 0.02 | Outward-box width at most 0.02 |
| --- | ---: | ---: |
| Each of 1, 2, 4, 8, 16, 32, 64, 96 | 0/24 | 0/24 |
| 127 | 9/24 | 0/24 |

At rank 127 the actual range passes once in layer zero and on all eight heads
in layer 13; layer 27 has no pass. The range failure at lower tested ranks is
therefore not solely an artifact of axis-aligned boxes. This does not rule out
other projections, learned query distributions, local grouping, or a different
sufficient certificate. [Layer 0](receipts/projection-00.json) · [Layer 13](receipts/projection-13.json)
· [Layer 27](receipts/projection-27.json)

## Exploratory follow-up: an averaged likelihood-ratio condition

After seeing the negative range screen, we tried a standard Cauchy–Schwarz
condition on the same frozen ranks and words. Write original and proxy logits
as \(s_i,t_i\), and \(D_f=\sum_i e^{f_i}\). Then
\[
 \chi^2(p'\|p)=\frac{D_sD_{2t-s}}{D_t^2}-1,\qquad
 \|o'-o\|\le\sqrt{\chi^2(p'\|p)}\,M.
\]
A proxy error of at most \(cM'\) consequently gives the sufficient radius
\(\sqrt{\chi^2(p'\|p)}+cM'/M\). Computing its partition functions and value
energies must be charged; this diagnostic pays neither an implemented sparse
index nor a directed certificate and is not evidence for a free test.

[chi2.py](chi2.py) reports ordinary binary64 exploratory calculations. At every
tested rank through 96, neither \(c=0.039\) nor \(c=0.0028\) passes the 0.05
radius on any selected head. At rank 127 they pass on 11 and 13 heads,
respectively. Direct floating-point proxy-output errors are below 0.05 on one
head at rank 32, two at rank 64, five at rank 96 and sixteen at rank 127.
These are diagnostic counts, not rigorously enclosed output certificates.
[Exploratory receipt](receipts/exploratory-chi2.json)

## Reproduction and scope

The original word archives are included. From the repository root, use Python
3.12 and NumPy 2.3.5; set OpenBLAS to one thread for the diagnostic SVD. Each
program's `--output` goes to a fresh writable location. For example:

~~~sh
P=artifacts/kv-cache-reuse/li-k-search/native-screen
python3 -B "$P/readers.py" --capture "$P/capture" --layer 13 --output /tmp/reader-13.json
python3 -B "$P/fixed_projection.py" --capture "$P/capture" --layer 13 --output /tmp/fixed-13.json
OPENBLAS_NUM_THREADS=1 python3 -B "$P/projections.py" --capture "$P/capture" --layer 13 --output-dir /tmp/projection-replay
OPENBLAS_NUM_THREADS=1 python3 -B "$P/chi2.py" --capture "$P/capture" --bases "$P/bases" --output /tmp/chi2.json
~~~

Other BLAS versions can choose different valid SVD signs or bases. The deposited
basis words, and integer verification of their residuals, define the reported
screen. A fresh model capture additionally needs the pinned inference packages
and 1,503,300,328 bytes (1.50 GB, or 1.40 GiB) of public model weights. Run `capture.py` with a
separate `--model-cache` and `--output`, and compare array hashes; capture timing
metadata is expected to differ. The model remains under its Apache 2.0 license.
The included text retains its Project Gutenberg notice. Original scripts follow
the repository's MIT license.

This sample is one small model, one text and four teacher-forced steps. It
does not establish a universal failure or a speed result. It does establish
that the two tested paid geometric readers fail to save backing reads on all
selected original-word calls, and that this is not repaired by a substantially
lower-dimensional key-only SVD basis under the tested residual condition.
