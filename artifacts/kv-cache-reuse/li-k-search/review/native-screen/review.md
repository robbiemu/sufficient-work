# Independent review of the native Qwen3 decoder screen

**Verdict.** The approximate-order reader, the previous exact-order reader and the fixed-axis reader each bought the full K/V prefix on all 24 selected native query vectors. Approximate order increased the shared two-head read bill by 1.60045–2.06859%. On the eight tested SVD ranks through 96, every actual residual-score range exceeded 0.02. At rank 127, nine actual ranges passed and all 24 outward boxes rejected. The evidence settles the outcome of this panel. The incidence of these certificates on other histories, hardware latency, and the original SmolLM3 packed comparison remain open. [Subject results](../../native-screen/README.md) · [Group bills](backing-check.json) · [Rank checks](projection-check.json)

The review checkout was `b3a6ba60f6f811e4a20c93291d3d989868f46d88`. I verified the original 36-file manifest, its 20,614,282 bytes of targets, all eleven reader dependencies and the final manifest. The author corrected the download size after I checked the checkpoint header and narrowed the opening rank statement after I found a nonmonotone query range. A second amendment corrected the previous-reader observer assignment described below. Every capture, basis, design and numeric receipt has the same digest in all three revisions. [Original files and manifest](original/) · [Checked manifest](../../native-screen/SHA256SUMS) · [File and replay digests](provenance-check.json)

| Reviewed item | SHA-256 |
| --- | --- |
| Assigned screen manifest | `33f6f16d45f13a78c77abbd140f6a3b8436867096cea15f2fb654db9c79e81bf` |
| README-only amendment manifest | `fce4c9e18d5ac7fa7952a2233b1b610505d14460ac17338a9c7c0604b55fd3db` |
| Final screen manifest | `5d041ae9a5afc895d60fea7b49ec97e28fb0699c264721fafb4d20cd65af77d2` |
| Assigned README | `6c187ff744c890d907a5d47ace9341fea9f190e709768579c5996c715b6437b6` |
| Amended README | `2945c736f9df83f7705a8e8cadfd20b92f2ee3eae42cd3c85e1643f48c31a523` |
| Assigned reader driver | `7377c3f5ce7f0cbd91f522b6216f360971f77daf0bdf62fbf0e3cbb0a1490083` |
| Corrected reader driver | `58278a83487b37de24301c07639ea6fc5da54f31808f07a4bed45c568c3879e2` |
| Frozen design | `00dd8883a42a5a0c9e2790f2653a7ac4bf1afc314ae7be24d8f99421bccfe880` |
| Capture manifest | `a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686` |

## Model inputs and causal prefixes

I retokenized the deposited Gutenberg text from the beginning and compared all 16,386 IDs. The Qwen3-0.6B snapshot at `c1899de289a04d12100db370d81485cdf75e47ca` matched all nine recorded model-file hashes. The 1,503,300,328-byte Safetensors file records BF16 for all 311 stored tensors. The design specifies layers 0, 13 and 27, KV group zero, heads zero and one, and the four single-token calls. Every matching head appears in the screen. The same design digest is embedded in the capture manifest. The author's pre-capture chronology is consistent with the local design and original capture timestamps. These timestamps are local provenance. [Design](../../native-screen/design.md) · [Source and token archives](../../native-screen/capture/) · [Provenance check](provenance-check.json)

I loaded the pinned model on CPU and intercepted the actual PyTorch scaled-dot-product attention call after the Transformers adapter had repeated the KV heads. Qwen3 applies its Q/K RMS norms and rotary function before it updates the cache. It passes the reshaped V projection directly to the update. In the independent run, both repeated KV inputs, each dimension-128 query pair, and the returned native cache matched the archived BF16 words on all 12 layer/prefix pairs. The masks permitted exactly the causal prefix in each of the 20 model calls. The four single-token inputs occupied zero-based positions 4,096, 4,097, 16,384 and 16,385. Including the current row gives 4,097, 4,098, 16,385 and 16,386 keys per head. There were 16 query heads and eight KV heads. The two selected query heads genuinely shared their keys and values. [Independent SDPA capture](capture_check.py) · [Step masks and word hashes](capture-check.json)

## Backing traffic and output words

I replayed the six author reader receipts byte for byte. Independently, I restricted the three readers to bounded byte-range ports and traced each head until it requested the complete source. I merged the 128-byte line ranges both per head and across each two-head call. All twelve README rows matched. Since each source row has 256 original key bytes and 256 original value bytes, the shared dense bill is exactly \(512n\). The previous reader also purchased 1,152 B, comprising a 128 B directory and two 512 B slope bounds. The fixed-axis reader purchased five lines for its count, axis and coordinate extrema, totaling 640 B above dense. The approximate-order reader exhausted its 512- or 2,048-key budget before completion. Earlier key purchases overlap the final dense read. Its extra bill is exactly the separately purchased index lines. [Source reconstruction and traces](backing_check.py) · [All group receipts](backing-check.json)

For example, at layer 13 and 4,097 rows, the original two-head group cost 2,097,664 B. Approximate order read 43,392 B of index and spent 2,141,056 B in total. The previous and fixed-axis totals were 2,098,816 and 2,098,304 B. The previous reader's large-root rank order contained both a strictly increasing and a strictly decreasing neighboring score on every selected head. I also verified each approximate-order root's packed rank IDs and scalar anchors against a sort of the original native keys. [Independent group and root accounting](backing-check.json)

| Layer | Live approximate-order index at 16,386 | Extra approximate-order all-append backing traffic | Rank-127 actual range passes |
| ---: | ---: | ---: | ---: |
| 0 | 393,344 B | 51,959,040 B | 1/8 |
| 13 | 395,648 B | 51,979,008 B | 8/8 |
| 27 | 412,800 B | 52,008,960 B | 0/8 |

For each selected prefix I traced every append, its carry-root source read, its directory reads and writes, the immutable root extent, reclamation and peak resident bytes. The extra traffic in the table excludes common K/V ingress and retention. The previous and fixed-axis writer figures each cover a single complete seal of the displayed prefix. These ledgers support read-traffic comparisons on the same words. Computing total deployment cost would also require timing, working memory and a comparable multi-append implementation of every baseline. [All-append check](backing-check.json) · [Previously reviewed backing tracer](../robust-order/backing.py)

I independently recovered the dense issuer's integer weight floors by bounding its alternating Taylor remainder, checked binary32 rounding against neighboring representable words, and reproduced all 24 output hashes. A separate directed observer bracketed each shifted exponential's argument on a \(2^{-190}\) grid and its weight on a \(2^{-112}\) grid. Its largest upper bound on error divided by the original attention-weighted value RMS was **0.000000026700018**, at layer 0, 4,098 rows, head one. Each independent upper bound also fits the corresponding published decimal enclosure. All three readers returned the same words on every selected head. This verifies error against real attention on the captured words. The model's native BF16/SDPA output has a different rounding contract. [Independent issuer and observer](output_check.py) · [Per-head output hashes and bounds](output-check.json)

In the assigned driver, a conditional previous-reader audit compared the new words with dense and then passed the dense words to the observer. With new equal to dense and previous different, the previous output received no audit. When all three differed, the original branch attached the reference output's audit to the previous reader. The correction compares the previous words with dense and audits those previous words when they differ. I exercised both versions' actual conditional on these controls and on both equality cases. On the frozen native calls all three outputs already agreed. The corrected driver reproduces the same three full reader receipts byte for byte. [Original driver](original/readers.py) · [Corrected driver](../../native-screen/readers.py) · [Controlled input and audit hashes](provenance-check.json)

## Subspace and likelihood-ratio diagnostics

I refit all 12 centered key-only SVDs under the pinned NumPy and single-threaded OpenBLAS, recovering the stored binary64 factor words. I also checked that the factors diagonalize the centered Gram matrix in descending variance order. For the exact score check, I decoded the stored factors as dyadics and evaluated \(q-U(U^\top q)\) before contracting with the original keys. I split each wide integer direction into signed radix digits, found the actual minimum and maximum row scores, and compared their difference with \(0.02\sqrt{128}\) using squared integers. The represented \(UU^\top\) is the specific symmetric rank-at-most-\(r\) map in this test. Its use requires no exact idempotence of the rounded SVD factors. [Independent arithmetic](projection_check.py) · [Extremal row IDs and ranges](projection-check.json)

For every entry I verified \(|P_{ij}-\widehat P_{ij}|\le 2^{-21}\) on the \(2^{-20}\) rounding grid. If the integer key is \(k\), the per-coordinate expansion in residual-grid ticks is \(\lceil\max_i\lVert k_i\rVert_1/2\rceil\). Both extrema receive that allowance. I recomputed all box widths, their integer overflow bounds, and the signed-query support widths. Every resulting width encloses the corresponding actual score oscillation. The aligned width payloads are 896 or 1,024 B. The binary64 factor payload is \(1{,}024r\) B, including 98,304 B at rank 96 and 130,048 B at rank 127. The proposed payloads price the fields described by the diagnostic. Fitting and validating them used dense work on each prefix. [Factor and box receipts](../../native-screen/receipts/) · [Independent counts and payload checks](projection-check.json)

The minimum actual range at rank 96 was **5.289603**, on layer 13 at 4,098 rows, head one, despite only 2.45% unexplained centered key energy. On layer 0 at 4,097 rows, head one, increasing rank from 4 to 8 raised the actual range from 19.96375 to 22.07183. At rank 127 this same head's actual range passed at 0.0114754, while its outward box measured 4.82930. Even the smallest rank-127 box measured 0.0311539. These examples distinguish energy retention, actual query-conditioned range, and conservatism of the coordinate box. Only the tested ranks and represented subspaces support conclusions here. [Stored per-rank ranges](../../native-screen/receipts/projection-00.json) · [Independent extrema](projection-check.json)

The post-screen likelihood-ratio identity follows by expanding \(\sum_i (p'_i-p_i)^2/p_i\), which equals \(D_sD_{2t-s}/D_t^2-1\). Cauchy–Schwarz bounds \(\|o'-o\|\) by \(M\sqrt{\chi^2}\). Adding a certified proxy error \(cM'\) gives \(\sqrt{\chi^2}+cM'/M\) in units of the original positive RMS. I recomputed the divergence directly from the normalized distributions and evaluated the output difference as \(\sum_i(p'_i-p_i)v_i\). All binary64 gate decisions agreed, as did the unmodified exploratory receipt byte for byte. Through the tested rank 96, both radius columns had zero passes. At rank 127 they passed on 11 heads for \(c=0.039\) and 13 for \(c=0.0028\). The direct proxy-output diagnostic passed on 1, 2, 5 and 16 heads at ranks 32, 64, 96 and 127 respectively, and zero at lower tested ranks. These are floating-point dense diagnostics. Directed query certificates and the backing cost of acquiring the partition functions and energies remain to be established. [Exploratory receipt](../../native-screen/receipts/exploratory-chi2.json) · [Independent direct-divergence check](projection-check.json)

## Reproduction

Use the recorded Python 3.12.16 environment with NumPy 2.3.5, PyTorch 2.7.1+cpu and Transformers 4.51.3. Set `SNAPSHOT` to the local directory named for the pinned model revision. From the repository root, the following commands write all new outputs under a temporary directory.

~~~sh
export OPENBLAS_NUM_THREADS=1
N=artifacts/kv-cache-reuse/li-k-search/native-screen
R=artifacts/kv-cache-reuse/li-k-search/review/native-screen
T=$(mktemp -d)
python3 -B "$R/capture_check.py" "$SNAPSHOT" "$T/capture-check.json"
python3 -B "$R/backing_check.py" "$T/backing-check.json"
python3 -B "$R/output_check.py" "$T/output-check.json"
python3 -B "$R/projection_check.py" "$T/projection-check.json"
for layer in 0 13 27; do
  tag=$(printf '%02d' "$layer")
  python3 -B "$N/readers.py" --capture "$N/capture" --layer "$layer" --output "$T/reader-$tag.json"
  python3 -B "$N/fixed_projection.py" --capture "$N/capture" --layer "$layer" --output "$T/fixed-projection-$tag.json"
done
python3 -B "$N/chi2.py" --capture "$N/capture" --bases "$N/bases" --output "$T/exploratory-chi2.json"
python3 -B "$R/provenance_check.py" "$SNAPSHOT" "$T" "$T/provenance-check.json"
for receipt in capture-check backing-check output-check projection-check provenance-check; do
  cmp "$T/$receipt.json" "$R/$receipt.json"
done
(cd "$R" && sha256sum -c SHA256SUMS)
~~~
