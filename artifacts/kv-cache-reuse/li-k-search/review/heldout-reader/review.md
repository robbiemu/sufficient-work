# Independent reader review on the Holmes text

**Verdict — reproduced.** The frozen progressive index beat the globally packed eager four-bit reader at the default finite first level on **9 of 12** preselected two-head calls. The complete 1/40 ordinary-mass reader, mass-only RMS issuer and value-aware RMS issuer each cost more than the matched globally packed eager method on every call. The ordinary gate’s index plus original-key bill beat the dense raw BF16 key scan on 11 calls. The exception was layer 0 at 4,097 rows, where it cost 1,112,064 B against 1,048,832 B. [All independently reconstructed comparisons](summary-check.json)

The sealed method was `a79271a295b9403acc59cd997cd276d9bc1685dbccdea1d606b7d910ebc396d5` and the capture manifest was `82cf6b3e8a3e096b359278b262de7b0a86f21125ce68cad17925d41a9dabf536`. The selection plan fixes the Sherlock Holmes text, Qwen3-0.6B revision, group zero, both dimension-128 query heads, layers 0/13/27 and all four positions. A separate offline model-forward audit recovered the original words. I ran all six registered method families on all three layers. Every one of the 18 generic receipt files matched byte for byte. [Selection plan](../../heldout-native/design.md) · [Recorded policy freeze](../../heldout-native/execution.json) · [Independent model-forward and provenance audit](../heldout-capture/review.md) · [Input hashes](inputs.sha256)

## Candidate and certificate costs

| Request | Lazy wins against globally packed eager | Lazy wins against all raw K plus selected V | Lazy wins against all globally packed K plus selected V |
| --- | ---: | ---: | ---: |
| Default marked candidate set | 9/12 | — | — |
| 1/40 ordinary missed mass | 0/12 | 4/12 | 4/12 |
| 5% original RMS using mass alone | 0/12 | 2/12 | 0/12 |
| 5% original RMS using value-norm codes | 0/12 | 4/12 | 2/12 |

Layer 27 at 16,385 rows shows the cost difference. The first level cost 639,900.024 expected B against 1,133,625.360 B for globally packed eager. On the supplied fixed tape it purchased 107 low lines, 130 original keys and 130 original values. The physical bill was 574,080 B of index, including the 384 B descriptor and directory, and 33,280 B each of K and V. Maximum preparation had already bought 20 of those low lines. Adding a complete external 53-bit mark tape would cost 107,776 B. Both readers receive the same original row marks and the same original tail and source staging conventions. [Exact expectation, IDs and line-level replay](layer-27.json)

For the same query, the ordinary deterministic rule bought 4,063 of 4,064 low lines and cost 1,884,800 B against 1,871,360 B for globally packed eager. The value-aware RMS rule bought every low line and cost 2,591,744 B against 2,578,176 B. Across the panel the ordinary rule omitted at most three low lines. Both RMS rules bought every low line on every call. The lazy and eager executions returned identical ordered retained IDs and FP32 words for each head at each stopping request. The ordinary rule certified the 1/40 target on all 24 heads. The value-aware RMS rule certified 1/40 at its own stop on 20 heads. Its largest reproduced dense error enclosure was 0.00386728 times the original attention-weighted RMS. The mass-only RMS rule’s largest enclosure was 0.00114647. [Layer 0](layer-00.json) · [Layer 13](layer-13.json) · [Layer 27](layer-27.json)

A separate dense diagnostic evaluated the actual ordinary mass omitted by the default fixed marked set plus the retained tail. Seven of the eight layer-27 heads already had true omission at most 1/40, as on the development text. Its sole failure here was head one at 4,098 rows, with true omitted fraction 0.0254877. One layer-0 head also passed, giving eight of 24 overall. Dense hindsight does not give the reader an inexpensive certificate. In the optional continuous categorical analysis, the projected packed lazy bill beat globally packed eager on the two long layer-27 calls, and beat globally packed original keys plus the same accepted-value law on ten calls. The two short layer-0 calls lost the latter comparison. These are outward expectations under the specified rejection protocol. [Higher-precision mass and categorical intervals](summary-check.json)

## Independence and scope

I reused the independently implemented BF16 decoder, directed exponential arithmetic, exact finite mark floors, original-address source ports, compressed packet builder, maximum search, deterministic tournament ordering, full-key control and FP32 observer from the development review. The adapter selects this capture by its full digest. It translates generic receipt containers into the previously audited checker’s input shapes. Every query decision still uses the same reader code. I checked the 120 static variant/call combinations and the two progressive readers, then executed all 72 eager/lazy pair-level deterministic closures. A post-decision observer recovered every published dense RMS ceiling integer from original BF16 words. The independent tabulation also matched every field of all twelve rows and every aggregate in the published summary. [Reader adapter](run.py) · [Independent tabulation](summarize_check.py) · [Sealed development review](../local-envelope/review.md)

The index author froze the executable before running it on this text. The second capture had already been collected. The time ordering is supported by the local execution record. During a K3 cross-reference check before sealing my development review, the evolving top-level report displayed one sentence giving the second panel’s headline win count and matched closure losses. I had already written and exercised the independent readers and the additional development codec before seeing that sentence. I first opened the second panel’s capture, receipts and summary after sealing the development review at `0543863f360e763e210993762a1c0b8ac650b0e575db9619369e36e0660d2f63`. A subsequent rendering-only correction preserved that review and every numerical or executable byte. This was an independent audit with limited prior knowledge of the headline. [First development seal](../local-envelope/original/SHA256SUMS-first-seal) · [Current development seal](../local-envelope/SHA256SUMS)

This is a second text with the same model, KV group and correlated prefix schedule. The measurements count cold source/index reads with free query scratch. The high plane is scanned at every query. Latency, generalization to other models and the original pinned SmolLM3 p95 benchmark remain open. [Full subject report](../../heldout-native/README.md)

## Reproduction

From the repository root, use Python 3.12.16, NumPy 2.3.5 and the zlib runtime from the development review. The commands write fresh results into a temporary directory.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
S=artifacts/kv-cache-reuse/li-k-search
R=$S/review/heldout-reader
M=82cf6b3e8a3e096b359278b262de7b0a86f21125ce68cad17925d41a9dabf536
T=$(mktemp -d)
sha256sum -c "$R/inputs.sha256"
for layer in 0 13 27; do
  tag=$(printf '%02d' "$layer")
  python3 -B "$S/local-envelope/panel.py" --capture "$S/heldout-native/capture" \
    --manifest-sha256 "$M" --layer "$layer" --output-dir "$T/generic"
  python3 -B "$R/run.py" --layer "$layer" --output "$T/layer-$tag.json"
  cmp "$T/layer-$tag.json" "$R/layer-$tag.json"
done
python3 -B "$R/summarize_check.py" --receipts "$T" --generic-replay "$T/generic" --output "$T/summary-check.json"
cmp "$T/summary-check.json" "$R/summary-check.json"
(cd "$R" && sha256sum -c SHA256SUMS)
~~~
