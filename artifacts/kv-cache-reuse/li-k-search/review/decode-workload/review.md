# Independent review of consecutive CPython decode calls

**The fixed quadratic reader saved 6,375,040 backing bytes on the ordinary 1/40 workload and used 4,455,296 more bytes on the separate 5%-RMS workload.** Both comparisons use the lowest-cost registered fixed control, immediately sealed lossless full K with selectively purchased V. They include index construction from empty and sixteen cold two-head queries at each of layers 0, 13 and 27. The fixed chord reader also won the ordinary comparison, saving 2,630,528 bytes. The independently reconstructed integers agree with every cell in both author CSVs and every cost, comparison and cumulative point in the registered accounting. [Independent accounting](accounting.json) · [CSV and scope checks](receipt.json) · [Author results](../../decode-workload/README.md)

| Criterion | Fixed chord | Fixed quadratic | Immediate append full K | Quadratic saving versus append |
| --- | ---: | ---: | ---: | ---: |
| Ordinary omitted mass | 185,658,880 B | 181,914,368 B | 188,289,408 B | 6,375,040 B |
| Original weighted value RMS | 213,831,168 B | 209,505,792 B | 205,050,496 B | −4,455,296 B |

The quadratic index cost 896,640 B more to build than the immediate append archive across the three layers. Its ordinary cold reads saved 7,271,680 B. Its RMS cold reads cost 3,558,656 B more. Common original K/V ingress adds 25,190,400 B and the two-head question and answer add 73,728 B to each method. Inclusive ordinary totals are 207,178,496 B for quadratic and 213,553,536 B for append. Inclusive RMS totals are 234,769,920 B and 230,314,624 B. Every RMS method pays the same 12,582,144 B for constructing norm metadata across these three layers. [Independent cost formulas](bills.py) · [Registered comparison](../../decode-workload/plan.md)

## Layer and publication dependence

| Layer | Ordinary quadratic | Cheapest ordinary control | RMS quadratic | Cheapest RMS control |
| ---: | ---: | --- | ---: | --- |
| 0 | 69,757,312 B | Append, 61,701,376 B | 76,420,224 B | Append, 67,076,096 B |
| 13 | 83,058,688 B | Append, 71,099,136 B | 90,312,704 B | Append, 76,720,640 B |
| 27 | 29,098,368 B | Matched caps, 34,419,456 B | 42,772,864 B | Matched caps, 51,908,608 B |

The ordinary quadratic sum first beat every fixed control at the sixth long call per layer and maintained that advantage through the sixteenth. No cumulative RMS sum did so. The rule for selecting a comparator matters. As a descriptive check, taking append full K for layers 0 and 13 and matched caps for 27 uses 167,219,968 B ordinary and 195,705,344 B RMS. These mixed-layer totals are below fixed quadratic by 14,694,400 B and 13,800,448 B. The registered aggregate fixes one method across the three layers. Publishing the global fine snapshot at every intermediate seal adds 396,169,600 B across the three layers and removes the ordinary advantage. [Cumulative and mixed-layer calculations](receipt.json) · [All publication schedules](accounting.json)

## Native inputs and exact decisions

I loaded the pinned Qwen3-0.6B checkpoint and tokenizer by their nine file hashes, reconstructed both original CPython sources with the retained separators, and retokenized all 140,294 bytes. I intercepted the actual PyTorch scaled-dot-product attention call and forwarded its original arguments. All 108 query vectors and all 54 complete K/V prefix pairs matched the deposit word for word. The group-zero K/V prefixes also matched the model's returned cache after every registered singleton. Across 34 batches and 28 layers, I checked 28 initial causal-flag calls, 420 calls with explicit additive causal masks and 504 single-query calls whose available keys were exactly their causal prefixes. The 16,386 earlier IDs and all 12 overlapping layer/position captures matched. The model ran on CPU in BF16, with four intra-op threads and one inter-op thread. [Native checker](native.py) · [Per-call native receipt](native.json)

The independent issuer reconstructed each fine index, spectral stream, optional norm stream, true-maximum search, exact ticket bounds, shared purchase order and individual-head stopping checkpoint. It recomputed the affected block from all surviving rows at each key purchase. A dense postcondition checked the true residual budget and directed ticket sums at 552,276 block/head evaluations. Both ordered retained-ID hashes, both FP32 output hashes, the exact purchased-row unions and every source charge matched on all 324 compact two-head decisions. The 648 compact head outputs account for 82,944 checked FP32 words. Independently selecting the first passing full-score and eager prefixes checked another 432 head outputs and 55,296 words. All 324 ordinary head results passed the mass gate. The largest direct bound on the omitted fraction was 1.276621%. All 324 RMS head results passed the value gate, with a largest independent error bound of 1.042945% of original attention-weighted value RMS. [Decision reconstruction](decisions.py) · [Receipt reconciliation](reconciliation.json) · [Original-word accuracy checks](receipt.json)

The decision and codec programs share earlier independent review primitives. The BF16 arithmetic, radix-128 interval evaluator and exact issuer come from the aggregate-mass audit. The block majorants and scratch ledger come from the compact audit. The seven frame bit layouts use the key-codec audit's independent C implementation. The new native replay, extended reader orchestration, complete append metadata, causal writer, accounting and comparisons were developed for these eighteen calls. The separate port run intentionally executes the frozen compact and eager kernels to test what data they can access. The allocation run deliberately remeasures the author's codec. [Aggregate arithmetic](../aggregate-mass/arithmetic.py) · [Compact review](../small-scratch/review.md) · [Codec implementation](../key-codecs/planes.c) · [Input identities](inputs.sha256)

## Paid inputs, writer and metadata

A second replay opened fresh, prefix-length K and V files for each compact and eager call, with a new set of purchased addresses. Each ordinary operator received an inaccessible norm channel. A cap operator also received an inaccessible spectrum channel. All 324 compact, 108 eager and 216 append two-head executions reproduced the same decisions with only their funded source inputs. The append runs included both sealing policies for both criteria and freshly decoded every frame on every call. All compact K purchases completed before the first original pooled V read. Within a two-head call, overlapping IDs were paid once. The early and long pools at all three layers selected the compressed nibble format, so the compact port could hard-code that same convention at all six snapshots. The frozen global fine header leaves the plane/nibble choice implicit for general inputs. [Source-port checker](isolation.py) · [Layer 0 ports](isolation-00.json) · [Layer 13 ports](isolation-13.json) · [Layer 27 ports](isolation-27.json)

I generated and strictly inverted 2,688 block-frame candidates and 378 complete-prefix candidates. Every published candidate size, digest and winner matched. The seven-way aligned-size tie chose the smallest codec ID. For each of 381 intermediate fine seals I also rebuilt the raw plane and nibble forms, their compressed sizes, the spectral mean/radius hashes and the value norm packet. A second writer actually read and updated separate seekable original-key, descriptor, directory and frame streams. Its 384 seal ledgers matched item by item. Through 128 seals it spent 7,042,304 B at layer 0, 7,305,472 B at layer 13 and 7,230,336 B at layer 27. [Independent frame serialization](backing.py) · [File-backed writer](directories.py) · [Writer and directory receipts](directories.json)

For \(g\) sealed key blocks with total selected frame length \(F\), the append writer spends \(32768g+F+128(4g+1-\lceil g/16\rceil)\) B. Each append reads and writes the 128-byte descriptor and writes a directory line. The first of sixteen entries in a directory line opens a new line, while each subsequent entry reads the existing line before rewriting it. The cold K reader needs \(128+128\lceil g/16\rceil+F+256(n-128g)\) B. Its frame headers carry the geometry and codec ID. The billed descriptor and end pointers suffice to restore the original K words. Separate file reads verified the descriptor, directory and frame stream at the sixteenth and seventeenth seals and at both early and long reporting boundaries. [Boundary traces](directories.json) · [Full cost computation](bills.py)

At zero-based position 16,384, layer 27, immediate append reads 128 B of descriptor, 1,024 B of directory, 2,971,392 B of frames and one 256-byte raw tail K. Its original full-K issuer buys 33,280 B of V, including the unchanged 129-row forced V tail, for a 3,006,080 B ordinary call. Quadratic buys 514 original K rows and 501 original V rows, with 1,060,608 B of fine metadata and 32,896 B of spectra. It spends 1,353,344 B. At the same position in layer 0 the corresponding figures are 4,403,072 B quadratic and 3,601,152 B append. [Layer 27 decisions](decisions-27.json) · [Layer 27 frames](backing-27.json) · [Layer 0 decisions](decisions-00.json) · [Layer 0 frames](backing-00.json)

One format boundary concerns noncanonical input. On a synthetic signed-zero block, the valid winning frame has a 66-byte DEFLATE payload. Increasing the declared length to 67 and placing an unused byte after the compressed stream retains the 256-byte frame and the decoded words in the production parser. The strict independent parser rejects the unused byte. All published native frames passed strict decoding and matched the canonical writer hashes. [Reproducible boundary](directories.json)

## Working memory and scope

Across the 48 long two-head calls, quadratic recorded 774,178,014 B of private logical accesses for ordinary and 927,340,678 B on the separate RMS workload. Its named private peak per long call ranged from 634,562 through 661,760 B. The named common buffers spanned 7,297,106 through 7,433,688 B. These counters and the source-byte endpoint describe different resources. The twelve separate allocator samples reproduced all twelve winner-decode peaks and eleven of twelve seven-candidate encoder peaks exactly. The remaining encoder peak differed by 80 B. Whole-prefix encoder peaks reached 90,019,186 B. Device traffic and latency require a corresponding implementation and hardware trace. [Per-call scratch reconciliation](reconciliation.json) · [Allocator repeat](memory.json)

These are offline alternatives on one teacher-forced dense trajectory, with two shared query heads in group zero and three designated layers. Earlier CPython results informed the choice of this history. Four positions per layer overlap the previous experiment and fourteen long positions per layer extend it. Later queries follow the original dense model state. The established guarantees are the per-head mathematical attention certificates on the captured words and the charged transfers in this immutable-source, cold-reader, reusable-scratch model. The prior review documents the frozen issuer's finite arithmetic guards. This evidence supplies one workload result for Li/K. General settlement and historical K3 latency percentiles remain separate questions. [Registration](../../decode-workload/registration.json) · [Earlier arithmetic boundaries](../small-scratch/review.md)

## Evidence identities and reproduction

| Evidence | SHA-256 |
| --- | --- |
| Registered plan | b9659ff213875f3b7789c06acda621a9f49bdef5d5269805a34b205674d525aa |
| Registered policy index | f4348bc23ddacb3a87d11cfae41159e5c15773cf0ff7cfa601509e70bec7b87f |
| Registration | 4cf837b079ca60acf9819c9d0ba4d9ced74c50c5df7ba7f074e2c6741e755535 |
| Extended capture manifest | 8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913 |
| Author evidence index | cc8d61a542ef959d938d22970ed655ddc793bbb9ecfd214805445c70526e05a6 |
| Author final index | 038512e74c946b5d9bf1f782bdeebfaaa3467443753ec2c7c282a4ca9cc5cd8f |
| Author accounting | 9344e86f41e150653eae5d0155a89b9b55cb6da6e3b634766160be34137522fc |
| Independent native receipt | ed061b504a0b06519b4ba4e15732936491770bd0976c8f9efc236bd0e40744b1 |
| Independent accounting | c18169e2848a83d7cb2a05cabf03a5e2e642b5c7e93ea4fc308d996aeae08e1a |
| Independent review receipt | c07e635267fb03ff9995df3c929e8e05b80a616da378be9c9817ee3acbdb2418 |
| Review input index | 868c7e9e335f3ffb402be79364d649d0888691c00128da3e6d5dae30f8574808 |

Run from the repository root. Both this review's inputs.sha256 and SHA256SUMS use repository-root-relative paths. The author indexes use their own directory as the base. The native command requires the pinned offline model snapshot and its original CPU environment. The inputs index identifies all nine native files through the capture manifest. Hash checks, native replay and reader/codec replay can also run separately. The temporary outputs below leave the deposited receipts available as comparison inputs.

~~~sh
S=artifacts/kv-cache-reuse/li-k-search
R=$S/review/decode-workload
D=$S/decode-workload
PY=../native-capture-venv/bin/python
MODEL=../native-model-cache/models--Qwen--Qwen3-0.6B/snapshots/c1899de289a04d12100db370d81485cdf75e47ca
M=8b16d2e291fb81ec6e10e9b795b9ab45882dd073ce3962b88758b3e58aff5913
T=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
sha256sum -c "$R/inputs.sha256"
sha256sum -c "$R/SHA256SUMS"
"$PY" -B "$R/native.py" "$MODEL" "$M" --output "$T/native.json"
cmp "$T/native.json" "$R/native.json"
for layer in 0 13 27
do
  label=$(printf '%02d' "$layer")
  for checker in backing decisions isolation
  do
    "$PY" -B "$R/$checker.py" "$layer" "$M" --output "$T/$checker-$label.json"
    cmp "$T/$checker-$label.json" "$R/$checker-$label.json"
  done
done
for checker in reconcile directories
do
  "$PY" -B "$R/$checker.py" "$M" --output "$T/$checker.json"
done
cmp "$T/reconcile.json" "$R/reconciliation.json"
cmp "$T/directories.json" "$R/directories.json"
"$PY" -B "$R/bills.py" --author-accounting "$D/summary.json" --output "$T/accounting.json"
cmp "$T/accounting.json" "$R/accounting.json"
"$PY" -B "$R/memory.py" "$M" --output "$T/memory.json"
"$PY" -B "$R/verify.py" --output "$T/receipt.json"
cmp "$T/receipt.json" "$R/receipt.json"
~~~
