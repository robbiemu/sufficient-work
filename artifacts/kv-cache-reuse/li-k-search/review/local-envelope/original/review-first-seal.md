# Independent review of local score envelopes on the development capture

**Verdict — reproduced on the frozen development panel.** With one shared 53-bit mark per original row, the lazy packet reader used fewer expected cold source/index bytes at Li’s default first threshold than the globally packed eager four-bit reader on **8 of 12** two-head calls. It won all four layer-13 and all four layer-27 calls. For each of the three deterministic stopping requests, the globally packed eager reader cost less on **all 12** calls while returning identical ordered retained IDs and FP32 words. For the ordinary 1/40 gate alone, lazy metadata plus original key reads beat the uncompressed BF16 key scan on all 12 calls. These conclusions concern different requested outputs and different explicitly priced comparators. [Full comparison counts and per-call bills](comparisons.json) · [Subject packet](../../local-envelope/README.md)

I verified the 37-file subject manifest `7fe9fe7eb1d49d7241b3e92183a404f7a026b4801c43844666be140b32c2b66e`, the 16-entry policy/source manifest `a79271a295b9403acc59cd997cd276d9bc1685dbccdea1d606b7d910ebc396d5`, and the capture manifest `a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686`. The frozen generic entry point reproduced all 18 development measurements. Its packing wrapper points to its own preceding progressive wrapper. Both that reference and the standalone subject reference have the correct digest. Every remaining measurement field agrees. The source is Qwen3-0.6B, group zero, both dimension-128 query heads, with all original BF16 words from layers 0, 13 and 27 on the Alice text. Earlier independent model-forward verification covers these same archives. [File and replay checks](replay-check.json) · [Independent capture provenance](../native-screen/review.md)

## What a first-level saving buys

| Layer | Rows | Lazy expected B | Globally packed eager expected B | Actual lazy B on fixed tape |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 4,098 | 295,008.082 | 294,591.260 | 296,192 |
| 13 | 4,098 | 300,517.200 | 328,512.761 | 300,160 |
| 27 | 4,097 | 208,601.368 | 327,195.254 | 208,256 |
| 27 | 4,098 | 212,393.734 | 327,736.771 | 211,712 |
| 27 | 16,385 | 650,320.814 | 1,135,065.051 | 651,648 |
| 27 | 16,386 | 643,599.137 | 1,135,563.126 | 643,200 |

At layer 27 and 16,385 rows the pool has 16,256 original IDs and the tail has 129. The mandatory compressed endpoint/high packets, prefix descriptor and directory consumed 563,072 B. Maximum preparation bought the tail, original pool row zero and 34 of 4,064 low lines. Both heads hit row zero on the supplied tape. The final fixed execution had paid 172 low lines, 130 original keys and 130 original values. The physical ledger is 585,088 B index + 33,280 B keys + 33,280 B values. The expected number of additional low lines after preparation is 126.935650. Each acquired address remains staged across the two heads. [Detached nested replay](nested-27.json) · [Concrete compressed backing reads](packet-27.json)

At this call a separate full 53-bit input tape occupies 107,776 B, including padding. Adding it gives 758,096.814 expected B. The cheapest tested complete four-bit code-only stream with free geometry, scoring and candidate selection costs 986,752 B. The analogous inequality holds on all four layer-27 calls, including both smaller external tapes of 26,368 B. Queries themselves occupy 512 B. Deterministic FP32 output occupies 1,024 B per pair. Variable first-level output can be priced at 12 logical bytes per head hit for an original ID and integer dot. The source/index column excludes query inputs, output writes, local mark generation, heap operations and working-memory traffic. [Packed-tape and code comparisons](comparisons.json) · [Input tape encoder and decoder](common.py)

The earlier static chronological two-bit coordinate-only variant gave 251,196.353, 275,052.040, 832,275.368 and 769,264.550 expected B on layer 27. Adding the residual norm to its coordinate cells increases the corresponding full bills. The original static clustered layout pays a 32-bit source ID per slot and rebuilds when the pooled prefix changes. The nested packet is chronological and seals its two planes once per complete 128-row block. [Original static layout and gate replays](static-27.json) · [Independent variance splits and complete byte construction](static_wire.py)

## How the ledger and probabilities were checked

I reconstructed BF16 values as signed integers in units of the smallest native subnormal. Independent encoders reproduced the chronological and clustered permutations, byte order, BF16 extrema, rounded centers, outward radii, padded fields and packed original-coordinate codes. I tested signed endpoint corners, true residual lengths and original integer dots. The ten static variants passed 2,426,880 query/row upper inequalities across the twelve calls. The nested comparisons checked both coarse ≥ fine and fine ≥ original. Original keys and values lived behind separate aligned ports. A query could acquire source row data by its chronological ID. A second maximum search compared whole unopened pages with an ordered collection of refined rows. It recovered the same original opening order, including ties and the retained window. [Backing and exact arithmetic](common.py) · [Static readers](static.py) · [Nested readers](nested.py)

The independent weight evaluator encloses one reduced exponential by rational alternating Taylor sums. It bounds its square-root argument on a dyadic grid, then multiplies precomputed binary factors with outward integer arithmetic at 160 bits. Both ends gave the same 53-bit floor for every decisive nonzero gap. A positive gap of one at exponent −53 gives exactly one fewer ticket than a maximum, although ordinary binary64 exponential rounds to one. Adjacent integer gaps around the half-weight threshold also give different floors. Four-row line reach was summed by inclusion–exclusion. In 4,096 small enumerated tapes a sample page was bought on 3,736 tapes. One tested tape bought an original key that later failed both heads, and another bought only the low line. On the shared row, the union probability was 1/8. Independent head marks would have given 15/64. [Finite equality and rejection controls](boundary.json)

For continuous categorical draws the no-probe probability through a head’s requested acceptances is \\( [(D-W_G)/(D-W_G+C_G)]^L \\) for the field’s row group. An accept outside that group competes with the first probe inside it. All other attempts return to the same comparison. I evaluated this law for low lines, rejected or accepted original-key proposals, and accepted values, and multiplied the miss probabilities across independent heads. The 112-bit outward occupancy intervals fit the subject’s intervals. The packed lazy bill was 15.62–46.21% of raw K/V. It beat the globally compressed full-key preparation plus the same value law on 12 calls and the matched globally packed eager four-bit reader on two. These are expected backing reads for the stated continuous rejection protocol. The implemented fixed-tape and FP32 executions are separately identified in the receipts. [Probability and value checks](probability.py) · [Directed categorical comparisons](comparisons.json)

My append writer consumed individual original rows. At each seal it created one immutable packet, updated two bytes in the appropriate directory line and issued a new descriptor. I decoded actual compressed bytes with separate descriptor, directory and fixed-stride body ports. Unwritten part-slot space contained a poison byte. The 127 seals through 16,385 rows read 4,161,536 original key bytes. Layer 27 reserved 1,105,792 B and occupied 1,083,264 B of score index. Optional norm publication added 32,512 B and a separate 4,161,536 B of value construction inputs. Scratch can be substantial. At this length two 16-byte-per-row upper tables alone occupy 520,192 B, and an exact two-head dot table occupies 262,160 B. The subject’s deterministic value scratch reserves another 4,194,560 B. The experiment measures cold backing lines and permits retention across each call. Hardware latency, scratch spill traffic, codec throughput and end-to-end append/query amortization remain unmeasured. [Persistent construction and detached packet decoder](packet.py) · [Writer and line evidence](packet-27.json)

I also fixed one additional reversible packing before measuring its outcomes on this development panel. It orders each leaf’s bits by bit plane, coordinate and original row. Each method receives the transform at its applicable granularity, with an actual spare directory bit identifying a transposed compressed high packet. All inverse codes agree. The alternative leaves the 8/12 default comparison intact. At layer 27 and 16,385 rows it gives 622,672.814 B for lazy and 1,120,473.051 B for globally packed eager. The fixed experiment and this later sensitivity support comparisons to the named encodings. [Pre-outcome sensitivity plan](packing-sensitivity-plan.md) · [Lossless control and results](packing-sensitivity.json)

## Ordinary mass and FP32 output

The first-level marks do not establish the required ordinary-mass certificate. On the fixed tape, layer 27’s static two-bit upper fractions are 0.975–0.995. A dense observer finds that **seven of the eight actual layer-27 omitted fractions are already at most 1/40**. At 16,385 rows the two fractions are 0.023786108 and 0.022395576, while the available upper certificates are 0.983591561 and 0.994943415. The exceptional layer-27 head is head zero at 16,386 rows, with true fraction 0.030296050. The 16 layer-0/13 heads all exceed 1/40 on that tape. This identifies a specific gap between the available upper bounds and the mass of the retained sets. A paid certificate would still have to establish the bound at query time. [Higher-precision rational true-mass intervals](comparisons.json)

I executed each static stopping rule separately against its own cold backing ports. The original static diagnostic computes all three predicates together and displays each rule’s projected stopping bill. The separated readers matched all 360 pair-level static closures and all 480 emitted static RMS vectors. For the adaptive scheme I used an independent tournament tree for the highest remaining cap and signed-coordinate lower bounds on every possible fine descendant. It reproduced all 72 eager/lazy pair executions, both ordered retained sets per call, the FP32 words and the actual paid norm/index/K/V lines. For the ordinary gate, the lazy algorithm consumed at least 991/992 low lines on the short calls and 4,052/4,064 on the long ones. For the mass-only RMS output it consumed every low line. [Detached per-criterion execution](adaptive.py) · [Layer 0](adaptive-00.json) · [Layer 13](adaptive-13.json) · [Layer 27](adaptive-27.json)

For the 1/40 ordinary criterion, retained lower mass \\(A\\) and omitted upper mass \\(U\\) suffice when \\(39U\\le A\\). Forty equal-weight rows with one nonzero value illustrate the output distinction. Omitting that one row satisfies the mass limit exactly, while returning zero incurs \\(1/\\sqrt{40}\\) of the original RMS. For the stronger mass-only RMS gate, the total weight deficit bound \\(E\\) gives \\(\\chi^2(p'\\Vert p)\\le E/A\\). The gate uses \\(512E\\le A\\). For the value-aware gate, the stored norm upper bounds are within a factor of 129/128 of the actual norms. Its integer test bounds unrounded error by 23/500 of the original RMS. Its condition \\(E\\le A\\) bounds the remaining nearest-FP32 rounding cost by 1/256 of that RMS, giving total below 1/20. I independently rounded rational coordinates by exact comparisons among adjacent FP32 words, including tie and subnormal controls. The native issuer canonicalizes a rounded zero to positive zero, including negative underflow. Its RMS claims use the numerical value of those actual words. A separate dense observer used 160-bit weight enclosures on the original words. [Stopping and rounding arguments](../../local-envelope/proof.md) · [Independent FP32 observer](probability.py)

A direct baseline acquired every original key, ranked by exact original score and bought only the union of values required by the same output gate. With raw keys, the adaptive local ordinary and value-aware RMS methods each won six of twelve full-bill comparisons. Giving the baseline its actual globally compressed BF16 keys reduced those counts to four and three. At layer 27 and 16,385 rows the lazy value-aware output cost 2,104,576 B, the globally packed eager four-bit output 2,090,624 B, and the compressed full-key baseline 3,479,296 B. At layer 0 on that length the corresponding costs were 5,863,808, 5,770,368 and 4,188,928 B. For the earlier static whole-norm-wire convention, the all-key baseline at those two layers cost 4,292,480 and 5,287,552 B. The independently checked original value counts were 254 and 4,141. [Full-key implementation](allkey_control.py) · [Comparisons](comparisons.json) · [Separate verification of both static baseline counts](../root-controls/all-keys.json)

## Tested boundaries and scope

The initial value-aware test exhausted its queue when every original value was zero. It also failed when a positive value occurred only at a zero-floor weight. I reproduced both failures and preserved the initial source. The frozen adaptive correction charges all 192 keys and 192 values, totaling 98,944 B with its index/norm streams on each fixture. Both FP32 results are zero. The positive-energy case has independent normalized error at most \\(149\\times10^{-12}\\). The original static diagnostic continues to expose its exhausted value-only assertion. [Preserved sources](original/README.md) · [Exact failures and amended charges](boundary.json)

The frozen static compact decoder has a further reproducible limit. On a 128-row all-zero pool followed by a tail with a unit coordinate, all true pool dots are zero, and the chosen pool and tail grids have exponents 127 and zero. NumPy attempts to represent the scale \\(2^{127}\\) in an int64 multiplication before multiplying the zero array. Each static code width raises `OverflowError`. The frozen progressive reader decodes the native words on the combined grid directly and returned the right maximum in both heads after the 64 tail keys. All six eager/lazy deterministic policies completed on this same fixture. The development claims concern successful executions on the named words and stated integer ranges. The static implementation has no general finite-BF16 termination guarantee. [Reproducible controls](boundary.py) · [Separate boundary verification](../root-controls/boundaries.json)

These are development calls from one known model, text, group and set of positions. The policy reads a linear high plane even when it opens very few low lines. The original K3 criterion asks for ordinary-mass bounds and p95 key-side traffic on its pinned decoder traces. The separate SmolLM3 packed comparison and hardware timing remain open. [K3 criterion](../../../../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [Original packed-trace requirement](../../../rolling-pilots/length-scaled-regions/paid-query/split-packing.md)

## Reproduction

From the repository root, the following uses Python 3.12.16, NumPy 2.3.5 and the recorded zlib build. The independent code reads the subject’s receipts for assertions, with original K/V arithmetic and cold ports implemented separately. The commands write fresh outputs to a temporary directory.

~~~sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
P=artifacts/kv-cache-reuse/li-k-search/local-envelope
R=artifacts/kv-cache-reuse/li-k-search/review/local-envelope
C=artifacts/kv-cache-reuse/li-k-search/native-screen/capture
M=a38914dea61295c3566d3a8ab1ba8b0f50c1c34d4e88c43fe05cee9730560686
T=$(mktemp -d)
sha256sum -c "$P/SHA256SUMS"
sha256sum -c "$P/frozen-panel.sha256"
for layer in 0 13 27; do
  tag=$(printf '%02d' "$layer")
  python3 -B "$P/panel.py" --capture "$C" --manifest-sha256 "$M" --layer "$layer" --output-dir "$T/panel"
  python3 -B "$R/nested.py" --layer "$layer" --output "$T/nested-$tag.json"
  python3 -B "$R/packet.py" --layer "$layer" --nested "$T/nested-$tag.json" --output "$T/packet-$tag.json"
  python3 -B "$R/static.py" --layer "$layer" --output "$T/static-$tag.json"
  python3 -B "$R/adaptive.py" --layer "$layer" --output "$T/adaptive-$tag.json"
  python3 -B "$R/allkey_control.py" --layer "$layer" --subject "$T/panel/allkeys-$tag.json" --output "$T/allkeys-$tag.json"
  for check in nested packet static adaptive allkeys; do
    cmp "$T/$check-$tag.json" "$R/$check-$tag.json"
  done
done
python3 -B "$R/verify_subject.py" "$T/panel" "$T/replay-check.json"
python3 -B "$R/boundary.py" --amended --output "$T/boundary.json"
python3 -B "$R/packing_sensitivity.py" --output "$T/packing-sensitivity.json"
python3 -B "$R/aggregate.py" --output "$T/comparisons.json"
for check in replay-check boundary packing-sensitivity comparisons; do
  cmp "$T/$check.json" "$R/$check.json"
done
(cd "$R" && sha256sum -c SHA256SUMS)
~~~
