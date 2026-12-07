# Layer-13 whole key records

Commit `cd2a99f71a3226c7a119c3f5137653f484e9cf67` supplies the original growing layer-13 replay and its native captures. The comparator is its static 2% coded value reader with a complete exact packed key scan. The tolerance is 5% of original BF16 attention-weighted value RMS per head. A layer invocation adds both six-head groups. One charged line is 128 bytes. Cold construction, raw appends, decode seals, and the complete modeled query traffic enter the joint bills.

## Exact aggregate diagnostic

The 158-invocation sample uses offsets 0, 1, 7, 31, 63, 95, 127, 159, 191, 223 and 255, plus both sides of each decode seal. The replay verified the native Q/K/V and rounded each sealed cache into the original physical formats. It reproduced the static reader's selected-mask and output hashes, cut, selected count, bounds and per-query byte fields for both groups. The same-mask diagnostic prices a hypothetical source of sufficient weight aggregates only on tiles with zero selected values. Each such 128-row tile can use its known mass times the value center and an outward weighted centered residual radius, without its rowwise keys, values or correction spool. The hypothetical aggregates could preserve the mathematical stop at the same mask, subject to rechecking floating arithmetic in the replacement reader. The diagnostic estimates the removable record and spool lines under free discovery of these weights and this mask.

The key-only paired p95 delta was −6.01028 percentage points of original joint BF16 traffic. Removing the zero-correction spool writes too gave −6.35229. All 158 layer invocations had a key-record opportunity. The per-group warm ranges of wholly unopened tiles were 0–250 and 21–217. The largest measured ordinary mass in the dark tiles was 3.8166% and 2.6209% of a head's full mass. [Per-call sample receipts](route4-sample) · [Sample aggregation](route4-sample-summary.json)

## Paid reader and arithmetic

Each sealed tile adds a physical 9,088-byte mixed-width affine key proxy and per-row upward residual norms. The per-history 256-byte format header stores coordinate widths. At the first call the allocation uses the first sealed tile's key spreads and maximum cold-query magnitude across the six heads. It starts each coordinate at two bits and greedily allocates up to twelve, at a mean of four bits. The first tile and cold query are already available at initial publication. The codec serializes each tile's 128 BF16 coordinate minima, signed exponents for powers-of-two steps, packed code bits and two half-precision upward error-norm fields per row. The seal writer uses the same source read as the matched static writer. Each decode seal appends its proxy records.

Every warm call reads the prior call's page order and only the lowest-ranked one-eighth of proxy records, rounding the count up. The preceding call's nomination is the maximum across heads of nominal normalized page mass. The cold and seal calls publish the ordering from their exact scan. At each new query, directed dot products on the decoded affine points and the least of two Cauchy–Schwarz radii enclose every score in the visited proxies. The two caps use the original and quantizer-step-scaled residual norms. We close a candidate tile only through the proposal budget, then open every remaining exact key record directly through the baseline's Deflate format. Closed tiles do not touch any line of that exact packed record.

For exact true weights \(w_i\), tile mass \(m\), nominal mass \(M\), BF16 coded-value center \(c\), upper mean-rounding error \(\gamma\), and upper spectral bound \(\sigma\) for rows \(v_i-c\), use the residual of the emitted \(x\). A closed tile's contribution after the nominal \(M(c-x)\) has norm at most
\[
R\sigma+m^+\gamma+\max(m^+-M,M-m^-)\|c-x\|_2.
\]
The quantity \(R\) upper bounds the centered true weight vector norm, using both score-to-weight endpoints around the proxy mean as an arbitrary reference constant. The term proportional to \(m^+\) covers the value center's directed error against its true mean. The existing quantized residual, priority bins and selected low-error coded value records apply only to opened exact-key tiles. There, add the norm bound for quantization and the unread residual rows, plus the interval width of the exact computed weights. The suffix always supplies both exact BF16 operands and contributes its directed weight uncertainty. The emitted division and accumulation rounding are charged in the bound. A directed lower denominator and directed lower coded energy certify the coded-vectors' weighted RMS error. The original-code guarantee follows from \(0.02+(1+0.02)e\), with \(e\) the coded-domain bound. The output gate returns the charged static reader if the attempt's certificate exceeds 5%.

The ordinary unopened mass ratio uses published \(m^+\) on the closed tiles and directed weight sums on the open exact tiles and suffix. For their respective sums \(U\) and \(L\), the bound is \(U/(U+L)\), rounded upward. This calculation adds no read to the output reader's bill or alters its placement and value choices. A finite-panel check compares this bound with a separate native dense evaluation and tests it against 2.5%. A key-side comparison charges the actual packed read, all routing and synopsis traffic and all certificate summary reads used in a routed selection, even the shared value fields. Writer traffic is separate in this key-side view.

The bill also includes fixed directories, the value reads, region scratch, two-stage thresholding and compressed spools, and preserves the failed scan if it needs a complete static retry. All groups are combined before the statistics. The fully physical exact packed and quantized synopsis cache records round-trip. The scratch bill models serialized line transfers. The dense audit uses the same captured operands after decisions. The software records leave device latency and closed-loop generation unmeasured. The numerical scope is the pinned native operand regime. A finite BF16 stress fixture with directed exponent overflow raises during bound evaluation before it can dispatch an exact completion. The synopsis writer also requires representable upward norms. [Independent review and range witness](review/README.md)

## Original growing panel

The original cohort uses three nominal context lengths, 16K, 24K and 32K. Each of twelve disjoint histories has 256 measured offsets, with cold start and two decode seals. An all-page proxy scan with average five-bit width first showed some real warm wins and substantial losses. A causal shortlist of average-four-bit pages then reduced those tolls. The original two-group regional replay serves as the ablation. Across all 3,072 invocations it saved 257,081,856 B against static in the summed lifetime bill and increased paired p95 in every context cell. All 36,864 head outputs certified within 4.898%, with zero fallback.

The fixed dispatch routes group 1 through the regional reader and keeps group 0 on the exact-key static reader. It saved 413,761,152 B over the full 33,356,963,328 B static bill, with lower lifetime traffic on all twelve histories and 2,811 per-invocation wins. Group 0 used 16,957,113,856 B and group 1 used 15,986,088,320 B. Group 1 closed 2–32 whole 128-row records per warm call. Its largest output certificate was 4.8975233% and largest dense-audited error was 1.02105% weighted RMS. The two table columns are marginal p95s as percentages of joint raw BF16 K+V traffic, and the final column is the p95 of the paired difference in percentage points. The choice to route only group 1 used this source cohort's smoke samples. This full replay checks the procedure across all its reached steps.

| Workload and context | Static p95 | Dispatch p95 | Paired p95 change | Total dispatch delta B |
| --- | ---: | ---: | ---: | ---: |
| PG-19 16K | 50.39% | 50.71% | +0.70445 pp | −26,095,872 |
| PG-19 24K | 48.52% | 47.86% | −0.35502 pp | −80,907,776 |
| PG-19 32K | 46.27% | 45.67% | −0.39204 pp | −103,824,896 |
| RULER 16K | 46.94% | 47.24% | +0.56065 pp | −36,239,232 |
| RULER 24K | 48.50% | 48.08% | −0.16304 pp | −79,053,952 |
| RULER 32K | 44.94% | 44.62% | +0.03096 pp | −87,639,424 |

For example, the two-group ablation at RULER seed 76, offset 24, closes 32 exact key tiles in each group. It buys 291,072 synopsis bytes per group and avoids 741,504 and 743,936 exact key bytes. The net joint saving is 489,344 B. At PG-19 book 15562, offset 25, the identical shortlist size closes just eight and fourteen records after paying its synopsis and needs more selected value traffic. The resulting joint loss is 841,984 B. [Original full aggregation and calls](route4-full-summary.json)

## Ordinary missed mass and disjoint transfer

On the 256-step source cohort, the group-1 route closed 70,834 tiles across 3,036 warm invocations. Its largest certified unopened fraction was 0.628411%. The largest BF16 dense-measured fraction was 0.093815%. The 18,216 warm routed heads all cleared 2.5%. There were no retries. The added mass calculation preserves all closed masks, value masks, output bounds and byte bills of the 1/8 reader. The receipt checker also compares the rounding of the ordinary bound with exact rational division of the exported endpoints. [Main ledger](mass-full-summary.json) · [Receipt checks](mass-extension-check.json)

A separate native panel supplies twelve disjoint capture histories and every one of their 64 reached offsets. The fixed group dispatch, format, 1/8 shortlist and proposal limit carry over at the same values. All histories pay cold construction and the five reached decode seals land on separate RULER histories. All 9,216 head outputs certified at 5%. Across 751 warm invocations the reader left 17,071 whole key tiles unread, with 6–32 per query. The largest certified unopened mass was 0.608056%, and the largest measured was 0.084442%. All 4,506 warm routed heads clear 2.5%. The largest issued output bound across both groups was 4.89736% and the largest dense-audited output error was 1.12845%. [Transfer ledger](mass-transfer-summary.json)

The paid dispatch used 9,132,115,968 B versus 9,194,506,112 B for matched exact-key static. Group 0 used 4,897,473,792 B in both arms. Group 1 went from 4,297,032,320 B to 4,234,642,176 B. It won 631 of 768 layer invocations and all twelve history sums. Every paired p95 change was positive on the transfer panel.

| Workload and context | Static p95 | Dispatch p95 | Paired p95 change | Total dispatch delta B |
| --- | ---: | ---: | ---: | ---: |
| PG-19 16K | 51.11% | 51.62% | +0.90431 pp | −3,548,672 |
| PG-19 24K | 50.17% | 50.30% | +0.72479 pp | −9,046,400 |
| PG-19 32K | 47.92% | 48.24% | +0.43578 pp | −15,700,224 |
| RULER 16K | 52.21% | 52.48% | +0.99702 pp | −2,912,128 |
| RULER 24K | 49.88% | 49.96% | +0.19684 pp | −14,175,744 |
| RULER 32K | 51.27% | 50.79% | +0.30983 pp | −17,006,976 |

The conservatively charged key-side p95 was 71.74677% of a full raw BF16 key scan on the main panel and 72.13098% on transfer. The complete packed static key scan used 71.17414% and 71.13684%. These charges include the regional value fields used for making the key-read decision. The synopsis occupies 9,088 bytes per sealed 128-row tile and 256 format bytes per routed group. Synopsis publication cost 20,796,416 B on the source cohort and 20,641,920 B on transfer, separate from the key-side p95. The route reads a linear number of exact and proxy records.

## Transfer tail and narrower shortlists

At the transfer's pooled paired p95, RULER seed 14 at offset 4 closed 11 of 16 nominated tiles. It saved 255,360 exact K bytes, paid 145,664 B for the synopsis, paid 104,576 B more for V, and added 92,288 B of regional and routing scratch and 18,688 B of existing selection scratch. The net loss was 105,856 B. RULER 24K's nearest paired p95 was seed 41 at offset 25. It saved 395,776 exact K bytes and paid 218,368 proxy bytes, 55,424 extra V bytes and 170,112 combined scratch bytes. The net loss was 48,128 B. [Per-cell attribution](mass-transfer-decomposition.json)

Two narrower shortlists used the same causal ordering on the original development sample. Across 122 warm layer invocations, the 1/16 reader won ten calls and its paired p95 changes were +0.20450 points for PG-19 and +0.38142 for RULER. The 1/32 reader won zero calls and its paired changes were +0.49387 and +0.56176 points. Both certified every output and cleared 2.5% missed mass. Smaller lists also reduce exact key closures. The streaming reader below tests the full-page scratch cost by aggregating exact opens during the key pass. [1/16 summary](route4-sixteenth-dev-summary.json) · [1/32 summary](route4-thirtysecond-dev-summary.json)

## Streaming scratch and enforced mass gate

The streaming reader keeps the 1/8 routing, score enclosure and value-selection rule. Its five six-head regional fields occupy one 240-byte record per shortlisted tile. Exact opened tiles contribute directed total lower mass and energy, a global upper mass-width term and the value residual bounds as they are loaded. The only additional exact-page tape holds six binary64 nominal mass values, at 48 bytes per tile. It supplies the final weighted-center numerator and previous-call ranking. The implementation charges that tape, the shortlist record passes, sorting, the priority mask and accumulators. The exact pass builds the same directed cut histogram while creating the actual compressed or verbatim residual records. The second pass decodes only residual records with selected values. Per-query charged scratch decreased by 64,384–132,224 B in the three-history pilot. The 48-byte tape charge assumes a fused write and read. The NumPy replay revisits the array. Charging one more aligned traversal retains lifetime savings of 683,440,000 B on the source and 128,769,024 B on transfer. [Independent scratch sensitivity](review/stream-sensitivity.json)

Before selecting values, the reader tests its directed ordinary missed-mass upper bound at 2.5%. If any head exceeds the limit, the same cache reader opens every remaining exact key record and the certificate uses zero unopened mass. Already read keys are represented in the residual spool. The forced equal-value case starts with a tentative upper near one. The enforced gate reads one additional 8,448 B packed exact key record, bounds missed mass by zero and returns the bit-identical vector. [Gate witness](stream-guard/mass-guard.json)

All 3,036 main and 751 transfer warm routed queries preserved the original 1/8 exact key closures, value masks, cutoff, next page order and emitted binary64 vectors. Exact K, synopsis, selected V, and compressed residual record bytes also matched. No measured query needed a mass-gate refinement or an output fallback. The full scratch reduction was 297,520,640 B on the main panel and 73,233,536 B on transfer. The largest issued ordinary bounds were 0.628411% and 0.608056%. [Decision and byte checks](stream-extension-check.json)

The main panel saved 711,281,792 B over matched static, with 2,943 of 3,072 joint wins and lower lifetime traffic on all twelve histories. Group 0 used 16,957,113,856 B. Group 1 used 15,688,567,680 B. The full main joint marginal p95 fell from 48.56% to 48.14% of raw BF16 K+V. The paired p95 improved in both workload pools, by 0.07181 points for PG-19 and 0.12634 for RULER. Its charged key-side p95 was 71.01476% of full raw BF16 key bytes against 71.17414% for scanning every packed exact key. [Streaming main ledger](stream-full-summary.json) · [Complete receipts](stream-full/)

The transfer panel saved 135,623,680 B, won 693 of 768 layer invocations and lowered all twelve lifetime bills. The charged key-side p95 was 71.34193% versus 71.13684% for the complete packed key scan. The full paired p95 remained positive in each transfer cell. The 32K PG-19 cell and 24K and 32K RULER cells had lower marginal and paired p95s among warm invocations. [Streaming transfer ledger](stream-transfer-summary.json) · [Complete receipts](stream-transfer/)

| Workload and context | Main paired p95 change | Transfer, all phases | Transfer, warm only |
| --- | ---: | ---: | ---: |
| PG-19 16K | +0.31550 pp | +0.51250 pp | +0.38055 pp |
| PG-19 24K | −0.74595 pp | +0.33185 pp | +0.19695 pp |
| PG-19 32K | −0.78500 pp | +0.04125 pp | −0.09396 pp |
| RULER 16K | +0.17114 pp | +0.60728 pp | +0.41054 pp |
| RULER 24K | −0.55246 pp | +0.02830 pp | −0.31126 pp |
| RULER 32K | −0.27274 pp | +0.01522 pp | −0.11042 pp |

Giving synopsis publication no charge on transfer leaves the 24K PG-19 paired p95 at +0.19695 points. Giving the entire cold and seal delta no charge also leaves +0.19695. The 24K RULER paired p95 changes to +0.00157 with free synopsis publication, zero with free initial and seal deltas, and −0.31126 warm only. This distinguishes PG-19's positive warm tail from the RULER case. [Publication diagnostic](stream-transfer-free-publication.json)

The source-frozen admission screen charges a static switch for refreshing the next rank and maintaining prior state. It reduced pooled transfer paired p95 to +0.13978 points while all six cells remained positive. Even a free retrospective switch yields zero in each cell using the recorded arm bills. The screen preserves measured regional decisions after a static predecessor, which can differ in a native switched replay. [Causal admission and retrospective ceiling](admission/README.md)

## Follow-through on the transfer tails

The later 1.5% proposal allowance lowers joint key-side p95 below a complete packed key scan on both panels. Removing the value-selection reserve retains the directed 5% output and 2.5% ordinary mass gates. That reader saves 752,059,776 B on the main and 147,536,896 B on transfer. Paired p95 falls in both workload pools on main, and in PG-19 32K and RULER 24K and 32K on transfer. Both 16K transfer tails and PG-19 24K remain positive. The new selected-V counterfactual locates enough value-read headroom to overcome those warm tails on the measured masks. [Budget and reserve follow-through](budget-screen/README.md)

## Index space and peak serialized scratch

The supplemental persistent index reserves one 256-byte format header, 9,088 bytes per sealed tile and an aligned two-byte rank entry per tile for group 1. At the largest observed prefix that is 2,317,696 B of synopsis and 512 B of rank. Each new tile appends 9,088 B of synopsis using the static writer's source pass. The phase receipt separates cold construction, warm appends, seals, synopsis, rank traffic and query charges. The scratch count sizes one copy of each named live tape and spool with no slot-reuse credit. Cold and seal capacity includes rank construction buffers in addition to the existing static spool. For the original streaming setting the modeled peaks are 357,376 B and 384,000 B for groups 0 and 1 on main, and 358,912 B and 383,232 B on transfer. The receipt reports their exact locations and the phase bill. [Capacity and phase receipt](stream-footprint.json) · [Reproduction code](stream-extension/footprint.py)

## Small exact-word boundary

The witness embeds two BF16 coordinates in width 128. Its first two keys are (7.5, 0) and (8.5, 0). Their values are +1 and −1 in the first value coordinate. Other keys fix the coordinate grid and have very low scores at query (8, −8). Swapping these two keys preserves every byte of the four-bit synopsis, including the row-error caps. It also preserves the exact page mass and the value summary. The dense outputs are approximately −0.339523 and +0.339523 with weighted RMS about 0.9999994. Any common output fails the 5% tolerance on at least one input. The checked guard opens the tile. With every value equal to +1 instead, the same proxy opens zero exact key records, leaving 99.9999999984% ordinary mass on the closed page while emitting exactly +1. [Witness source](witness.py) · [Witness receipt](witness/witness.json)

## Replay

Run from the repository root at the commit above with Python 3.12.10 and NumPy 2.5.5. Use an empty output directory on each invocation. The examples use environment variables that name the scratch packet, checkout, Python and two local capture roots.

```sh
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/region_screen.py" "$REPO" "$GROWING_BF16" \
  "$NEW_OUT/sample" --jobs 4 --paid-bits 4 --adaptive --route-fraction .125 --regional-budget .010
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/region_screen.py" "$REPO" "$GROWING_BF16" \
  "$NEW_OUT/both" --jobs 6 --paid-bits 4 --adaptive --route-fraction .125 --regional-budget .010 \
  --all-offsets --trust-archive
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/summarize.py" "$NEW_OUT/both" "$NEW_OUT/both-summary.json"
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/witness.py" "$REPO" "$NEW_OUT/witness"
```

The governing growing manifest SHA-256 is `70eefc4d30803cbfc1abd4101877a8c296fd42a8d2de25e36d9e1e482869fce0`. The former layer-13 manifest is `9f9fa2ba5d7eda1d6d7d381eccf3c7c0565850c29531c82c596c61f078320ee5`. The rebuilt hybrid SHA-256 is `b8c70e60c0f8cedbb2228144ca9eb8cdd94914d411dc4590884e89f9eee85f68`. Every case receipt includes its distinct compressed capture and per-array BF16 digests, matched baseline source digests and baseline receipt digest. The archived full-case comparator uses published exact static calls, with an independently rerun comparator sample. The transfer comparator replays matching static records with the growing append code on the earlier native inputs.

```sh
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/mass-extension/region_screen.py" "$REPO" "$GROWING_BF16" \
  "$NEW_OUT/main-mass" --jobs 4 --paid-bits 4 --adaptive --route-fraction .125 --regional-budget .010 \
  --all-offsets --trust-archive
rtk proxy "$REPLAY_PYTHON" -B "$REPO/artifacts/kv-cache-reuse/growing-layer13/replay.py" \
  "$TRANSFER_BF16" "$REPO/artifacts/kv-cache-reuse/layer13-holdout/manifest.json" \
  "$NEW_OUT/transfer-static" --jobs 4 --development
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/mass-extension/region_screen.py" "$REPO" "$TRANSFER_BF16" \
  "$NEW_OUT/transfer-mass" --jobs 4 --paid-bits 4 --adaptive --route-fraction .125 --regional-budget .010 \
  --all-offsets --trust-archive --manifest "$REPO/artifacts/kv-cache-reuse/layer13-holdout/manifest.json" \
  --baseline-dir "$NEW_OUT/transfer-static"
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/mass-extension/summarize.py" \
  "$NEW_OUT/transfer-mass" "$NEW_OUT/transfer-mass-summary.json"
```


Run the streaming check with the same manifest and comparator options as above. Set `STREAM_INPUT` for the chosen local capture root and `STREAM_MANIFEST` and `STATIC_CALLS` for its baseline records.

```sh
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/stream-extension/region_screen.py" "$REPO" "$STREAM_INPUT" \
  "$NEW_OUT/stream" --jobs 4 --paid-bits 4 --adaptive --route-fraction .125 --regional-budget .010 \
  --mass-limit .025 --all-offsets --trust-archive --verify-reference \
  --manifest "$STREAM_MANIFEST" --baseline-dir "$STATIC_CALLS"
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/stream-extension/summarize.py" \
  "$NEW_OUT/stream" "$NEW_OUT/stream-summary.json"
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/stream-extension/witness_guard.py" "$REPO" "$NEW_OUT/guard"
```

The complete per-history ledgers are compressed in this directory. The aggregators and the independent audit read plain JSON. Set `RECEIPTS` to an empty scratch directory and unpack the ledgers there. The compressed transfer static baseline keeps its original format.

```sh
rtk proxy mkdir -p "$RECEIPTS/transfer-static"
for run in route4-sample route4-full route4-sixteenth-dev route4-thirtysecond-dev mass-full mass-transfer stream-full stream-transfer stream-pilot \
  budget-screen/epsilon-.005 budget-screen/epsilon-.01 budget-screen/epsilon-.015 budget-screen/epsilon-.02 \
  budget-screen/source-.015 budget-screen/transfer-.015 budget-screen/transfer-.02 \
  budget-screen/margin-source-.015 budget-screen/margin-transfer-.015 budget-screen/margin-full-.015
do
  rtk proxy mkdir -p "$RECEIPTS/$run"
  rtk proxy gzip -cd "$REGION_PACKET/source/hybrid_engine.py.gz" > "$RECEIPTS/$run/hybrid_engine.py"
  for file in "$REGION_PACKET/$run/"*.json.gz
  do
    base=${file##*/}
    rtk proxy gzip -cd "$file" > "$RECEIPTS/$run/${base%.gz}"
  done
done
rtk proxy cp "$REGION_PACKET/transfer-static/"*.json.gz "$RECEIPTS/transfer-static/"
(
  cd "$RECEIPTS"
  rtk proxy shasum -a 256 -c --quiet "$REGION_PACKET/SHA256SUMS.cases"
)
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/stream-extension/summarize.py" \
  "$RECEIPTS/stream-transfer" "$RECEIPTS/transfer-summary.json"
rtk proxy cmp "$RECEIPTS/transfer-summary.json" "$REGION_PACKET/stream-transfer-summary.json"
rtk proxy "$REPLAY_PYTHON" -B "$REGION_PACKET/stream-extension/footprint.py" \
  "$RECEIPTS/stream-full" "$REPO/artifacts/kv-cache-reuse/growing-layer13/calls" \
  "$RECEIPTS/stream-transfer" "$RECEIPTS/transfer-static" "$RECEIPTS/stream-footprint.json"
rtk proxy cmp "$RECEIPTS/stream-footprint.json" "$REGION_PACKET/stream-footprint.json"
```

The transfer producer records environment-dependent timing and worker RSS. Verify the pinned input manifests, selected masks, bounds and billed lines when rerunning generated comparator receipts. [Pinned replay configuration](policy.json) · [File digests](SHA256SUMS)
