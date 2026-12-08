# Layer-13 streaming admission screen

This receipt screen asks whether a source-frozen gate can remove the paired-p95 regressions of the fixed group-1 streaming reader on the disjoint transfer panel, while keeping lower lifetime traffic in each workload-context cell. Group 0 stays at its measured packed static bill. The paired difference is computed after adding both groups, normalized by that invocation's combined raw BF16 K+V bytes, then ranked with the nearest-rank p95. The screen reads 12 histories of 256 source calls and 12 disjoint histories of 64 transfer calls. The source fit and transfer evaluation are separate CLI stages. The results pin each receipt SHA-256 and the evaluator SHA-256.

## Admission and charges

The stateless sweep uses the sealed-page count, raw suffix size and time since last cold or seal publication. These are available from the current invocation and cache metadata. A raw append occurs at every reached warm offset, so elapsed time since raw append has no variation. The past-observation sweep also allows either the previous admitted regional call's closure fraction or the latest selected arm's value-read bytes normalized by its raw value length. It reads no extra K or V for the gate. The sweep uses neither workload/identity labels, current exact scores or masks, current closures and regional bills, nor the other arm's bill for its choice. Workload labels define reporting cells. The fixed stream's paid prior order remains the source of candidates when reporting already observed regional receipts.

Every modeled stateful warm gate charges one 128-B read and one 128-B write. Cold/seal charges one reset write. Every warm skip uses the static bill and charges exact page-rank refresh, calculated as two aligned passes over six binary64 page masses, two aligned passes over an eight-byte sort tape, and one aligned write of a two-byte rank per page. It assumes the static score pass can supply the masses without further K or V reads. The static and measured regional bills already include their raw appends and all original named traffic. Cold and seal retain the measured static construction/seal bill, synopsis publication, and exact rank publication. The receipts show no output retry and no missed-mass refinement. The evaluator verifies these properties for its pinned inputs.

A warm static predecessor can publish a different order from the regional predecessor's approximate normalized masses. The screen grants subsequent regional calls their original nominations, closures, decisions and traffic. The results estimate the fixed-receipt opportunity with declared refresh costs. Static-selected output vectors and changed-order regional decisions require a new operand replay for a production policy.

## Source freeze and transfer results

The source sweep tested 36 stateless and 96 past-observation policies. No candidate simultaneously achieved paired p95 at most zero and negative lifetime delta in all six cells. The selected stateless policy routes all warm group-1 calls. The selected stateful policy skips a warm query after a regional predecessor closed fewer than 75% of its nominations, except that offsets divisible by eight always probe and a static predecessor allows the next query to probe. Both policies were frozen before transfer. The freeze receipt SHA-256 is `410ad462b69fccb5539da30f6c3f27655886a500a633b3ed1c2f4300a5c9e292`.

| Transfer cell | Fixed paired p95 (pp) | Past-observation paired p95 (pp) | Past-observation lifetime delta (B) | Warm fixed-arm wins / 128 total calls |
| --- | ---: | ---: | ---: | ---: |
| PG-19 16K | +0.51250 | +0.48189 | −11,457,280 | 113 |
| PG-19 24K | +0.33185 | +0.19797 | −21,195,648 | 112 |
| PG-19 32K | +0.04125 | +0.08783 | −31,700,608 | 121 |
| RULER 16K | +0.60728 | +0.32747 | −11,187,712 | 105 |
| RULER 24K | +0.02830 | +0.08846 | −25,282,304 | 121 |
| RULER 32K | +0.01522 | +0.08809 | −32,315,008 | 121 |

The stateful screen skipped 38 of 751 warm queries and reduced bytes by 133,138,560 B, compared with 135,623,680 B under the fixed reader. All 12 history bills fell. It charges 754,688 B in refresh and 194,432 B in state traffic, while retaining 20,641,920 B in synopsis publication, 6,656 B in cold/seal ranks and 774,144 B of two-group raw appends. The fixed and stateful pooled paired p95s are +0.24603 and +0.13978 pp.

The 16K context skip with fixed publication and charged warm rank refresh saves 104,504,704 B globally. Both disabled cells lose at lifetime scale, by 4,147,968 B in PG-19 and 4,124,544 B in RULER. They would tie static if a permanently disabled mode also abandoned rank and synopsis production. The fixed regional arm saves 11,822,336 B and 11,024,128 B in those respective cells.

## Warm-tail boundary

On PG-19 book 26493 at offset 49, the warm fixed receipt closes 15 of 24 nominations. It saves 347,776 B of packed K and pays 218,368 B for synopsis, 94,464 B in extra selected V and 84,480 B in other traffic, a loss of 49,536 B. This is the cell's nearest-rank warm p95 (+0.19695 pp). The preceding call closed 19 of 24 nominations, so the 75% gate accepts this losing call. It skips offset 50, whose fixed arm lost another 130,048 B, at a modeled 21,888-B refresh plus 256-B gate cost. These offsets illustrate why lagged closure can sometimes detect a loss cluster and still miss the leading loss.

A retrospective minimum of the two observed arm bills per warm call, with free skips and measured cold/seal publication held fixed, gives exactly zero paired p95 in all six transfer cells and reduces 138,890,880 B overall. To get a strictly negative nearest-rank p95 in a 128-invocation cell requires 122 strictly negative invocations. Every cell has fewer than 122 strictly negative warm regional receipts, and each cold/seal receipt adds cost. The free-skip minimum therefore cannot get a strict improvement using these fixed arms. The charged retrospective minimum saves 137,986,176 B with a positive p95 in every cell. These bounds apply to the choice between the recorded arm bills and declared skip charges. A different regional order, a rank repair that pays no traffic on some skipped calls, or a different publication contract changes that comparison.

## Replay

Unpack the complete stream ledgers into `RECEIPTS` using [the producer commands](../README.md#replay). The freeze and transfer outputs reproduced byte for byte. [Source freeze](source-freeze.json) · [Transfer receipt](transfer.json)

```sh
screen="$REGION_PACKET/admission"
rtk proxy "$REPLAY_PYTHON" -B "$screen/gate.py" freeze "$RECEIPTS/stream-full" "$RECEIPTS/source-freeze.json"
rtk proxy cmp "$RECEIPTS/source-freeze.json" "$screen/source-freeze.json"
rtk proxy "$REPLAY_PYTHON" -B "$screen/gate.py" evaluate "$RECEIPTS/stream-transfer" "$RECEIPTS/transfer.json" --frozen "$RECEIPTS/source-freeze.json"
rtk proxy cmp "$RECEIPTS/transfer.json" "$screen/transfer.json"
```
