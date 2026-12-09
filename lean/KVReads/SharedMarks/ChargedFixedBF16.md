# Charged bounded-envelope retrieval

`ChargedPacketReader.charged_bounded_envelope_retrieval` formalizes Theorem 1 of the [fixed-BF16 manuscript](../../../drafts/shared-mark-retrieval-fixed-bf16-v2.pdf). The inputs are one exogenous call, finite BF16 query, key, and value words, a published coordinate-extrema header, and a uniform bound on the paid envelope ratio. Key dimension and head count are positive. The number of heads, levels, value coordinates, confidence budget, and ratio bound are fixed in the growth argument.

`readCall` installs the header once and processes the addressed gap stream in order. A funded visit copies missing key and value payloads into its cache and updates the retained mark prefixes. The call returns one receipt with packed FP32 arrays, original row purchases, and the work of its reached operations. Dense completion makes one shared copy of the original pool and issues for the remaining heads. Its key bill also covers any funded cache fills from the unfinished band.

| Manuscript argument | Lean declaration |
| --- | --- |
| Exact shifted BF16 score, paid header, and installed grid | `ChargedScores.shiftedDot_score`, `ChargedPacketReader.prepare_spec` |
| Independent fair streams and the complete joint tape | `ChargedSeedCall.seed_fair_prefix_mass`, `ChargedGapLaw.rawMarks_tapeLaw` |
| Funded geometric gaps, complement ranks, stops, and cached comparisons | `ChargedPacketReader.ae_cachedMeteredVisits`, `ChargedSeedCall.live_mask_law` |
| Centered moments, earned risk, and terminal issue | `ChargedAccuracy.centeredMoments`, `ChargedAccuracy.lengthScaledRisk` |
| Actual emitted FP32 arrays and directed dense completion | `ChargedPacketReader.readCall_bits`, `ChargedWords.Word.bits_injective`, `ChargedPayloadWork.densePass_spec` |
| Original physical key and value reads including dense completion | `ChargedPacketReader.readCall_rowReads_le_live`, `ChargedPacketReader.expected_rowReads_of_live` |
| Reached gap and local prefix work | `ChargedSeedCall.meteredGapBill_le`, `ChargedPacketReader.receipt_markWork_eq` |
| Addressed cache scans and rank work fit the same receipt allowance | `ChargedPayloadCache.metered_cacheScans_le_bookWork` |
| Address bookkeeping, payload work, and dense cap tail | `ChargedPacketReader.bookWork_le`, `ChargedPacketReader.makeReceipt_sparseBill_le`, `ChargedPacketReader.makeReceipt_denseBill_le`, `ChargedReader.expected_denseCharge` |
| Same exact receipt across successful precision limits | `ChargedPacketReader.readCall_unique`, `ChargedPacketReader.completedReceipt_eq` |

The complete tape is the coupling witness in the proof. The reader gets finite bit streams through the gap and mark interfaces. The finite precision limits witness almost-sure termination of the unbounded run. Each successful observation returns the same issued words and charges. The probability bound refers to the packed arrays and uses the original weighted value RMS for each head. The expected-work theorem applies to the receipt's schoolbook addressed-bit bill.

Build from `lean/` and inspect the theorem's transitive axioms.

```sh
rtk proxy lake --wfail build KVReads.VerifyChargedBF16
rtk proxy lake env lean -DwarningAsError=true KVReads/VerifyChargedBF16.lean
```

The executable fixtures cover immediate dense dispatch, insufficient gap fuel, a paid proposal whose mark hits or misses, and overrun with a funded key prefix. The FP32 fixtures cover signed zero, subnormal ties, the subnormal-to-normal transition, a normal midpoint, and the maximum BF16 magnitude. Calls with a raw installed header use zero key coordinates for the small executable fixtures. Positive-dimensional fixtures exercise the reader from a supplied header. The theorem proves the raw-header correspondence for every positive key dimension.

The length-scaled second-moment reader is the mathematical result under K. The archived native seal results use separate implementations and have their own ledger. [Frozen replays](../../../artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/reference/REPRODUCE.md)
