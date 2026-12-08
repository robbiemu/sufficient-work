# Local key buckets preserve the transcript and lose on paid reads

The paid reader recovered the exact shared-mark first entries, heavy rows, sampled union and adaptive stops on both SmolLM3-3B 64K PG-19 endpoints at layer 17, group 0. It read 3.85–3.94 times as many persistent key-side bytes as the physical signed selective scan. A granted pivot left the entire query bill unchanged. Granting true current-query bounds in the same layout cut traffic below the signed scan at both endpoints, while the search still bought exact rows for the pivot. [Frozen protocol](protocol.md) · [Replay](replay.py) · [Receipt](receipt.json) · [Prior projection pilot](../projection/README.md)

| Quantity | Offset 0 | Offset 383 |
| --- | ---: | ---: |
| Sealed rows | 65,024 | 65,408 |
| Exact sampled rows | 514 | 317 |
| Paid pivot rows | 58,264 | 60,136 |
| Paid proposals with or without the pivot grant | 64,958 | 65,298 |
| Paid index bytes | 1,105,408 | 1,111,936 |
| Paid query key bytes, direct BF16 backing | 17,751,296 | 17,844,608 |
| Same paid addresses priced on signed backing | 11,894,400 | 11,962,240 |
| Physical signed selective scan | 4,611,840 | 4,534,272 |
| Live-bound grant proposals | 1,741 | 784 |
| Live-bound grant pivot rows | 8 | 8 |
| Live-bound grant key bytes with charged header lines | 978,176 | 474,240 |

The ledger charges 128-byte serialized records, direct BF16 row reveals, the exact suffix, and any pivot tie rereads. It deduplicates the pivot and sample addresses with within-query retention. The signed random-reveal ledger prices those same row addresses on signed backing. The physical selective scan buys its own pivot, exponent/sign records and mantissa lines on the completed tape at the attained stop levels. An independent signed replay derived the stops while buying lines and reproduced the per-band line counts and total bytes on the completed tape. Sampled-plus-suffix value bytes and the norm-bound read are common. The live-bound grant receives outward current-query maxima without paying to compute them. It pays for the layout it traverses and for its pivot witnesses and sample refinements. [Signed reader](../../rolling-generalization/index/README.md#physical-index-compared-with-the-exact-codec) · [Adaptive signed check](signed_adaptive.py)

## Bound and stopping checks

For a decoded center \(c\) and the stored upper radius \(R_g\) of coordinate block \(g\), every member \(k\) satisfies

\[
\frac{q^\top k}{\sqrt{128}}
\ \le\ \frac{q^\top c}{\sqrt{128}}+
\sum_{g=1}^{16}\frac{\lVert q_g\rVert_2 R_g}{\sqrt{128}}.
\]

The writer bounds the distance to the actual decoded center. The reader rounds the score, products and sum outward and uses the minimum of the seal and bucket caps. A chronological clock node uses the maximum cap among the local buckets intersecting it. Its minimum mark is at most the mark of any qualifying row, so that row passes every ancestor test. The paid walk reaches the stopping levels from the acquired marks and values. All three arms at each endpoint agree with the dense reference at all 151 or 147 executed head-level checks, respectively. The largest observed weighted-RMS errors were 0.928% and 0.693% on the fixed tape. These CPU checks reproduce the published first-entry stopping rule. A new emitted-word certificate for the rolling value reader would require a separate composition. [Shared-mark argument](../../../kv-lazy-tree/head-specific/README.md) · [Directed rolling value proof](../../../../lean/KVReads/RollingValue/DirectedSnapshotOverview.md)

The independent check verified all 8,687 published records and 138,992 radius fields with exact BF16-lattice arithmetic. The recorded layout requires finite binary16 radii. A seal that alternates \(\pm65{,}536\) in one coordinate exceeds that range and the writer rejects it. [Independent check](audit.py) · [Review record](../../../../records/47352ee1-0f2f-4970-a623-f38f228a35a0.md)

In the final query's first local bucket, head 0's live maximum was \(-9.04\) and the stored cap was \(9.20\). The 18.25-logit gap multiplies the upper weight before clipping by roughly \(8.4\times10^7\). Across the fine records the median gaps were 20.55 and 21.72 logits. This is why smaller key buckets and a cheaper pivot give little benefit with this bound. The live-bound grant missed zero sampled Horvitz–Thompson mass and zero sampled rows through stopping. Even so, it left as much as 6.40% and 2.72% of a head's **ordinary** attention mass on unopened keys, respectively. K3's ordinary-mass criterion still requires its own certificate and pinned p95 comparison. [K3](../../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9)

## Publication and working state

The index published 1,105,408 B at cold construction and 2,176 B at each of the three 128-row seals at offsets 127, 255 and 383. The final resident index is 1,111,936 B, alongside 16,744,448 B of raw sealed keys. A separate build rereads 256 B of keys per added row. A fused publisher can use its incoming rows. The receipts give the raw backing and common value-norm costs separately.

The paid arm generated 130,003 and 130,745 addressed clock states. The live-bound grant generated 13,849 and 6,947. The receipt prices one write and reload of the listed scratch payloads as a sensitivity case. It also gives the comparator a separate full mark-vector round trip of 1,040,384 B and 1,046,528 B. The paid arm loses on persistent reads alone, even with that extra comparator charge and with all candidate scratch and writer charges waived. The CPU replay retains dense scratch score and event arrays and scans every seal header. That scan is linear in the number of seals. Device traffic remains unmeasured.

## Decision and next check

Stop this cap at the endpoint screen. At the final endpoint, after charging all of the present header lines and the exact suffix, a strict query-byte win can purchase at most 13,304 direct raw rows including pivot witnesses. The replay purchased 65,298. The smallest next comparison keeps the same two endpoints and memberships, derives maxima from a different paid summary such as directed coordinate-prefix bounds, and tests whether the reduced union pays for those summary lines before any holdout expansion. The live-bound grant shows the margin available to a bound of that quality.

## Reproduce

Use Python 3.12.10, NumPy 2.5.5, one BLAS thread and the [verified SmolLM3 capture](../../rolling-generalization/capture/README.md#stage-a-verified-recapture). From the repository root, set PYTHON to that interpreter, ARCHIVE to the staged PG-19 64K layer 17 archive and PACKET to this directory. Write the replay to a separate output path.

~~~sh
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/replay.py" "$ARCHIVE" "$OUT/receipt.json"
rtk proxy cmp "$OUT/receipt.json" "$PACKET/receipt.json"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/audit.py" "$ARCHIVE" "$PACKET"
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACKET/signed_adaptive.py" "$ARCHIVE" "$PACKET"
~~~
