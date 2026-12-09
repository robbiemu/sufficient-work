# MiniMax Sparse Attention 2 and certified retrieval

MSA2 scans the entire causal history in its index branch. It stores one learned pooled key per four tokens, scores those keys in FP16, takes the maximum over windows and index heads, and selects 128 blocks of 16 tokens. Pooling reduces the index cache and score work by four at fixed index dimensions. The candidate count and query score work still grow linearly. Its sampled Top-k threshold is verified against the full candidate score set. The reported 8× FP8 decoding applies to sparse attention kernel throughput against MSA under the respective models' head configurations. [Architecture and score](https://arxiv.org/html/2612.07395v1#S2.SS2) · [Key compression](https://arxiv.org/html/2612.07395v1#S3.SS4) · [Top-k and kernel measurement](https://arxiv.org/html/2612.07395v1#S4.SS2)

MSA2 trains an index branch and a shared-KV main branch. Its KL loss aligns distributions conditioned on retained blocks. Even exact conditional alignment leaves the original probability mass outside them unconstrained. For a four-row illustration, choose a live query orthogonal to the pooling probe. Four keys can project to live logits (0, 0, 0, 0) or (ln 4, −ln 4, 0, 0) with the same zero pooled vector. With 160 units of unnormalized opened mass, the two missed ordinary fractions are 4/164 and 6.25/166.25. They straddle the 2.5% cutoff considered in K3. [KL training](https://arxiv.org/html/2612.07395v1#S3.SS2.SSS2) · [K3 cutoff example](../../../../records/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md)

The closest proof connection is Appendix G's centroid residual bound. A native index can add an outward residual cap to the pooled score, then certify a bound on the live maximum. For the shared-mark walk, compare per-head pivot-shifted logit caps against the active threshold and the node minimum mark. A conservative exclusion at a node protects exact first-entry membership. The loose residual radius already cost more than the signed scan on both of our 64K endpoints. Learned ordering could be tested as a prefetch hint behind the same native checks. A cheaper certified native cap or better region selection would still be required for a gain in paid discovery. [Appendix G](https://arxiv.org/html/2612.07395v1#:~:text=Formulation%20and%20worst%2Dcase%20score%20bound) · [Paid bucket controls](../native-buckets/README.md) · [Li §7](https://arxiv.org/html/2610.24991v1#S7)

## A measured consequence for the serving pilot

On each of the 22 frozen SmolLM3 64K layer-17 group-0 development queries, reconstruct the sealed value union from the earned first-entry transcript. Compare exact 256 B row gathers with an aligned 4 KiB fetch for every touched 16-row page. Hold the exact suffix, output masks, and shared norm charge fixed. This is an address and transfer-size calculation on frozen operands. It assumes cold page fetches with reuse within one call and adds no timing or device claim. [Page replay](msa2_page_screen.py) · [Per-call results](msa2-page-screen.json)

| Offset | Sealed rows selected | Pages touched | Extra V bytes with pages | Split saving against signed with row gather |
| --- | ---: | ---: | ---: | ---: |
| 0 | 514 | 277 | 1,003,008 | −1,152 B |
| 382 | 944 | 485 | 1,744,896 | −977,920 B |
| 383 | 317 | 116 | 393,984 | 722,048 B |

Sealed value traffic grows from 2,402,816 to 18,432,000 B across the 22 calls, or 7.67×. Charging pages only to the split arm shrinks its gross aggregate win from 23,444,992 to 7,415,808 B and turns five wins into losses. Charging both arms the same exact V page policy preserves their key-byte difference. Gather exact rows into bounded compute tiles to preserve the row-level policy while testing the attention kernel separately from discovery.

MSA2 prefetches with a target layer's own indexer, fed from two layers earlier. Directly reusing IDs from an earlier layer hurt multi-key retrieval even with more than 60% overlap. Even their target-layer lookahead without retraining lowered the RULER-32K multi-key score from 81.8% to 70.2%. For frozen native models, a future timing comparison can use early hints to schedule work while leaving pivot, directed checks, shared marks, and completions on the current operands. Its ledger would include unused prefetch reads and temporary capacity. [Lookahead](https://arxiv.org/html/2612.07395v1#S3.SS3) · [Direct reuse ablation](https://arxiv.org/html/2612.07395v1#A4)

With the linked packets and verified development archive, set `PACKET` to this directory, `ARCHIVE` to the development layer-17 NPZ, and `OUT` to a writable scratch directory.

~~~sh
rtk proxy env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONPATH="$PACKET/../progressive-prefix:$PWD/artifacts/kv-cache-reuse/rolling-generalization" "$PYTHON" -B "$PACKET/msa2_page_screen.py" "$ARCHIVE" "$PACKET/actual_22.json" "$OUT/msa2-page-screen.json"
rtk proxy cmp "$OUT/msa2-page-screen.json" "$PACKET/msa2-page-screen.json"
~~~
