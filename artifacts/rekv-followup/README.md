# RefineKV follow-up

This sprint starts at post-merge main `f5e997abc7401e8858237a5cd9d0b5b4fc533692`. The original ReKV result remains the existence theorem against common fixed orders. The three follow-ups address the stronger initial-list comparator, decoder opportunity, and measured execution. [Research node](../../investigation/a595f4a2-f8d7-40b1-809e-8f879e21c343.md)

## ReKV1 · When refresh beats switching

On four constructed BF16 caches, every original Eq. 4 head list and the shared list put 96 decoys before every target page. All initial observations agree. After opening the 160 common pages, the refreshed ranking puts the required target ahead of those decoys. One refresh reaches 224 pages on the grid. Free switching among the initial lists requires at least 315 with every-page stopping, even with advance knowledge of the world. The best common fixed order averages 307.5. These bounds are attained.

Including the output write, the resident refresh costs 4,824,944 B, saving 336,016 B in each cache versus raw-only switching and 213,136 B on average versus the arbitrary common order. Additional initial lists sorted by margin or by margin plus distortion can bypass the decoys. The result and its assumptions were independently checked. Lean verifies the concrete input and certificate, both rankings, prefix unions, the stop counts, and the byte bounds. [Proof and replay](theory/result.md) · [Lean](../../lean/KVReads/RefineKV/Switching/README.md)

## Decision after the held-out replay

The sixth panel uses four new PG-19 books and four new RULER seeds. The table's active comparisons use the 64 layer-0/group-0 cases from those eight prompts. The 128 deep groups in the fixed guard comparison use layers and profiles stated in the linked report.

| Candidate and comparison | Additional pages avoided | Cost evidence | Decision |
| --- | ---: | --- | --- |
| Live cover versus the fixed policy frozen on the fifth panel | 15 on 64 active groups, with 7 of 8 prompt totals better | 237,824 B net on the held-out panel | Retain as a frozen comparison |
| Live cover versus the best tested fixed sensitivity | 3 pooled, with PG-19 losing 1 and RULER saving 4 | 38,144 modeled bytes saved pooled. The separate 32-group live proposal adds 9.48 µs at paired p95 | Keep adaptive kernel integration gated |
| Live versus frozen gains with the same observed deficits and cover | 0 on the fresh panel. The fifth panel saved one page | The tested gain change leaves the fresh byte bill equal under resident storage | Use frozen gains in the next pressure-driven control |
| Direct stacked guard on the deeper frozen fixed orders | 9 on the 128 held-out groups | Adds 160 B to persistent state and 512 B per compact round trip. Saves 84,736 modeled bytes after that traffic | Next fixed-path guard comparison |
| Certified prefix versus the existing box for exact ranking | Same opened pages in all compared batches | 22.35% less modeled selection traffic in held-out layer 27. The box wins in layer 0 | Keep as a layer-aware selection alternative |

The strongest-fixed sensitivity chooses a forecast for each workload after seeing the panel. The original frozen control remains the prospective comparison. The finite beam found five extra one-page witnesses in five independent fresh prompts. Its candidate and depth limits leave other possible policies open. [Decoder report and exact counts](opportunity/README.md) · [Certified-prefix replay](stability/README.md)

On Spark, a read-only page and its coefficient lines add 1.09–2.92 µs median for the 32-group screen, depending on address reuse. The measured fixed FP64 guarded opening adds roughly 198 µs in that implementation. These costs are batch timings for the corresponding paths. Uneven page savings across groups can leave the slowest group unchanged. The useful next device step is to reduce the fixed exact stage's arithmetic, then measure the direct guard in that stage under real residency and compare with timed dense and packed exact controls. The held-out deep fixed comparison ran 6,229 guard checks to save nine openings. A cheap rejection test on the local part can skip the square roots on prefixes that still fail when both nonnegative root terms are dropped. Its device cost and coverage need measurement. A faster fixed stage and a larger paired margin would justify integrating the frozen-gain feedback cover. [Device report](device/README.md)
