# Independent replay of selective key planes and centered value reads

Reviewed the sources at `eda48b7fa944d70c9bf6cc8c53ad1610204168ba`, the fourth-panel freeze `92a99b7c…`, and the fifth-panel freeze `4533bca9…`. The full hashes in `replay_review.sh` bind the sources, the store geometry and the two value policies. The independent Codex reviewer used Python 3.12.10, NumPy 2.5.5 and zlib 1.2.12. The native computation uses host CPU arithmetic.

## Independent checks

`audit_wire.py` parses the actual bytes in mode order from the 28-byte stage descriptor and the 128-byte-aligned packed directories. It decodes BF16 high bytes, fixed-width low codes, protected coordinates and exact residual pages separately from the candidate reader. On the 2,698-class 16K RULER history it reproduced all original group-1 words for all four uniform complete wires and the protected layout. The protected wire had a 329,344-byte coarse scan and 900 residual lines, each costing 128 bytes. The minimum complete control used 415,360 bytes. The model charges a 128-byte shared layer header. The staged descriptor, two group modes, section lengths, class count and prefix length fit within that charge.

For each finite BF16 pre-RoPE component, deferring four low fraction bits preserves sign and exponent. The two boundary words determine the numeric endpoints, including negative and subnormal values. Under the captured native operation order, multiplication by a fixed BF16 factor is monotone with its sign. Round-to-nearest-even binary32 multiply, BF16 rounding, binary32 addition and final BF16 rounding all preserve the resulting order. Each rotated coordinate therefore attains its minimum and maximum at a pair of endpoint coordinates. Using each coordinate's extrema together may widen a dot interval because the two coordinates can require different completions. This retains enclosure. The independent scalar fixture exercised 9,216 completions across four BF16 pairs and nine rotation positions. It matched both extrema in each lane, including sign reversals, angle zero and subnormals.

`completion.py` used two prototype classes, a nonempty tail, and six query heads. A single 256-byte value read yielded public value mask `01`. All 256 suffix pairs of the large class and both sign directions of the unread value produced the same paid transcript. Across the resulting 512 completions, the largest normalized error by 60-digit arithmetic was 0.00192601 and the maximum certified bound was 0.00914865.

For the legacy chooser let a class have true mass `m`, interval `[l,u]`, midpoint `a`, and directed value norm cap `v+`. An opened V contributes at most `max(u−a,a−l) v+` to numerator uncertainty. An omitted V adds at most `a v+` to that radius, covering every possible direction. For an exact tail value evaluated with a lower mass anchor, the interval width times the norm cap gives its contribution. The true denominator and energy have positive lower bounds from the lower masses and lower squared value norms. Adding the interval denominator discrepancy times the norm of the *emitted* vector, directed product/division residual, and the numerator accumulation error bounds `‖N−Zx‖`. Dividing by a lower bound on `√(Z E)` gives the error relative to weighted value RMS. The implementation computes the page pressure for routing and separately evaluates this final gate after selecting values.

`ledger.py` reads the native store and capture hashes, recompresses all five complete K choices and the protected K wire, and rebuilds padding, IDs, norm fields, raw and packed V, exact current tail, source and publication debits. It recosts every opened 128-byte page and every V mask, checks all reported head gates, and counts repeating classes directly from the physical chronological ID stream. Cold first calls include the source and publication. In the composed lifetime calculation, 63 appended rows add 64,512 bytes in each arm. The model starts with an existing prefix store and raw tail.

`composed_ledger.py` binds every independently regenerated mass-file SHA to the centered receipt and matches both arms to the same source and offset. At the paid boundary, it reconstructs the cost of each arm from its keys and value mask. It charges all selected raw V rows at 256 bytes. It charges one shared header and chronological ID stream per layer. It compares complete calls to the cheaper of the two whole-call exact controls. The centered reader's first-pass receipt retains a historical `mandatory_key_bytes` diagnostic based on the packed full K representation. The independent ledger uses its route-specific `components` and `group_bytes`, which agree with the serialized data. This diagnostic has no effect on the selected rows, certificate or layer bills.

`audit_native.py` independently computes all four rotated endpoint combinations at every prefix position, reconstructs the page sequence from the initial six-head risk scores, and replays its eight-page stop. Its own value chooser reproduces the legacy output and all six bound endpoints. Integer BF16 dots, 64-digit decimal exponentials, exact dyadic V components and native class sums check each outward class interval, the lower normalizer, the lower energy and the final error for all six heads. For the fifth-panel example it also reproduces the centered output from the selected raw V and compares the independently routed mass intervals with the exported arrays bitwise. The published centered-certificate mathematical derivation is a separate subject for review.

## Numerical findings

The development legacy-value hybrid wins 64 of 66 matched calls. The paired nearest-rank p95 is −0.03676245 percentage points of original dense joint BF16 bytes on PG-19 and −0.01384530 on RULER. Both numbers compare complete and staged keys with the same legacy V policy.

The fourth-panel legacy-value hybrid wins 62 of 64 calls. PG-19 wins 32 of 32 with paired p95 −0.04238971 pp. RULER wins 30 of 32 with paired p95 **+0.00536612 pp**. At offset 36 of seeds 25 and 26 the key savings were 13,824 and 12,672 bytes. Their extra V bills were 15,616 and 17,152 bytes, respectively. These were the two positive warm deltas, +1,792 and +4,480 bytes. For seed 25 the independent reader opened 984 of 1,463 pages. The largest head pressure fell from 0.0050922940 to 0.0048397492 on the last batch. The six-head maximum observed error was 0.01137447224 below its bound of 0.04571597450. Across fourth, three of eight first cold calls won. Every source saved bytes for one transcode plus its eight warm calls. The additional forced 16K RULER retry opened its remaining 412 lines, charged 52,736 bytes and bought 78,848 more bytes of raw V. It emitted the exact control's digest.

The retrospective fourth-panel composition with centered V wins all 64 warm comparisons against the cheaper exact control. Its paired p95 is −0.07605871 pp on PG-19 and −0.02069790 pp on RULER. First cold calls together cost 56,320 extra bytes and win on three sources. One transcode, the raw tail append and all eight measured calls save 3,309,440 bytes across eight winning sources.

On the fifth panel the centered hybrid wins all 64 calls. Both workloads pass the frozen majority, paired p95 and marginal p95 tests against the cheaper exact control. The exact centered V policy won the complete-key comparator on all 64 calls.

| Fifth-panel workload | Warm wins | Paired p95 (pp) | Staged marginal p95 | Exact marginal p95 | Cold first wins | Lifetime savings |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| PG-19 | 32/32 | −0.02824427 | 9.45543193% | 9.60807800% | 2/4 | 1,355,904 bytes |
| RULER | 32/32 | −0.07455346 | 7.20826568% | 7.28281914% | 3/4 | 1,575,424 bytes |
| All | 64/64 | −0.03856022 | 9.17557252% | 9.32862595% | 5/8 | 2,931,328 bytes |

The narrowest fifth-panel win was PG-19 book 15562 at offset 9. Its group-1 scan saved 13,696 key bytes while 26 additional raw V classes required 6,656 bytes. The complete centered arm used 2,248,192 bytes and the staged arm used 2,241,152. The independent reader recovered every one of the 4,177,920 captured post-RoPE prefix words and reconstructed its 896 paid pages and emitted centered output. The largest six-head error was 0.01148496214 and the largest bound was 0.04983290296. Across the fifth panel, the centered hybrid's maximum certificate was 0.04998394527 and its maximum observed error was 0.03231754385.

The replay covers Qwen layer zero on fixed sealed prefixes, native position-dependent arithmetic, six query heads per KV group, and the specified native-weighted RMS. It measures stored-format bytes and leaves hardware latency, other layers or decoders, arbitrary unobserved traces, and growing-prefix rebuilds open. The development histories include overlapping 16K and 24K sources. The transfer samples use eight prespecified offsets on each of four books and four RULER seeds per panel. RULER reuses the shared essay corpus.

## Reproduction

Use the captures and the physical stores generated by the [main replay](../../centered-regions/README.md). Set `REPO` and `OUT` to the checkout and the main replay output directory. Python must resolve NumPy 2.5.5. The reviewer reproduced the frozen composition receipts before a correction to the standalone mandatory-cost diagnostic. The archive wrapper checks the same physical decisions and canonical bills against the corrected receipts. [Ledger correction](../../centered-regions/ledger-metadata-check.json) · [Independent summary](audit-findings.json)

```sh
export K_REPO="$REPO"
export K_PLANES="$REPO/artifacts/kv-cache-reuse/key-planes"
export K_CENTERED="$REPO/artifacts/kv-cache-reuse/centered-regions"
export K_DEV_CAPTURES="$DEV_CAPTURES"
export K_DEV_STORES="$DEV_STORES"
export K_FOURTH_CAPTURES="$FOURTH_CAPTURES"
export K_FOURTH_STORES="$OUT/fourth-stores"
export K_FOURTH_STORE_RECEIPT="$K_CENTERED/fourth-stores.json"
export K_FIFTH_CAPTURES="$FIFTH_CAPTURES"
export K_FIFTH_STORES="$OUT/fifth-stores"
export K_FIFTH_STORE_RECEIPT="$K_CENTERED/fifth-stores.json"
export K_PYTHON="$PYTHON"
export K_REVIEW_OUT="$(rtk proxy mktemp -d)"
rtk proxy bash "$K_PLANES/review/replay_review.sh"
```
