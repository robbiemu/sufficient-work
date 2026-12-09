# Native exact shared sampling at paid-mass thresholds

The short-chronological-window control needs only the exact suffix and row zero before sampling. With granted 16-row residual maxima and a five-checkpoint paid-mass grid, the directed gate issued all four 64K groups. Charging the modeled serialized grant and bought native keys, it used 449,920–1,042,048 K bytes per call against 3,418,240–3,650,176 for the matched physical split reader. The grant producer itself reads the full sealed K cache. These measurements isolate a budget for a paid cap producer.

| 64K offset | Five checks with exact row zero and suffix K / V | One check with top 1,024 and suffix K / V | Physical split K / V |
| --- | ---: | ---: | ---: |
| 0 | 843,136 / 148,992 | 614,400 / 311,296 | 3,609,984 / 148,224 |
| 127 | 1,042,048 / 166,656 | 854,016 / 339,200 | 3,650,176 / 158,208 |
| 255 | 643,200 / 124,416 | 575,872 / 308,992 | 3,605,760 / 111,616 |
| 383 | 449,920 / 108,800 | 476,288 / 292,864 | 3,418,240 / 97,536 |

Numbers are distinct 128-byte backing line charges with query-local staging and the common 128-byte norm line excluded. The five-checkpoint top-1,024 policy used 639,488 / 788,736 / 553,600 / 470,400 K bytes with 314,368 / 330,240 / 303,360 / 290,560 V bytes on those four calls. At both one and five checkpoints the rank policy issued on all 12 fixed 16K, 32K and 64K native calls. For the one-check policy, the largest directed certificate was 3.8352% and the largest dense realized error was 0.7213% of original attention-weighted RMS. A second vectorized calculation reconstructed the hit/proposal counts, raw K/V totals and emitted FP32 hashes for all 12. [64K receipt](true-scaling64.json) · [16/32K receipt](true-scaling-ladder.json) · [Second calculation](spotcheck.json)

## Inputs and exact shared sample

Each call is layer 17, KV group 0 of the authenticated SmolLM3 PG-19 trajectory. The archived seeds pin the discrete BLAKE2b exponential-clock tape from physical split. The probability argument conditions on fixed exogenous operands, ranking and the checkpoint policy, then takes one independent uniform mark U per disjoint pool row. All four heads share that mark. The frozen seeded tape instantiates the exact memberships in a finite replay. Threshold divisors were selected on the development capture and should be treated as fixed before drawing a fresh tape for any confidence claim.

Let A contain the exact suffix and either row zero or the nominated external ranked core. Take an exact paid reference score per head from the best of row zero and the suffix. This is a shift of all that head's scores by a constant. The exact BF16 integer dots enclose both positive and negative shifted scores, and weights above one are allowed. The 64K paid origins happened to attain the true maximum. The 16K cold and 32K late head-zero replays use a proper nonmaximal paid origin. Form the directed lower mass D_A from the shifted weights on A. At the single fixed checkpoint use tau = D_A / 1536. At five checkpoints use divisors 512, 896, 1280, 1792 and 2560 for each head, with sound arithmetic intervals around the resulting thresholds. Both grids depend on bought inputs independently of marks. For the external top 1,024 and the earlier top 4,096 masks, the selected per-head normalized anchor scores are computed on the current sealed cache using the earlier published RULER-only phase means at offsets 0 and 383. The two interior calls use the nearer phase. The Fourier mask control reconstructs the saved mixed-calibration 7,768-row cold mask plus exact newly sealed rows from the original publisher.

For a disjoint region R the grant supplies one upward weight maximum b_R,h per head. The trimmed version takes that maximum over rows in R outside A. It leaves their positions and block boundaries unchanged. Regions with no complement rows need no record. The untrimmed version takes the ordinary maximum over R and still excludes A from the proposal raw-key union. Trim must be computed with the same mark-independent mask published or already known to the reader. Its construction can require new work when the rank snapshot changes. Given active thresholds, the shared envelope is

    p_R = min(1, max_h b_R,h / tau_h).

A mark at or below p_R triggers one raw native key purchase shared by the group. Evaluate every active head's exact membership by U <= w_h / tau_h. Heavy rows with w_h >= tau_h enter deterministically. A proposal key may satisfy none of the true membership tests. On the addressed tree, a lower enclosure of the region minimum mark prunes the whole node if it exceeds p_R. Otherwise descend to rows, reusing bought rows and marking records as the grid moves. This recovers every true hit at each requested threshold on the inherited shared-mark law. For verification, the dense shadow reproduces all shared minimums, every first-entry and heavy mask, and every incremental proposal-address union on the completed tape.

On ideal marks a fresh geometric implementation can reach the same law. In a previously unproposed row with mark known only to exceed the old highest cutoff a_R, raising to p_R > a_R gives conditional success probability (p_R - a_R) / (1 - a_R). Skip failures at that rate within R, bypass fixed retained addresses, and on success draw its one shared mark on (a_R, p_R], then test each head. Keep the greatest requested cutoff on unreached rows when the active-head maximum decreases. This is a different way to generate the tape and its realized coordinate hash can differ. The evidence uses the lazy addressed minimum tree. The four-row example exposes rows 1 and 4 at cutoff 1/4, and both heads accept only row 4. Raising the cutoff to 1/2 exposes row 2 with conditional proposal rate 1/3 among remaining rows. Only the first head accepts it. [Exact rational fixture](fixture.py)

## FP32 check, early failures and charged bounds

An exact retained or heavy row contributes its true weight and each sampled light row contributes its current threshold, with all other light rows contributing zero. Normalize the weighted numerator by the corresponding sampled denominator, then round to FP32. The existing directed Bennett gate checks those actual FP32 words using original full-population D and energy bounds and exact known V. The one-check policy gives each head 0.0125 failure probability. The five-check policy allocates 0.0125/5 per head per level and unions over all requests. The gate's inherited count, energy, variance and vector suballocations sum to the per-level allocation. The first sampled admission yields the lower real weight tau_entry U used by the gate. Every heavy or retained row is fixed at its given level and threshold. Under the shared ideal mark law, union over the four heads gives 5% per fixed call. The evidence does not assign joint confidence across these 12 calls.

The row-zero/suffix-only arm at 64K offset 383 illustrates a gate failure distinct from cost. The one-check guard peaks at 5.1999% despite attempting only 1,214 proposals and 458,368 K bytes. It does not issue. Completing on the original backing would cost 16,891,776 K bytes including the sunk cap and header reads and 16,760,832 V bytes before the norm line. The five-check policy certifies this same input. The wider four-grid control uses top 1,024, untrimmed 128-row caps and a common pure quarter-octave lattice. Starts of 1, 128, a rounded D_A and rounded D_A/32 give identical earned thresholds, shared candidates, byte totals and FP32 hashes on all four calls. The different starts mainly move failed checks. The non-dyadic paid-mass grids change actual thresholds and outputs.

Charges per arm include 256 bytes for each distinct raw K row, including suffix, known rows and false proposals. V buys 256 bytes per distinct retained or true-hit row. Rank snapshots cost four bytes per ID, aligned to 128 bytes, except the older known Fourier mask uses two-byte IDs. Each four-head maximum costs 32 bytes in a contiguous aligned cap array, plus one 128-byte cap descriptor. At the 64K cold one-check ranked arm, already-bought A is 1,089 BF16 K/V pairs, 787 proposal keys raise raw K to 1,876 rows and V to 1,216 rows. K is 1,876×256 + 129,920 cap + 4,096 rank + 128 descriptor = 614,400 B. V is 1,216×256 = 311,296 B. The split comparison already includes its own suffix, keys and output values. Subtract the full candidate read from the full comparator rather than granting retained words for free. For the newer ranked arms, manufacturing a rank snapshot as used here is a full cold K read at each measured seal if unfused. The retrospective grant likewise has a source pass of m×256 bytes. Sharing these scans still reads every sealed key once. A query-funded route requires a replacement cap producer. Scratch, repeated logical processing, device latency and a full-workload p95 remain separate.

Using the original one-check top-1,024 words, the separate ordinary mass cover evaluates every still-unread count multiplied by its region's granted maximum, then divides by that upper total plus a lower total over all bought K rows. Zero of 12 calls meets the 2.5% four-head ordinary cap. The 64K observed worst-head fractions are 5.09%, 5.60%, 3.05% and 1.69%. The corresponding worst-head upper caps are 28.13%, 34.50%, 14.68% and 7.50%. At these fixed thresholds, an exact centered HT variance diagnostic compares the top 1,024 to a chronological most-recent 1,024 of the same size. The standard deviation is smaller under external rank on 44 of 48 heads. The exceptions display why the retained set's effect is input dependent. Sampling recovers the exact changed-grid hits, while the ordinary-mass criterion remains independent of this result.

## Slack and existing cap formats

A fixed-terminal-cut screen finds the largest tested nonnegative uniform logit inflation that preserves a strict byte advantage on the same seeded tape. Compute each unread row's crossing as log(U divided by its largest granted maximum-to-earned-threshold ratio). The new candidate rows are exactly the crossings no larger than the proposed inflation. The raw K budget is the strict remainder after already-bought K and all modeled cap and rank metadata. The joint test also accounts for the candidate and baseline V reads. Since the true hits and actual gate decisions depend on weights and marks independently of the sound envelope, inflation changes raw K proposals without changing the earned stops or FP32 outputs, assuming the scheduled path is allowed to reach its stop. The screen brackets by 1/256 logit and caps hardware stream credit at the stated prices.

In the top-1,024 quarter-grid arm, 16-row residual grants leave strict joint slack of 3.0234 / 2.7031 / 3.8711 / 4.4648 logits at 64K offsets 0/127/255/383. For 128-row records the allowances are 1.4023 / 0.8750 / 2.2031 / 3.0938. Moving to 512-row caps loses at interior offset 127 despite the same exact marked sample and earned FP32 guard. The very wide dyadic-root cap loses the key budget before the gate. At 64K the previously frozen Fourier core buys only 34–248 proposal keys on the fixed checkpoint and still loses jointly by 0.42–0.85 MB after paying deterministic K/V. Paid prefix shape and proposal concentration both matter.

The inherited paired hull is a separate real-format price comparison. Generate its original 384-byte residual records and 132,096-byte phase bank, with and without excluding known high rows before compiling the individual region. The trimmed probe duplicates one remaining row solely to fill the existing writer's fixed-width input shape. This changes the rounded center, still gives a directed pointwise bound, and was checked against exact BF16 score bounds. At width 16 its K bills are 10,907,904 / 18,362,624 / 18,429,056 / 6,748,800 B. Width 128 costs 14,090,624 / 17,026,688 / 17,060,224 / 11,147,264 B. Both lose all four measured comparisons before writer publication costs. The finite screens price candidate discovery at the changed grid and decide no native sublinear service guarantee. [Width and slack](width64.json) · [Shorter ladder](ladder.json) · [Grid controls](grid-controls.json) · [Older rank mask](old-rank64.json) · [Paired width 16](paired16.json) · [Paired width 128](paired128.json)

## Reproduction

Use assertion-enabled Python 3.12.10 and NumPy 2.5.5. Set REPO to evidence worktree revision 2e303809e9fbe9b1aa55c6bdba654558aacabc8d with the recorded research packets, PACK to this scratch directory, RAW to the authenticated SmolLM3 archive root, CFG to the staged model config, and OUT to a writable scratch directory. The evidence is an exploratory screen. The separate spot check reuses the archived operand and mark readers and was developed by the same investigator. [Code and receipt checksums](SHA256SUMS) · [Input checksums](inputs.sha256)

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/private/tmp/k-pr15-followup.A66C8B/native-env/bin/python
RAW=/private/tmp/pr16-stage.RRsxegqg/verified/raw/smollm3
CFG=/private/tmp/k-pr16-s7.CvgzRsFC/capture/models/smollm3/config.json
cd "$REPO"
rtk proxy "$PY" -B "$PACK/fixture.py" > "$OUT/fixture.json"
rtk proxy "$PY" -B "$PACK/scaled_pick_compare.py" "$REPO" "$RAW" "$CFG" "$OUT/true-scaling64.json" \
    --arms sink:0:16 rank:1024:16 rank:1024:128 --grids mass-real mass-sparse mass-one --group-risk
rtk proxy "$PY" -B "$PACK/scaled_pick_compare.py" "$REPO" "$RAW" "$CFG" "$OUT/true-scaling-ladder.json" \
    --lengths 16384 32768 --arms rank:1024:16 --grids mass-sparse mass-one --group-risk
rtk proxy "$PY" -B "$PACK/spotcheck.py" "$REPO" "$RAW" "$CFG" "$OUT/true-scaling64.json" "$OUT/spotcheck.json" \
    --also "$OUT/true-scaling-ladder.json"
rtk proxy "$PY" -B "$PACK/slack.py" "$REPO" "$RAW" "$CFG" "$OUT/width64.json" \
    --arms sink:0:16 sink:0:128 sink:0:512 sink:0:65536 rank:1024:16 rank:1024:128 rank:1024:512 rank:1024:65536 --group-risk
rtk proxy "$PY" -B "$PACK/slack.py" "$REPO" "$RAW" "$CFG" "$OUT/ladder.json" \
    --lengths 16384 32768 --arms sink:0:16 sink:0:128 rank:1024:16 rank:1024:128 --group-risk
rtk proxy "$PY" -B "$PACK/slack.py" "$REPO" "$RAW" "$CFG" "$OUT/grid-controls.json" \
    --arms rank:1024:128 --grids fixed scaled mass-full mass --all-upper --group-risk
rtk proxy "$PY" -B "$PACK/old_rank.py" "$REPO" "$RAW" "$CFG" "$OUT/old-rank64.json" \
    --arms fourier:7768:16 rank:4096:16 --grids mass-one mass-sparse --group-risk
for width in 16 128
do
    rtk proxy "$PY" -B "$PACK/paired_probe.py" "$REPO" "$RAW" "$CFG" "$OUT/width64.json" "$OUT/paired$width.json" --widths "$width"
done
~~~
