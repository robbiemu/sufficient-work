# Independent review of the 16-row native cap grant

The finite computation reproduced. For layer 17, KV group 0 of the authenticated SmolLM3 PG-19 16K, 32K and 64K captures, the review covers 32 policy runs at four seals per length. It independently rebuilt the original physical-split tape and masks, the candidate's 239 head-level checks, every incremental proposal address set, both paid raw address unions, and all 15,872 FP32 words issued by successful groups. It also matched the 384 provisional FP32 words in the failed group. The maximum discrepancy between the independently recomputed ideal-arithmetic guard ratio and the recorded directed ratio was $4.12\times10^{-12}$. The independently rebuilt ratios give the same issuance decisions. The candidate transcript agrees with the pinned receipt for every reviewed field. [Independent receipt](independent.json) · [Independent audit](audit.py) · [MPFR score enclosure](weights.c) · [Address observer](capture_transcript.py)

The review used evidence worktree HEAD `2e303809e9fbe9b1aa55c6bdba654558aacabc8d` and the SHA-256 manifest `784fd8abbb66501529c12f07f33eb1efcb297e2f411d043ec4e09448f229221d` in `/private/tmp/k-adaptive-grid-native.hjat28eO`. Each pack entry and every external or repository input named in its manifest verified. The audit supplies its own scorer, tape generator, and guard calculation. It turns the BF16 words into bounded signed integers, proves the int64 contraction cannot overflow, uses MPFR at 192 bits for outward shifted weights, computes the RULER rank with a complex rotation, and fills the addressed BLAKE2b mark tape from its seed specification. The separately instrumented candidate supplies only comparison evidence and the serialized cap words. [Inputs verified](input-check.txt) · [64K subject trace](captured64.json) · [16K and 32K subject trace](captured_ladder.json)

## Counts, bytes, and boundary cases

The row-zero and suffix arm issued on all four 64K calls with five checkpoints. Exact bought K includes every false proposal, and exact bought V is the union of retained and true-hit rows across all attempted levels. The table includes each contender's cap and rank metadata and 128-byte descriptor. Both sides additionally pay the same 128-byte sealed value-norm line.

| 64K offset | Row zero and suffix, five checks K / V bytes | Ranked 1,024 and suffix, one check K / V bytes | Physical split K / V bytes |
| --- | ---: | ---: | ---: |
| 0 | 843,136 / 148,992 | 614,400 / 311,296 | 3,609,984 / 148,224 |
| 127 | 1,042,048 / 166,656 | 854,016 / 339,200 | 3,650,176 / 158,208 |
| 255 | 643,200 / 124,416 | 575,872 / 308,992 | 3,605,760 / 111,616 |
| 383 | 449,920 / 108,800 | 476,288 / 292,864 | 3,418,240 / 97,536 |

At offset 127 the five-check row-zero arm's 3,561 raw K rows cost 911,616 bytes. Its 4,072 four-head records cost 130,304 bytes and the descriptor 128 bytes. Its exact V union has 651 rows. At offset 255 it buys 2,002 K rows and 486 V rows, and pays 130,560 bytes for its 4,080 records. The matched split K figures add the aligned base, two directories, third and fine mantissas, exact rank, and exact suffix reads in the pinned physical ledger. The review independently rebuilt the split's original first entry, heavy, and union hashes at its recorded stops, and billed the actual selected rows and exact suffix for V. This is a comparison with the original split policy on the same operands and tape. The old and new policies use their own thresholds and therefore their own V unions.

At offset 383 the first and only row-zero check passed heads 0–2. Head 3 has a directed ratio of 5.1998723%, so the group exhausted the grid. By then it had proposed 1,214 rows and attempted 458,368 K and 116,480 V bytes. The modeled full exact continuation reaches a total of 16,891,776 K and 16,760,832 V bytes before the common norm line. The five-check run issues at indices `[1,3,1,4]`, with a largest issued bound of 4.4652% for that call. The attempted K bill is 2,959,872 bytes below the split K bill.

The ranked policy uses the nearer archived RULER-only phase mean, ranked independently on the current sealed keys. Both grids issued on all 12 ranked calls. The single-check largest directed ratio is 3.8351474% and largest realized error is 0.7212458% of original weighted RMS. Its modeled joint savings range from 389,120 to 2,832,512 bytes over the split. Under the same fixed ranked thresholds, the exact centered variance calculation finds smaller standard deviation with external rank than with the most recent 1,024 on 44 of 48 heads. [Per-call arithmetic and transport receipts](independent.json)

There is a 256-byte bookkeeping edge case for a future rank policy. The reference scorer reads row zero before selecting the origin, while its raw inventory adds the winning origins. If row zero is outside the ranked core, loses all four origin comparisons, and remains unproposed, its initial read is missing from the inventory. The exact 1,040-row fixture observes 1,026 raw rows and the reported inventory has 1,025. The measured snapshots have row zero in their retained set and satisfy the full raw-accounting check. The repaired variant counts row zero in the query inventory and each parallel read-price calculation. Its integrated boundary replay through the raw and slack ledgers charges all 1,026 observed K rows, 267,008 K bytes including metadata, and 262,400 V bytes. [Edge-case reproducer](origin_accounting_fixture.py) · [Original receipt](origin_accounting_fixture.json) · [Repair recheck](repair_recheck.py) · [Repaired receipt and five source hashes](repair-recheck.json)

The complete repair also replays all 52 original rows in the two primary receipts, wider-cap and longer-grid controls included. Each receipt changes only its code hash. [Receipt comparison](repaired-receipts-check.json) · [Repaired 64K replay](fixed64.json) · [Repaired 16K and 32K replay](fixed-ladder.json)

## Transfer of the directed gate

For a fixed query head, subtracting any exact paid reference logit multiplies every weight by the same positive factor. This scales original denominator $D$, original energy $Q$, and numerator $N$ by that factor. It preserves the dense output $N/D$, its original weighted RMS $\sqrt{Q/D}$, and the normalized residual test. The shift selected from row zero and the exact suffix is legal even when some unseen weights exceed one. This occurs for head 0 at 16K offset 0 and 32K offset 383. The independent enclosure preserves the sign of each shifted dot. The reference scorer uses a sign-appropriate upper or lower factor for $1/\sqrt{128}$ and allows weights above one.

Condition on fixed query, K and original V, the retained addresses, and the chosen divisors before drawing marks. The stored binary64 paid lower mass $D_A^-$ is a fixed positive real. The audit independently verifies that each stored $D_A^-$ lies below the MPFR lower sum of the exact paid weights, and that the threshold words enclose the exact positive quotients. The one-check divisor is 1,536. The five-check divisors are 512, 896, 1,280, 1,792, and 2,560. At a fixed head and threshold $\tau$, its known set consists of all retained rows and every other row with $w_i\ge\tau$. This set, its exact weighted center, and its certified value-radius bound depend only on the fixed input. Every light indicator has probability $w_i/\tau$, independently across distinct rows for one head. A current light hit's observed first admission at $e$ gives $0\le\tau_e U_i\le w_i$. The existing Poisson and centered Bennett bounds therefore apply at each requested level.

On the confidence event, the gate bounds the original $D$ and $Q$ and the norm of the centered sampling residual. It uses the binary32 output words as an exact vector $x$ in the sampled residual $N_a-Ax$, enclosing even the difference between rounded and real threshold arithmetic. The following identity allows the two directed endpoint checks.

$$
N-Dx=(N_a-Ax)-\sum_i(a_i-w_i)(v_i-c)+(A-D)(x-c).
$$

The allowance $0.05\sqrt{dQ_-}$ is concave in $d$, and the upper bound using $\max(|A_--d|,|A_+-d|)$ is convex. All $d$ between the two checked endpoints therefore satisfy the same guarantee when both pass. The norm metadata comes from a value maximum the existing append writer can maintain while ingesting original BF16 V. The reported finite replay reconstructs the sealed norm from the source and charges its metadata line.

At a planned checkpoint the head allocation $\eta$ is $1/(80J)$ for $J=1$ or $5$. The two count tails get $\eta/12$ each, original energy and the variance get $\eta/6$ each, and the vector tail gets $\eta/2$. All potential head-by-checkpoint events are defined before drawing the marks. Their union bounds false issuance at the chosen stop with total probability at most $4J/(80J)=0.05$ for a fixed group call. The same mark across heads, different scales by head, and deactivating an already certified head are compatible with this union. The allocation is uniform across the planned checkpoints. The pre-mark hypothesis concerns the policy on a fresh ideal tape, including the divisors selected on the development capture. The seeded BLAKE2b tape provides finite decision evidence. [Prior first-entry probability derivation](https://github.com/robbiemu/sufficient-work/blob/2e303809e9fbe9b1aa55c6bdba654558aacabc8d/artifacts/kv-bridge/proof.md) · [Li, Section 7](https://arxiv.org/html/2610.24991v1#S7)

## What the grant establishes

For a chronological region $R$, its granted $b_{R,h}$ bounds every weight outside the fixed retained set for head $h$. The review independently checked each serialized word against the outward MPFR maximum at that exact mask and region. If a true hit exists, then $U_i\le\min(1,b_{R,h}/\tau_h)$, and thus the shared maximum across active heads proposes its address. Its exact comparison with the head-specific threshold recovers membership and heaviness. A lower bound on an ancestor's minimum mark can prune only a node with no possible eligible hit. The padded proposal comparison produced the same addresses as exact residual maxima on all reviewed tapes.

In the rational fixture, a cutoff of $1/4$ exposes rows 1 and 4, with only row 4 accepted, by both heads. At cutoff $1/2$, row 2 is newly exposed and only the first head accepts it. For an unexposed row the conditional probability of a new exposure is $(1/2-1/4)/(1-1/4)=1/3$. This is the conditional deferred-mark law behind the geometric skip interpretation. The native receipts use the addressed tree. [Four-row exact replay](fixture-replay.json)

The producer computes its live-query residual caps from all sealed K. The 64K source pass costs 16,646,144 to 16,744,448 bytes in sealed BF16 K alone. Computing the current ranked snapshot by the supplied method also looks at every sealed key. Even if those passes share all K and the reader reuses every staged key, buying the sealed pool and exact suffix gives a K floor of $256n$. The captured contender charges the compact grant and purchased K/V as a conditional reader. It prefetches a linear number of 16-row cap records, even if the grants are available before the query. These numbers establish headroom for a sound cheaper producer and discovery path.

Using the same ranked one-check K unions, summing each residual cap times its exact unread count gives a deterministic upper bound on original unread mass. Dividing by that upper bound plus a lower bound on bought mass gives an upper fraction. Zero of 12 ranked calls certify K3's 2.5% ordinary requirement for every head. At 64K the actual worst-head fractions are 5.09%, 5.60%, 3.05% and 1.69%. Their worst-head upper bounds are 28.13%, 34.50%, 14.68% and 7.50%. K's output-error target is tested with the grant. Its paid end-to-end comparison still needs the cap producer. K3 asks for separate ordinary bounds, append accounting, and a pinned p95 comparison. Li's candidate-discovery question still needs paid sublinear indexing. [K3 criterion](https://github.com/robbiemu/sufficient-work/blob/2e303809e9fbe9b1aa55c6bdba654558aacabc8d/investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md#what-would-settle-it) · [K criterion](https://github.com/robbiemu/sufficient-work/blob/2e303809e9fbe9b1aa55c6bdba654558aacabc8d/investigation/6ff60e91-f7a4-4257-ba96-5232ea94e392.md#what-would-settle-it) · [Li, Appendix A.9](https://arxiv.org/html/2610.24991v1#A1.SS9)

## Reproduction

Run from the evidence worktree root. Set `REPO` to that root, `PACK` to the pinned producer packet, `HERE` to this review packet, and `OUT` to a fresh writable directory. The reviewer used assertion-enabled Python 3.12.10 and NumPy 2.5.5 on arm64 Darwin, with MPFR from Homebrew. The code and receipts have a separate [review manifest](SHA256SUMS). The platform compiler builds the independent weight enclosure from source. The commands derive the repaired sources independently from the pinned producer packet.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
PY=/private/tmp/k-pr15-followup.A66C8B/native-env/bin/python
RAW=/private/tmp/pr16-stage.RRsxegqg/verified/raw/smollm3
CFG=/private/tmp/k-pr16-s7.CvgzRsFC/capture/models/smollm3/config.json

rtk proxy shasum -a 256 -c "$PACK/inputs.sha256"
rtk proxy clang -std=c11 -O2 -Wall -Wextra -Werror -dynamiclib \
    -I/opt/homebrew/opt/mpfr/include -I/opt/homebrew/opt/gmp/include \
    -L/opt/homebrew/opt/mpfr/lib -lmpfr "$HERE/weights.c" -o "$OUT/weights.dylib"
rtk proxy "$PY" -B "$HERE/capture_transcript.py" "$PACK" "$OUT/captured64" \
    "$REPO" "$RAW" "$CFG" "$OUT/subject64.json" \
    --arms sink:0:16 rank:1024:16 --grids mass-one mass-sparse --group-risk
rtk proxy "$PY" -B "$HERE/capture_transcript.py" "$PACK" "$OUT/captured_ladder" \
    "$REPO" "$RAW" "$CFG" "$OUT/subject_ladder.json" \
    --lengths 16384 32768 --arms rank:1024:16 --grids mass-one mass-sparse --group-risk
rtk proxy "$PY" -B "$HERE/audit.py" "$REPO" "$RAW" "$CFG" "$PACK" "$OUT"
rtk proxy cmp "$HERE/independent.json" "$OUT/independent.json"

rtk proxy "$PY" -B "$PACK/fixture.py" > "$OUT/fixture-replay.json"
rtk proxy cmp "$PACK/fixture.json" "$OUT/fixture-replay.json"
rtk proxy "$PY" -B "$HERE/origin_accounting_fixture.py" "$REPO" "$PACK" > "$OUT/origin-accounting.json"
rtk proxy cmp "$HERE/origin_accounting_fixture.json" "$OUT/origin-accounting.json"

FIXED="$OUT/repaired-sources"
rtk proxy "$PY" -B "$HERE/repair_origin_accounting.py" "$PACK" "$FIXED"
rtk proxy "$PY" -B "$HERE/repair_recheck.py" "$REPO" "$PACK" "$FIXED" > "$OUT/repair-recheck.json"
rtk proxy cmp "$HERE/repair-recheck.json" "$OUT/repair-recheck.json"
rtk proxy "$PY" -B "$FIXED/scaled_pick_compare.py" "$REPO" "$RAW" "$CFG" "$OUT/fixed64.json" \
    --arms sink:0:16 rank:1024:16 rank:1024:128 --grids mass-real mass-sparse mass-one --group-risk
rtk proxy "$PY" -B "$FIXED/scaled_pick_compare.py" "$REPO" "$RAW" "$CFG" "$OUT/fixed-ladder.json" \
    --lengths 16384 32768 --arms rank:1024:16 --grids mass-sparse mass-one --group-risk
rtk proxy cmp "$HERE/fixed64.json" "$OUT/fixed64.json"
rtk proxy cmp "$HERE/fixed-ladder.json" "$OUT/fixed-ladder.json"
~~~
