# Regional key contributions at layer zero

On six archived near-32K histories, a paid summary of rare exact value classes left 45–143 whole exact-key prototype records for two-position classes unread in KV group 1 per invocation. Group 0 still refines those classes and pays the shared posting lines. The combined singleton/pair policy beat a complete compressed exact prototype scan on 48/48 warm invocations. Its pair summaries increased paired p95 relative to a singleton-only reader. A stronger reader that scanned every exact key and selected value prototypes used fewer warm bytes than the frozen all-value regional reader on all 48. When both readers selected values, the regional reader won one of those 48 calls, none of 66 development calls and none of eight calls on a further held-out book and seed. Every measured returned vector passed its 5% attention-weighted value RMS certificate. [Frozen transfer plan](transfer-plan.md) · [Paired results](summary.json) · [Stronger control](sparse-summary.json) · [Independent review](review/README.md)

## Operands and units

Each call uses the native BF16 Qwen2.5-1.5B-Instruct layer-zero operands on an archived trajectory. There are two KV groups, six post-RoPE query heads per group and 128 coordinates. The fixed sealed prefix has `m = 128 * floor((first_query_position + 1 - 64)/128)` rows. All readers include every original post-RoPE K and V in the raw tail from position `m` through the current position. Construction interns complete inputs under the original joint token/pre-RoPE-K/V equality rule. Replaying the archived class ID and pre-RoPE prototype at its absolute position recovers every native K/V word in these prefixes. [Baseline joint store](https://github.com/robbiemu/sufficient-work/blob/ca646452ef26f22fd6d5a2d1b9fb48aa347ff288/artifacts/kv-cache-reuse/layer0/README.md)

The development set has 66 invocations, eleven offsets on each of six greedy histories. The first transfer has 48 invocations, eight teacher-forced offsets for three held-out books and three held-out RULER seeds. The subsequent sparse-value control uses two primary offsets on 16K and 24K prefixes of a further book and RULER seed. The RULER cases share their generator and essay haystack. These repeated observations are correlated. The primary denominator is 1,024 original BF16 K/V bytes per visible row for the whole layer invocation. Each KV group has a 512-byte per-row denominator. The model counts cold 128-byte lines at the stored-format boundary. Query percentages exclude the local scratch traffic and construction bills discussed below. [Development](development.json.gz) · [32K transfer](transfer.json.gz) · [Sparse-value plan](sparse-plan.md)

## Regional certificate

For a head, use one positive common scale for all its weights, taken from the exact local tail. Write `Z = Σw`, `N = Σwv` and `Q = Σw‖v‖²`. The target is `N/Z` and the original weighted value RMS is `sqrt(Q/Z)`. The reader checks the particular returned binary64 vector `x` by upper-bounding `‖N − Zx‖ / sqrt(Z⁻ Q⁻)`. All six heads must pass separately.

A region has mass in `[L,U]`, value representative `c`, upper distance `ρ ≥ max ‖vᵢ−c‖`, and a lower bound on each squared value norm. Writing `a = (L+U)/2` and `b = max(a−L,U−a)`, the regional numerator lies in a ball around `ac` of radius `b‖c‖ + Uρ`. This follows by adding and subtracting `Z_R c`. Its energy is at least `L min ‖vᵢ‖²`. For a value-homogeneous class, `ρ=0`, `N_R=v_R Z_R`, and `Q_R=‖v_R‖² Z_R`. The scalar interval consequently encloses both moments without loading its positional keys.

For the exact tail and opened classes, the reader encloses each actual scaled dot product, applies outward exponential bounds and accumulates the lower weights and full endpoint widths. It uses directed lower reductions for mass and energy. It adds numerator rounding, error in the denominator of the emitted quotient, and the directed residual of that quotient. A failed final check switches to a paid native-operand full pass, including the existing exact-integer score-shift retry if needed. No archive call needed this fallback. A forced retry on a 131-row fixture returned a checked vector after an extra 76,544 bytes. [Certificate and fallback](replay.py) · [Forced retry](wire-and-scratch.json)

A two-row class with keys `k₁,k₂` has `c=(k₁+k₂)/2`, `d=(k₁−k₂)/2` and mass proportional to `2 exp(q·c/√128) cosh(q·d/√128)`. At construction the encoder encloses each coordinate of both `c` and `d` in a four-bit grid. At query it encloses both scalar products, then evaluates the sum of two exponentials at the minimum and maximum possible absolute difference. Monotonicity of cosh on the nonnegative axis gives the bounds. The implementation handles the shift before exponentiation and verifies the stored grid encloses the native construction operands. The group-closing calculation uses one 128-byte code before lossless page compression and the group-level grid. The closed group makes no positional refinement or exact pre-RoPE K fetch for that class. Singletons use an eight-bit post-RoPE key code per coordinate, which costs one key synopsis per row. [Pair encoder and evaluator](mixed.py)

For a scalar example, let the two weights be 2 and 1/2 with shared value 2, plus a raw tail of weight 1 and value −1. The pair contributes mass 5/2, numerator 5, and energy 10. The output is 8/7. The represented pair accounts for 5/7 of the ordinary mass. If its values are instead 2 and −2, swapping their assignments to the same two keys changes the pair numerator from 3 to −3; the homogeneous certificate then fails its construction premise.

## Which regions close

The development oracle first compares chronological 128-row blocks with stable position lists grouped by exact joint prototype, split at 128 rows. It grants exact current region mass as one control. A second control grants just the exact regional score extrema with one attained minimum and maximum. A third policy pays for a construction-time quantized coordinate box, with one 128-byte synopsis per region per group. All three use the same first-row value representative, an outward value radius for mixed regions, and exact paid refinement. Each receipt includes the closed mask in little-endian bit order, the group and layer bills, per-head bounds, dense errors and ordinary unopened mass. [Oracle ledgers](oracle.json.gz)

Near 32K the following are lower nearest-rank medians of closed rows across the 22 group calls in each history. The parenthesized counts restrict to regions containing at least two rows.

| Layout and available statistic | PG-19, 32,640 sealed rows | RULER, 32,512 sealed rows |
|---|---:|---:|
| Chronological, exact mass | 8,064 (8,064) | 7,936 (7,936) |
| Chronological, exact extrema | 0 (0) | 0 (0) |
| Chronological, paid coordinate box | 0 (0) | 0 (0) |
| Prototype, exact mass | 32,640 (30,096) | 32,512 (30,263) |
| Prototype, exact extrema | 8,582 (6,038) | 8,682 (6,433) |
| Prototype, paid coordinate box | 2,568 (24) | 2,069 (0) |

The exact `(N,Z,Q)` grant closes every region by identity and leaves only the exact local tail to read. On these 32K queries its median routing/summary allowance against the strongest tested full-key sparse-value reader is 2,378,368 B for PG-19 and 2,198,656 B for RULER. Granting only the current per-class mass and retaining that reader's actual norm fields, selected value prototypes and exact tail leaves 1,612,544 and 1,464,320 B respectively for all key-side summaries and routing. In contrast, the exact-mass oracle charged for *all* raw value prototypes already loses paired p95 to that paid sparse-value reader by 0.58 and 0.56 percentage points. Value routing changes the interpretation of even a free mass oracle. [Repriced oracle](sparse-summary.json)

## Paired warm results

The frozen mixed policy puts both groups' singletons and group 1's exact two-row classes separated by at most 128 positions on the summary path. It reads all other pre-RoPE K prototypes from a complete compressed bulk bank. It buys individual raw fallback K prototypes only for refined eligible classes. Each mixed query pays the complete compressed V prototype bank, shared region directory, touched position lines, grids, compressed synopsis pages, one eligibility bitmap in group 1 and the exact tail. The complete comparator reads both exact compressed prototype banks and the complete compressed chronological ID stream. Each 512-record page chooses an aligned raw or lossless deflated representation, including transposed or byte-plane order, and has a paid directory. All pages round trip. The singleton-only ablation uses the same format and removes the two-row treatment. [Wire codec](packed.py) · [Per-group and per-layer bills](transfer.json.gz)

The workload p95s below use 24 transfer invocations each. “Paired” takes nearest-rank p95 on callwise candidate-minus-comparator differences as a percentage of original joint BF16 bytes.

| Workload | Mixed p95 | Complete p95 | Paired vs complete | Singleton-only p95 | Paired vs singleton-only | Mixed wins vs singleton-only |
|---|---:|---:|---:|---:|---:|---:|
| PG-19 | 12.670% | 12.992% | −0.317 pp | 12.664% | +0.018 pp | 4/24 |
| RULER | 9.463% | 9.875% | −0.342 pp | 9.457% | +0.025 pp | 13/24, one tie |

The 576 transfer head outputs had maximum certified error 4.025% and maximum binary64 dense-audited error 2.202%. The largest ordinary mass on all unopened keys in any head was 7.17%. The corresponding maximum restricted to unopened two-row classes was 0.209%. Multirow region closure is real here. Its marginal byte advantage fails the prespecified paired criterion in both workloads. Wider eligibility in both groups adds further cost. The full-development alternative with all pair spans and the six-history, three-offset 2,048-position screen retain their call bills. [Aggregation](summary.json) · [All spans](wide-dev.json.gz) · [2,048-position screen](middle-dev.json.gz)

## What a paid full-key reader can do with the same values

The stronger control prepays 16 B of norm endpoints per exact value class and group. It scans the complete compressed pre-RoPE K bank and chronological IDs, regenerates each native key at its actual position, and encloses the exact mass of each value class. It sorts the classes by their worst normalized contribution across six heads. For a dropped class with mass point `a`, this adds at most `a‖v‖` to the numerator bound after its mass-interval deviations are charged; the denominator still includes all classes. The lower energy sums every class's lower mass times its squared norm lower bound. It buys either the selected exact 256-byte V prototypes or the complete compressed V bank, whichever is cheaper at the selected cutoff. The regional comparison uses the same norm fields and sparse V choice, first paying to refine regional K until its individual scalar-mass uncertainty fits 1.5% of weighted RMS. The final vector has a separate directed 5% check. All frozen sparse control calls passed that check. [Sparse-value code](sparse_values.py) · [Sparse control plan](sparse-plan.md)

| Matched calls | Workload | Regional+sparse p95 | Full-key+sparse p95 | Paired overhead | Regional wins |
|---|---|---:|---:|---:|---:|
| Greedy development | PG-19 | 13.268% | 12.355% | +0.967 pp | 0/33 |
| Greedy development | RULER | 9.965% | 9.330% | +0.656 pp | 0/33 |
| Previous 32K transfer, supplementary | PG-19 | 10.480% | 9.698% | +0.807 pp | 0/24 |
| Previous 32K transfer, supplementary | RULER | 7.626% | 7.180% | +0.461 pp | 1/24 |
| New 16K/24K transfer | PG-19 | 12.548% | 11.648% | +0.900 pp | 0/4 |
| New 16K/24K transfer | RULER | 9.377% | 8.952% | +0.446 pp | 0/4 |

On RULER seed 38, 32K offset 18, regional K plus sparse V paid 121,984 B less for keys, routing and the remaining fields, then paid 106,496 B more for values. Its net saving of 15,488 B was the only win in the 48-call supplementary comparison. On the closest development loss, RULER seed 40 at 16K offset 31, it saved 62,080 B outside V but loaded 73,728 extra V bytes. A development-only scan that purchased values in batches using the actual provisional output norm tested K budgets of 0.5%, 1.5%, 3% and 4.5% on six 32K calls. All 24 such comparisons favored the matched full-key control. This leaves a measurable target for another position synopsis: preserve the exact-mass V routing closely enough that extra V reads fit inside the remaining K savings. [Development](sparse-values.json.gz) · [32K](sparse-transfer.json.gz) · [Fresh 16K/24K sources](sparse-fresh.json.gz) · [Frontier summary](sparse-summary.json)

## Construction, scratch and scope

For each all-value policy, start from the same already-published complete joint dictionary. The model charges a read of its 128-byte header, its 16-bit chronological ID stream rounded to whole lines, and 1,024 B per joint prototype. Both arms reuse the same exact raw suffix and its ordinary append writes. The complete transcode writes the new header, compressed K/V banks and compressed IDs. The mixed transcode writes a shared header, two aligned 16-bit region arrays, 16-bit postings, flags, grid parameters, synopsis pages, compressed bulk K and V banks, and an aligned 256-byte raw K for every eligible class/group for independent refinement. The writer reads once in this model, with enough local construction space to sort by class and regenerate the native positional K from the loaded prototype. Every regenerated key was checked against the native post-RoPE capture. A second construction price takes the captured post-RoPE K from storage, charging an extra 512 B per prefix row. These are prefix-transcode models from an existing store. The CPU evidence does not measure a growing regional writer's seals, a device allocation limit, or query latency. [Per-history construction ledgers](summary.json)

Over eight transfer queries per source, the mixed representation's extra publication exceeded its warm savings for all three PG-19 histories by 23,040–216,064 B. For all three RULER histories the warm savings paid the publication and left 6,400–117,888 B under local regeneration. Workload totals are a PG-19 deficit of 333,440 B and a RULER saving of 206,976 B. The further native-K input pass reverses all six comparisons. These lifetime figures compare the frozen all-value policy to the complete compressed scan. The sparse-V comparison is a warm result; maintaining both raw and packed V choices adds one raw 256-byte V prototype per class and group plus each norm table. [Construction totals](summary.json)

On one cold query per group in each transfer history, the reference's sampled Python/NumPy query-local allocation peaks were 12.75–18.41 MB, excluding preexisting immutable stores, oracle tensors and native-library allocations outside the tracing allocator. For each actual transfer layer invocation, rereading just three decision tables and their lower energy field in the frozen batch loop takes at least 269.58–560.54 MB of *local* reads. This cost exceeds the warm format-byte margins if those reads cross the billed interface. The wire verifier reconstructs class assignments from the serialized header, count/representative arrays and postings, checks code grids and flags, and reproduces sampled mask and output digests. The check file includes exact local byte categories and the forced fallback. [Wire and scratch check](check.py) · [Measured receipt](wire-and-scratch.json)

Covered ordinary mass is the sum of the original dense probabilities on unopened keys, measured after the call. The numerator and denominator bounds allow the summary to represent that mass directly. The experiment supplies no small missed-mass guarantee for a sparse retrieval set. Reading the bulk exact classes, the singleton synopsis records or all norm tables scales with the number of records. Construction, header visits and exact fallback carry no sublinear bound as the history grows. Li's candidate-generation question remains open. Layer 13 has different value associations; the layer-zero equality used by the pair certificate does not transfer to its contextual values.

## Reproduction

The scripts take the repository checkout at `ca646452ef26f22fd6d5a2d1b9fb48aa347ff288`, the native capture roots, and the physical `JOINTKV2` roots from the original layer-zero reproduction. Each case checks the archived NPZ, every Q/K/V operand digest, all regenerated prefix K/V rows, the exact suffix, and the original native store files listed in the receipt. Native input generation, model pins and public prompt recipes are in the original packets. [Greedy capture and joint stores](https://github.com/robbiemu/sufficient-work/blob/ca646452ef26f22fd6d5a2d1b9fb48aa347ff288/artifacts/kv-cache-reuse/layer0/README.md) · [Pinned teacher capture](https://github.com/robbiemu/sufficient-work/blob/ca646452ef26f22fd6d5a2d1b9fb48aa347ff288/artifacts/rekv-engineering/README.md)

`reproduce.sh` runs all three partitions, the two layout screens, the four budget screens, aggregation, format checks and the forced fallback. It verifies all deterministic call receipts against publication. Python 3.12.10, NumPy 2.5.5, zlib 1.2.12 and the arm64 baseline rotation implementation were used for this replay. The sampled Python allocator high-water marks can vary; the reproduction compares its format bytes and numerical checks without requiring those sampled counts to repeat exactly. Set `PYTHONPATH` for the pinned NumPy if it is outside the chosen Python environment.

```sh
rtk proxy bash "$PACKET/reproduce.sh" "$REPO" "$PYTHON" "$GREEDY_BF16" "$GREEDY_JOINT" \
  "$SEVENTH_BF16" "$SEVENTH_JOINT" "$SEVENTH_MANIFEST" "$MIDDLE_BF16" "$MIDDLE_JOINT" "$OUT"
```

The deterministic summaries alone need only standard-library Python and the committed evidence. [Checksums](SHA256SUMS)

```sh
rtk proxy python3 -B "$PACKET/summarize.py" "$PACKET/oracle.json.gz" "$PACKET/development.json.gz" \
  "$PACKET/transfer.json.gz" "$OUT/summary.json"
rtk proxy cmp "$PACKET/summary.json" "$OUT/summary.json"
```

