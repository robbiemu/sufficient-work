# Native hull review at the first interior seal

**Reproduced.** At SmolLM3 PG-19 nominal 64K, layer 17, KV group 0, offset 127, both four-group grants at width 16 have room for a live index. Every tested rounded hull exceeds the historical split price. An independent lower bound also excludes *any* choice of local native prototype IDs under the proposal and access rules below. [Receipt](receipt.json) · [Replay](check.py) · [Variable partitions](variable.py)

The subject is the frozen set of three programs and three receipts identified by SHA-256 in `pins` of the receipt. The inherited operands and comparators use repository revision `43ba6a4221b72b403f44703509f686729da84f02`. I independently reconstructed the [grant](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/review/grants/review.md) masks and words at this seal, then reran the frozen physical [split](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/artifacts/kv-cache-reuse/rolling-pilots/split-prefix/review.md) entry point. The support, prototype and historical split JSON files reproduced byte for byte.

## Which comparison was checked

There are 65,152 sealed rows and 64 exact suffix rows. The candidate retains row zero and the suffix, using the best of these paid scores per head. The initial 65 K rows and all 651 distinct V rows cost **183,296 B**. The historical split uses the same QKV and tape, its own quarter-octave grid and 618 V rows. Its K and V total **3,808,384 B** (3,650,176 + 158,208). The same 128 B norm line is excluded from each side. A strict win with a free index allows 14,160 additional 256 B K rows.

The candidate fixes the `sink:0:16` / `mass-sparse` thresholds and stopping rule. The five checkpoints divide each paid mass lower bound by 512, 896, 1280, 1792 and 2560. The four zero-based stops are `[1, 3, 1, 2]`. Write $\sigma_h$ for the best paid score and $b_h$ for a regional upper score. A row is proposed if some head satisfies

$$
 b_h-\sigma_h \ge \log \tau_h + \log U_i .
$$

Here $\tau_h$ is that head's earned threshold and $U_i$ is its shared row mark. The test gives the union over the actual levels because each head's thresholds decrease through its stop, and the same envelope applies throughout. Buying every proposed key and evaluating true membership preserves those stops. The cost calculation assumes that the scheduled path reaches issuance. These controls price the inherited sample. They do not run a new production issuer on each hull.

| Granted regional upper score | Width | Proposed rows | Joint B before index | Room B |
|---|---:|---:|---:|---:|
| True maximum of full scores | 16 | 3,496 | 1,078,272 | 2,730,112 |
| Sum of contiguous group maxima | 16 | 9,100 | 2,512,896 | 1,295,488 |
| Sum of rotary-pair group maxima | 16 | 8,633 | 2,393,344 | 1,415,040 |
| Sum of contiguous group maxima | 32 | 15,589 | 4,174,080 | −365,696 |
| Sum of rotary-pair group maxima | 32 | 14,734 | 3,955,200 | −146,816 |

Each grouping has four blocks of 32 coordinates. The rotary order is $0,64,1,65,\ldots,63,127$. Coarsening a fixed grouping on these nested dyadic partitions cannot lower the sum of group maxima. The true full-score grant at width 16 leaves 2,599,680 B after the inherited 32 B records and 128 B descriptor.

The rounded replay covers both orders, widths 4 through 128 by powers of two, and 1, 2 or 4 prototypes with count below width. For each of 34 settings I decoded the actual 16 B records and verified a vertex or dyadic segment witness for every eligible row in every group. The recomputed proposal mask agreed address by address with the reader. The cheapest arm uses rotary pairs, width 4 and two IDs. Of 16,288 nodes, 14,594 saturate. Its 59,968 proposals and 32,576 prototype addresses overlap on 29,987 rows. Including the retained K, 62,622 K rows plus 260,736 B for the aligned records and descriptor cost 16,291,968 B. With V this is **16,458,624 B**, exceeding split by 12,650,240 B.

## Why picking different IDs cannot rescue these flat frontiers

For each disjoint node $R$, exclude row zero and choose $c\ge1$ distinct local prototype IDs $P$ common to the four groups. In each group $g$, every eligible key must be within Euclidean radius $r_g$ of the convex hull of its selected projections. Assume the reader buys all these native prototypes and all proposed native keys at 256 B per distinct address, with perfect overlap credit. Its raw dot upper bound is at least

$$
 B_h=\sum_g\left(\max_{j\in P} q_{hg}\cdot k_{jg}+\|q_{hg}\|r_g\right).
$$

The corresponding score divides by $\sqrt{128}$. Each summand dominates $S_{hg}=\max_{i\in R}q_{hg}\cdot k_{ig}$ by convexity and Cauchy–Schwarz.

Let $d_R$ count proposals forced by $\sum_g S_{hg}$. At least $\max(c,d_R)$ distinct K rows are bought within $R$. For example, forced counts $0,3,1$ and two prototypes per node cost at least $2+3+2=7$ rows. A global maximum of the two totals would charge only six. The smallest two-ID floor over both layouts and widths 4, 8, 16, 32, 64, 128 and 256 is 14,296 rows at rotary width 16. Even free metadata gives 3,843,072 B. With the 16 B records and descriptor this rises to 3,908,352 B. Increasing $c$ cannot reduce the floor.

For one ID the only survivors of that first screen are widths 8 and 16. I tried **every eligible local ID**, setting each radius to its exact maximum group distance, and minimized the union of the ID and its proposals per node after seeing the tape. Width 8 needs 65,110 rows in contiguous order and 65,026 in rotary order. Both width-16 optima need all 65,151 non-sink sealed rows. Integer square-root bounds leave no undecided comparisons. This relaxation covers even query- and tape-aware ID choices.

## Extension to variable counts and widths

This additional argument allows each node of a disjoint cover to choose either order, any positive feasible count and an aligned dyadic width in $\{4,8,16,32,64,128,256\}$. It grants metadata for free. To bound the attainable radius in group $g$, write $x_i=k_{ig}$. For any nonzero direction $a$,

$$
 L_i(a) = \frac{[a\cdot x_i - \max_{j\ne i}a\cdot x_j]_+}{\|a\|}
 \le \operatorname{dist}(x_i,\operatorname{conv}\{x_j:j\ne i\}).
$$

The inequality follows by projecting every convex combination on $a$. For the zero direction take zero. For each row the program keeps the best of six integer directions, starting at the displacement from the componentwise floored mean and averaging in displacements from the other row of greatest projection. It divides by a checked upper bound on the norm and rounds down. The result remains a lower bound for each row omitted from $P$. Of the largest $c+1$ such bounds at least one belongs to an omitted row, so their smallest $\rho_g$ is a lower bound on $r_g$.

For any selected ID $j$, the raw upper bound $B_h$ is at least

$$
 F_h(j)=\sum_g \max\{S_{hg},q_{hg}\cdot k_{jg}+\lfloor\|q_{hg}\|\rfloor\rho_g\},
$$

in integer lattice units. The largest $F_h(j)$ among $c$ selected IDs dominates the $c$-th smallest over all local IDs. Applying the shared-mark comparison to that order statistic gives a new forced count. The same union floor applies. The calculation replaces the ineligible sink with a duplicate of row one. This preserves support and the full convex hull. The duplicate separation is zero and the extra choice can only lower the order statistic at fixed radii. The proposal count excludes the sink.

The program uses this refinement through count eight and width 64 when $c$ is smaller than the panel width. For larger counts it uses true group supports and at least nine IDs. Selecting all rows pays the row count. Beyond width 64 the simpler bound grants the true supports and assumes only one required ID. Minimize over counts and layout per node, then take the cheaper of a node and its two children. The last 128 rows form a separate root beside 254 width-256 roots. A second scalar shortest-path calculation checks every maximum width. The resulting bounds on *additional* raw K rows are 16,579 with contiguous order, 15,740 with rotary order, and **14,734 when order also varies per node**. The latter costs at least 3,955,200 B with V and the initial K, already 146,816 B over split. The variable-partition argument is a new extension of the fixed-width review and warrants separate review before use as a premise.

## Arithmetic, evidence and limits

The independent checker lifts BF16 queries, keys and values to integer units $2^{-14},2^{-21},2^{-30}$ respectively. It compares raw integer dots with outward logarithmic intervals in $2^{-35}$ dot units, using 45-digit Decimal and adjacent floats around marks and thresholds. For radius checks it verifies dyadic segment residuals with split integer products and bounds each projected norm product by consecutive integers. The checker rejects unresolved mask decisions.

It matches the archived hit and heavy address hashes on all 11 head-level visits, the V union and all four output vectors. The [prior independent guard](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/review/grants/audit.py) gives the archived stopping decisions. For an additional check on actual rounding, outward exponentials and rational thresholds give 112-bit fractional weight intervals. Integer numerator and denominator bounds place every sampled coordinate strictly inside the two FP32 rounding midpoints of the emitted word. The largest archived issued bound is 4.96712% and the largest observed dense error is 0.67715% of original weighted value RMS. The inherited call budget is 5% over four heads and five planned checks under fresh independent ideal row marks. A seeded tape supplies finite replay evidence.

The separate [K3](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) diagnostic measures original attention mass on unbought keys. At width 16 the worst observed fractions are 2.58564% for contiguous supports and 2.70085% for rotary supports. The cheapest rounded arm leaves about $3.77\times10^{-7}$ as a fraction after reading nearly every key. These are retrospective measurements.

This is a single-seal exclusion under a specified raw-row purchase rule. An ancestor that filters proposals before a descendant purchase, a cheaper per-row refinement, other grids or tapes, and joint hull support all require new analysis. For instance, two prototypes with group scores $(1,0)$ and $(0,1)$ have joint maximum 1 and a sum of maxima of 2. The lower bound uses the latter. Nothing here establishes a speedup, a growing-cache theorem, or the pinned p95 [K4a](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/investigation/7461a2a8-ef42-45f8-835d-0510f1ce557c.md) comparison. A follow-up can test the cost of reading compact per-row bounds only at proposed addresses.

## Reproduction

Run from the repository root with assertion-enabled Python 3.12.10 and NumPy 2.5.5. Set `Y` to that interpreter, `SUBJECT` to the frozen dyadic package, `RAW` to the authenticated `raw/smollm3` directory, `REVIEW` to this review directory and `OUT` to writable scratch. Set `TAPE` to a writable `.npy` path and generate it on archive-compatible Darwin. Spark's local libm changes 8,958 words. The archived raw tape digest is `340d987357b33a0f4d703893a55479a1ef32bf00da89fd9296abf90f27152dec`.

~~~sh
rtk proxy timeout -k 5 25 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$Y" -B "$REVIEW/check.py" --make-tape "$TAPE"
~~~

I ran the remaining checks on Spark with the authenticated tape. The physical split uses `check_split.py` and `split_control.py` from the same freeze. Their respective SHA-256 hashes are `2192a6c097e49b3a69a4949f7cdded29233e3554c49dbbe90d7dea7d23da8ae8` and `cc21ecbd1d5a65bfc304962ceb7a0f3b63ee8fe28d6fb1bb29c9f186fc46d99f`.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy timeout -k 5 90 "$Y" -B "$SUBJECT/support.py" "$RAW" "$OUT/support-127.json" --offset 127 --tape "$TAPE"
rtk proxy timeout -k 5 180 "$Y" -B "$SUBJECT/prototype.py" "$RAW" "$OUT/prototypes-127.json" --offset 127 --widths 4 8 16 32 64 128 --counts 1 2 4 --tape "$TAPE"
rtk proxy timeout -k 5 190 "$Y" -B "$SUBJECT/check_split.py" --archive "$RAW/pg19-65536/layer_17.npz" --tape "$TAPE" > "$OUT/historical-split-127.json"
for file in support-127.json prototypes-127.json historical-split-127.json
do
    rtk proxy timeout -k 5 10 cmp "$OUT/$file" "$SUBJECT/evidence/$file"
done
rtk proxy timeout -k 5 15 "$Y" -B "$REVIEW/check.py" --self-test --variable
rtk proxy timeout -k 5 240 "$Y" -B "$REVIEW/check.py" --variable --subject "$SUBJECT" --raw "$RAW" --tape "$TAPE" --out "$OUT/receipt.json"
rtk proxy timeout -k 5 10 cmp "$OUT/receipt.json" "$REVIEW/receipt.json"
~~~

The earlier reviewer supplied the per-node union bound and an initial checker. I reran that checker on the frozen revision and cross-checked its 34 proposal and raw-key address sets, singleton optima and output hash with `--prior`. The replay above runs independently of that earlier checker. It uses the frozen publisher and consumer for the actual wire and the published clock and numerical guard for the historical control.
