# Native high-score lookup and a fresh residual-mass audit

SmolLM3 PG-19 64K, layer 17, KV group 0, offsets 0 and 383. The physical split comparators buy 3,609,984 and 3,418,240 K bytes. Their matched V reads are 148,224 and 97,536 B. All four-head readers also use a 128-B value-norm record. The following controls use 128-B transfer lines and direct 256-B BF16 K rows.

## How many high rows matter

`geometry.py` rebuilds integer BF16 dots in units of 2^-266 from the authenticated archive. At the original per-head terminal thresholds the unions contain 152 and 117 sealed heavy rows. Their complements still contain 0.3383 and 0.4417 unnormalized head-0 ordinary weight. Reading row 0 plus the exact tail attains all true maxima on these calls. Ruling out a larger unseen score still requires evidence.

Suppose a constant per-head cap c certifies each unseen row, and a reader only combines these caps as (m-r)c after buying r direct rows. To match the four ordinary allowances at the previous unit-slack split-budget stop, each individual cap must be at most its allowance divided by the minimum number of unopened rows at a split-sized bill. Perfect classification at these cutoffs requires at least 23,020 and 21,335 unique raw rows, before any index query. The corresponding K floors including the tail are 5,909,760 and 5,478,144 B. These allowances belong to that earlier issued-word transcript. Other stops and other transfer rules can change the tolerable omission. Even the earlier gate's very generous 5%-of-original-mass allowance requires 9,752 and 6,248 raw rows respectively. Here the maximum native tail value norm is within the pool's known maximum, as the generous necessary condition requires.

## Hash lookup and fixed transcripts

For a query q, recenter the keys by a fixed vector. In a norm bin with radius R, lift the centered key k to (k,sqrt(R^2-||k||^2)) and the query to (q,0). An isotropic Gaussian hyperplane matches signs with probability p(x)=1/2+asin(x)/pi at cosine x. A table concatenates k independent signs; L independent tables exclude an item with probability (1-p(x)^k)^L. The ideal-Gaussian probability is over new hash planes on fixed inputs. A fixed published index with a reuse-dependent future query requires a simultaneous or conditional guarantee, independent randomness, or a deterministic verifier. The archived dense-generated inputs are fixed independently of the hash seed. Original row marks are distinct randomness.

For the common rule guaranteeing each possible threshold-qualifying item a miss probability at most delta, even delta=.05 *per item* is generous. Each consulted table occupies a separate line. Any configuration within a hard query budget has at most M=floor((budget-tail-1)/128) tables in any one lookup. We grant an independently chosen radius, bit depth, table count, and exact norm to each row, ideal bin pruning, all shared four-head raw reads and zero posting bytes. We require a non-adaptive table count within each bin/head. For a below-cutoff row let a<t be its unpadded cosine and threshold cosine. Padding multiplies both by z=||k||/R. For |t|<=1 put U=p(max(0,t)) and r=p(a)/p(t). Since x p'(x)/p(x) is increasing on (-1,1), p(za)/p(zt)>=r. The derivative has sign pi/2+asin(x)-x sqrt(1-x^2)>0. Thus p(zt)<=U. From (1-p(zt)^k)^L<=delta and L<=M one has U^k>=1-delta^(1/M), which upper-bounds k. Also L>=log(1/delta)(1-p(zt)^k)/p(zt)^k. Row inclusion probability is at least

    1 - exp[-log(1/delta) (1-U^k) r^k].

The log of the product in k is concave. Evaluate both endpoint bit depths to lower-bound inclusion over all admissible depths. When t exceeds 1 the exact-norm grant can skip the item. When t is below -1 all items qualify. Count a true qualifier at probability 1-delta and take the largest headwise lower inclusion probability per shared row; linearity of expectation needs no inter-row independence. `collision-v2.json` and `conditioned-v2.json` numerically evaluate these expressions in binary64. Report coarse MB values. If L exceeds M that particular rule already spends at least the comparator on its probes. These are expected-cost exclusions of a hard-budget, single-probe family with full raw rechecks. They leave multi-probe, other hash families, partial K refinements, early termination, different recall contracts and p95 open.

| Ideal lookup screen at delta=.05 per item | Cold expected direct K floor | Seal expected direct K floor |
| --- | ---: | ---: |
| Original heavy cutoff, zero center | 4.95 MB | 4.56 MB |
| Original heavy cutoff, first-4096 mean | 5.01 MB | 4.72 MB |
| Hybrid min-expected cutoff, first-4096 mean | 8.11 MB | 7.88 MB |
| Hybrid with free matched anchor score and norm, frozen 32 external anchors | 7.69 MB | 7.51 MB |
| Same 32 after phase transport to position 65,024 | 4.93 MB | 4.61 MB |

The hybrid's t is 0.0230123 or 0.0182285 and it charges small original marks separately. These expected-cost floors already exceed the complete split K budgets. The anchor grant supplies the exact per-row projection and residual norm, and runs the relaxed angular bound on the orthogonal complement. True anchored row scores are computed using the verified BF16 q and K. Phase transport initializes external features using the pinned model's theta 5,000,000 and L17 rotary mask. The phase reference stays fixed for both endpoints, independent of either q. The closest of 32 strictly prior same-history queries can achieve a 2.27 MB floor at seal, rising to 3.62 MB under .0025 per-item miss. Publishing a new query anchor over older keys requires backfill. The comparison here grants that entire step. [Pinned SmolLM3 config](https://huggingface.co/HuggingFaceTB/SmolLM3-3B/raw/a07cc9a04f16550a088caea529712d1d335b0ac1/config.json)

`writer.py` sorts actual four-byte (bin,12-bit signature,local row) records in each of 64 independent tables. It uses one immutable cold run and three subsequent 128-row runs. The finite RNG and binary64 signs define a reproducible experimental writer. Its indices occupy 16,647,424/16,746,112 B in addition to raw K, including a 1,024-B frozen center, seed/config header and run headers. Each 128 appended rows writes 32,768 record bytes and one 128-B header; fused publication needs the new rows and computes 768 width-129 signed projections per key, otherwise reread 32,768 K bytes. It prices binary-search lookup and all candidate rows over the four heads. On the hybrid cutoff it buys 2,445,440/3,636,224 B including 872,832/933,888 B in table/header lines. It misses 1,456/558 qualifying cold/seal head-0 rows after sharing all candidate keys. Dense verification would require the untouched raw K and leaves the index access as sunk cost. The original small-mark cutoff can rescue some missed high rows on a particular tape. A complete fixed-tape candidate certificate must verify every unresolved row that could still meet its mark, or use a sound alternative bound.

## A paid audit after receiving a valid high-row list

Freeze the candidate set, a proven pivot and valid caps c_i on the positive weights of all remaining rows before revealing any original Li marks. Let S=sum c_i. Independently draw row i with replacement with probability c_i/S and draw a uniform U per trial. Define the bit 1{U<=w_i/c_i}. The bits are iid Bernoulli(D/S) for the fixed omitted ordinary total D. A binomial upper confidence endpoint gives D<=S p_plus except with the allocated audit probability. Repeated rows use fresh independent clocks. Overcounting an ambiguous/rounded bit preserves the upper-bound coverage by monotonicity. Newly audited distinct rows may join the retained set. Subtract their directed lower ordinary sum from the original upper D. Selection and audit coins remain independent of the original marks, so conditional-on-mask retained-word and omission theorems still apply. The audit confidence statement itself is unconditional over its observations, not a posterior guarantee given a favorable result. Variable trial counts need an anytime bound or a preallocated grid. If c_i or the candidate list are statistically valid, spend additional risk for their construction and rerun the resulting gates.

The two policies here use deterministic *granted* high lists at common powers c=2^-16 and 2^-18; they are fixed across all heads and endpoints. A reader can start with the known row-0/tail pivot lower witness, enumerate every row above c times that witness, and buy the high keys to establish the true pivot. Here that witness equals the actual max. For 2,048 audits per call, all heads share the same uniformly drawn row and 32-bit audit clock. The ideal iid-uniform law can be coupled by rounding clocks down, and an upper endpoint of w_i further overcounts. A dyadic upper binomial quantile is checked with integer CDF arithmetic. The retained gate spends .04 per head, full-grid missed HT and count spend .0075, and the new audit spends .0025. Each policy is evaluated separately; comparisons across policies do not select a new policy with joint confidence.

| Granted 2^-18 + 2,048 paid audits | Cold | Seal |
| --- | ---: | ---: |
| High rows / distinct additional audited rows | 8,027 / 2,007 | 5,234 / 2,012 |
| Direct K | 2,585,344 B | 1,871,360 B |
| V | 188,160 B | 111,616 B |
| Earned levels | 42, 41, 32, 40 | 32, 37, 33, 47 |
| Max observed FP32 error in original weighted RMS | 0.5751% | 0.5927% |
| Room for all high-row production and delivery before matched K+V tie | 984,704 B | 1,532,800 B |

All eight sampled head words passed the existing 5%-of-original-weighted-RMS test and the realized missed HT/count stayed inside the reported caps. At 2^-16 one head fails in each group, requiring the real dense replacement with 16,662,784/16,760,832 B apiece for K and V, plus norm. The high oracle builds its list from all sealed K, 16,646,144/16,744,448 B, and currently exceeds the savings. Uniform complement draws need an addressable high set; an explicitly delivered contiguous sorted uint16 list alone would cost 16,128/10,496 B before its directory. Receipt K prices presume reuse of audited rows and all offered high IDs in query-local memory. The hash writer above does not supply the granted high list.

## Sharp boundary for independent audits

Let the same stored summaries and the same responses on an all-small null be compatible with a bad completion for each k-subset T of N unopened rows. Until a probe hits T data and random coins can be coupled. A null path issuing the proposed cap without touching T is a false issuance on that bad completion. For worst-case error at most delta,

    E_null[1_issue binom(N-|probes|,k)/binom(N,k)] <= delta.

Average the preceding coupling inequality over all T. For k=1 and null sparse-issuance probability s, E[|probes| 1_issue]>=N(s-delta). For a fixed-size uniform sample the no-hit probability attains the displayed binomial ratio. A concrete two-dimensional BF16 example stores each sealed key's norm 1 and zero projection on e1. Use q=(0,16), all sealed k=-e2 except an arbitrary single +e2, and a tail k=(0,17/16) fixing the pivot. The baseline total at N=65,024 is below 10^-4. The hidden replacement alone contributes exp(-1/sqrt(2))>0.49, so a 0.02 ordinary cap fails. This bound applies only when all such completions remain compatible with paid evidence. At the other extreme S<=a and actual residual D<=B-g with B>g>0, a Bernoulli audit with O(a B g^-2 log(1/delta)) trials can distinguish the two sides of the gap via binomial Chernoff/KL tails (assuming B<=a). This gives a sublinear *audit component* if the expression is o(N). Producing the caps and satisfying the retained word gate remain additional costs.

## Reproduction

Use the prior evidence checkout at 2e303809e9fbe9b1aa55c6bdba654558aacabc8d, including its existing bound-slack and progressive-prefix packet. Run from that checkout's root, with assertions enabled. Set P to this packet, OUT to a fresh scratch directory, RAW to the authenticated raw/smollm3 directory, and PY to the pinned Python 3.12.10 / NumPy 2.5.5. The copied cutoff-split.json is the other branch's exact hybrid target.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
ARCHIVE="$RAW/pg19-65536/layer_17.npz"
rtk proxy "$PY" -B "$P/geometry.py" "$PWD" "$ARCHIVE" "$OUT/geometry.json"
rtk proxy "$PY" -B "$P/collision.py" "$OUT" "$OUT/collision-v2.json"
rtk proxy "$PY" -B "$P/conditioned.py" "$OUT" "$RAW" "$P/cutoff-split.json" "$OUT/conditioned-v2.json"
rtk proxy "$PY" -B "$P/writer.py" "$OUT" "$P/cutoff-split.json" "$OUT/writer-v2.json"
rtk proxy "$PY" -B "$P/audit_mass.py" "$PWD" "$ARCHIVE" "$OUT/audit-0.json" --offset 0
rtk proxy "$PY" -B "$P/audit_mass.py" "$PWD" "$ARCHIVE" "$OUT/audit-383.json" --offset 383
```

The authenticated native input is SHA-256 539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495. The source and compact receipt hashes are in SHA256SUMS. The two g*.npz intermediates contain decoded native inputs and can be regenerated locally; they are unnecessary for distributing the compact packet.
