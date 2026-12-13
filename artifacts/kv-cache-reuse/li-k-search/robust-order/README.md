# Certified attention on a paid approximate key order

A fixed projection order and purchased residual bounds can certify signed attention even when the true scores repeatedly reverse direction. On the same shuffled 65,536-row native BF16 path where the previous root gate accepts only two of $2^{128}$ strict sign patterns, the new root gate accepts **every sign pattern** when the 127 non-anchor query coordinates have magnitudes at most two. The anchor coordinate can be arbitrarily large in the integer-query model. For a predeclared four-head mixed-sign group with eightfold query scale, the interval reader used **1,423,232 B**, the previous reader used **33,555,072 B**, and a shared dense read cost **33,554,432 B**. Each emitted FP32 vector has deterministic error at most **0.039 times the dense attention-weighted value RMS**. [Proof, numeric reference and complexity](proof.md) · [Frozen evaluation design](design.md) · [Matched 65,536-row result](receipts/cycle-65536.json)

A separate full-rank path perturbs each non-anchor coordinate independently and adds intermittent larger offsets. At 65,536 rows, its second scale-8 head has **32,112 positive and 32,926 negative score steps** in the published order. Its score span is 6.951066. The reader used 147,712 B, including one original key and 229 residual boxes. Its actual RMS error ratio was at most **0.000022368291**. The exact uniformly weighted global mean, rounded to FP32, misses by **at least 0.457026451037 RMS**. Three other heads in the same group used dense completion, making the whole group more expensive than dense. [Per-head reads and directed output check](receipts/noise-65536.json) · [Global-mean check](receipts/mean-noise-65536.json)

## Matched reads

Each group contains four heads on one native shared K/V sequence. Source and index start cold, with retention across heads within that group. Count distinct aligned 128-byte backing lines. Add 1,024 B of native query inputs, 2,048 B of FP32 output stores and the supplied snapshot handle separately. No wall-clock or hardware claim is attached to these counts.

| Family at 65,536 rows | Query group | Heads returning through intervals | Interval reader, four heads | Previous monotone reader | Dense K/V |
|---|---|---:|---:|---:|---:|
| Cycling-axis | Signed, scale 1 | 4/4 | 4,864 B | 33,555,072 B | 33,554,432 B |
| Cycling-axis | Signed, scale 8 | 4/4 | 1,423,232 B | 33,555,072 B | 33,554,432 B |
| Cycling-axis | Signed, scale 64 | 0/4 | 34,288,896 B | 33,555,072 B | 33,554,432 B |
| Independently perturbed | Signed, scale 1 | 4/4 | 11,520 B | 33,555,072 B | 33,554,432 B |
| Independently perturbed | Signed, scale 8 | 1/4 | 33,995,264 B | 33,555,072 B | 33,554,432 B |
| Independently perturbed | Signed, scale 64 | 0/4 | 34,237,824 B | 33,555,072 B | 33,554,432 B |
| Cycling-axis | Previous deliberate monotone queries | 4/4 | 1,288,320 B | **438,912 B** | 33,554,432 B |

At scale 1 the four cycling-axis heads each inspect one original key. Their signed values come entirely from purchased checkpoints. At scale 8 the cold bills on those same keys range from 43,264 B through 1,408,512 B. The full-rank isotropic control at 4,096 rows used the dense fallback for all 12 held-out heads, paying 31,360–31,616 B of shared metadata above 2,097,152 B of K/V by group. The fallback limits attempted *distinct original keys*, so it can still accumulate unsuccessful index reads. Both synthetic path families have strong correlation along the preselected diagonal direction. Full affine rank and independent mixed query signs alone do not establish performance on decoder activations. [Address receipts at all sizes](receipts/) · [Isotropic control](receipts/isotropic-4096.json)

## How the reader and writer use the index

The writer fixes $t_i=k_{i0}$ and the direction $(1,\ldots,1)$ before seeing any query. It orders rows by $t_i$, breaking ties by the sum of key coordinates and then original ID. Each dyadic rank block stores a 256 B outward box for the other coordinates after subtracting $t_i$ along this fixed direction and subtracting the first rank's residual. A query purchases the original reference row, scalar endpoints, and whichever boxes it opens. A block's residual width at most $1/32$ in physical score units makes its nominal order adequate for geometric rank subdivision. Wider blocks may still return after local refinement. The query certifies an upper score reference within $1/32$ of the true maximum, computes finite directed exponential bounds and applies one global RMS test. A positive-weight result demands exact signed value sums from the accepted ranges. Computed dots, prefix sums and backing lines can be reused within a call. [Packed writer](storage.py) · [Query implementation](reader.py)

A source row contains 256 B of original BF16 key and 256 B of original BF16 value. The single retained order uses a 4 B original-row ID and a 2 B exact scalar anchor per rank. Every 64 ranks hold an exact signed value checkpoint in variable-width coordinate fields. The writer includes one box at each dyadic node down to 64 ranks, aligned headers, and the current directory. The final cycling-axis index is **1,181,824 B**, comprising 128 B of directory, 128 B of root header, 131,072 B of anchors, 262,144 B of IDs, 128 B of value field widths, 264,192 B of signed checkpoints and 524,032 B of boxes. The perturbed-path index is 1,180,800 B because its checkpoint fields differ. The previous single-order index on the cycling path was 527,104 B. [Previous independent accounting](../review/monotone/review.md)

Every reported size was built by actually appending one native row at a time. An append reads the old directory, retains the input, seals the single chronological block formed by its binary carry, and publishes a new immutable directory. Blocks smaller than 64 refer directly to the retained rows. Large blocks have stable flat virtual addresses, even as neighbors merge. A pinned directory holds its roots until release. The 130-row pin remains usable after the first 128-row root retires from the current prefix at 256 rows. The measured release reclaims 2,304 B. The allocator clears unreferenced extents and never reuses their virtual addresses. Concurrent mutation by multiple writers, durability and serving latency are outside the demonstration. [Version lifetime and signed-field checks](receipts/edges.json)

| Writer account through 65,536 actual appends, cycling-axis | Bytes |
|---|---:|
| Incoming K/V reads | 33,554,432 |
| Retained original K/V writes | 33,554,432 |
| Extra source reads for large seals | 201,326,592 |
| Old directory reads | 17,336,320 |
| New directory writes | 17,336,448 |
| Immutable root writes | 6,670,720 |
| Peak simultaneously published index | 2,315,520 |

Through this run, 1,024 appends sealed large roots and the other 64,512 published directly retained small roots at the carry location. The extra backing reads and writes total 242,670,080 B beyond common K/V ingress and storage. This amortization matters when only a few queries use the index. Build arithmetic, scratch arrays, live-query working memory, address translation, audit passes and allocator bookkeeping are separate from these backing-byte counts. The old monotone comparison reports its final-prefix seal separately. [All incremental writer counters](receipts/cycle-65536.json)

## Global-mean baseline

Following the registered panel, we added a cheaper baseline on the identical queries and rows. It stores the exact global value mean rounded to 128 FP32 words, and two paid score-width bounds. With $\Delta_j$ the coordinate range, $\widetilde\Delta_j$ the range of $k_{ij}-t_i$, and $\Delta_t$ the range of the anchors, the candidate logit widths are $\sum_j|q_j|\Delta_j/\sqrt{128}$ and $(|\sum_jq_j|\Delta_t+\sum_{j>0}|q_j|\widetilde\Delta_j)/\sqrt{128}$. Coordinate ranges round outward on shared power-of-two scales. The standalone published index is **896 B**, including 512 B of binary32 means. The baseline call takes its 8 B prefix length alongside the supplied packet address. Count those 8 B as additional group input, separately from the backing reads. The sheared check reads 256 B. If needed, the other bound costs one additional distinct 128 B line. A passing query buys the 512 B mean. A failed query buys the whole matching dense source and emits its certified result. The measured mean-writer receipt is a single final-prefix seal. The interval writer receipt covers all appends.

For score width $w$, the uniform distribution is obtained from the true attention distribution by reweighting with $T=e^{-s}$. If $a\le T\le b$, then $\operatorname{Var}(T)\le(b-\mathbb ET)(\mathbb ET-a)$, from $(b-T)(T-a)\ge0$. Maximizing the latter divided by $(\mathbb ET)^2$ gives $(b-a)^2/(4ab)=\sinh^2(w/2)$ for $b/a=e^w$. Centering the true values and applying Cauchy–Schwarz bounds exact-mean error by $\sinh(w/2)M$. The unweighted value RMS is at most $e^{w/2}M$. Rounding the exact mean contributes at most $2^{-17/2}$ times that unweighted RMS, including subnormals. The baseline therefore tests $\sinh(w/2)+2^{-17/2}e^{w/2}\le t$ for both $t=0.039$ and $t=0.05$. A 64-bit directed lower tick for $e^{-w/2}$ with an exact rational comparison suffices to certify passing. The separate verifier encloses the *actual* uniform output error and applies the same width test to the true dense logit span. Those dense observations never reach the reader. [Baseline implementation](global_mean.py) · [Matched receipt summary](receipts/summary.json)

Across the 84 held-out head–prefix pairs, the interval reader returned through intervals on 40 and the prior slope gate on zero. The 896 B global-mean index certified 12 pairs at 0.039 and 13 at 0.05. Among the 40 interval returns, 11 uniform means actually exceed 0.039 RMS and seven exceed 0.05 RMS. At 65,536 cycling rows, the first three scale-8 heads' uniform means miss by more than 0.410, 0.457 and 0.107 RMS respectively. All four returned together through intervals for 1,423,232 B, while the paid mean reader spent 33,554,816 B on that group at either tolerance. [All paired counts](receipts/summary.json) · [Directed uniform errors](receipts/mean-cycle-65536.json)

The 16,384-row cycling scale-1 group already passes the inexpensive global-mean check for all four heads, using 768 B of shared backing reads. At scale 8 on the same source, the interval reader costs 6,528 B across four heads, while the second head's actual uniform-mean error exceeds 0.062 RMS. On the 65,536-row perturbed path, every global-mean width check fails at both tolerances. The actual uniform mean for the third scale-1 head misses 0.039 RMS by more than 0.003, though it meets 0.05 RMS. The native held-out incidence and failures are part of the claim. [Cycling baseline at 16,384](receipts/mean-cycle-16384.json) · [Perturbed baseline at 65,536](receipts/mean-noise-65536.json)

## Context and reproduction

Page coordinate extrema and query-dependent page ranking are established in Quest. Tree bounds for kernel summation and maximum search also have substantial prior art. This experiment applies a paid residual projection, exact signed checkpoints, and the reviewed binary32 RMS test to a single synthetic cache order. Tzachristas and coauthors study output errors for top-$k$ truncation via discarded mass and head–tail values. Wang, Brunswic and Sengupta report that a search certified to discard at most 10% ordinary attention mass still read at least 99.7% of far keys in their measured setting. Those decoder measurements use another certificate and another output criterion. The results here supply a structural K certificate and a controlled synthetic test. Practical frequency on actual decoder caches is open. [Quest, ICML 2024](https://proceedings.mlr.press/v235/tang24l.html) · [Lee, Moore and Gray, *Dual-Tree Fast Gauss Transforms*](https://papers.neurips.cc/paper_files/paper/2005/hash/9087b0efc7c7acd1ef7e153678809c77-Abstract.html) · [Curtin and Ram, *Dual-tree fast exact max-kernel search*](https://doi.org/10.1002/sam.11218) · [Tzachristas et al.](https://arxiv.org/abs/2512.07647) · [Wang et al., §7 and Appendix I](https://arxiv.org/html/2612.13325v1)

The design file's SHA-256 is `598ac581c9d8109525380a48035485dd8d15a948a73e38e24ff71b9330037e49`. It was shared before generating the query panel. At each size each writer sees only its keys and values. The 12 native queries use separate, fixed PCG64 draws independent of the row seeds. The same query vectors run on all three families, so repeated tests across sizes are dependent. The different sizes use separately generated histories with size-dependent shuffles. The observer decodes the originals independently of the writer and encloses the dense weighted error of the actual returned words. The edge receipt exercises zero RMS, subnormals, cancellation at the largest BF16 values, positive energy below the audit grid, a rank-localized rare value, NumPy integer queries, a mixed-sign 705-bit query and a 16,385-bit score operand. [Registered fixture and seed details](design.md) · [Panel generator](panel.py) · [Independent dense observer used here](../alternatives/chain_replay.py)

The repository base is `e0c0c0d72ff12721ba72744eae3bac4cd69611b0`. The reviewed comparator and numeric dependencies are pinned in [the dependency manifest](dependencies.sha256). Run from the repository root with CPython 3.12 and NumPy. The short receipt checks existing matched results. The following commands also reproduce the individual experiments into a temporary directory.

~~~sh
P=artifacts/kv-cache-reuse/li-k-search/robust-order
T=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1
sha256sum -c "$P/dependencies.sha256"
python3 -B "$P/edge_checks.py" > "$T/edges.json"
cmp "$T/edges.json" "$P/receipts/edges.json"
for family in cycle noise isotropic; do
  for rows in 4096 16384 65536; do
    if [ "$family" = isotropic ] && [ "$rows" != 4096 ]; then continue; fi
    python3 -B "$P/panel.py" "$family" "$rows" --output "$T/$family-$rows.json"
    python3 -B "$P/global_mean.py" "$family" "$rows" --output "$T/mean-$family-$rows.json"
    cmp "$T/$family-$rows.json" "$P/receipts/$family-$rows.json"
    cmp "$T/mean-$family-$rows.json" "$P/receipts/mean-$family-$rows.json"
  done
done
python3 -B "$P/check_receipts.py" > "$T/summary.json"
cmp "$T/summary.json" "$P/receipts/summary.json"
(cd "$P" && sha256sum -c SHA256SUMS)
~~~

For a supplied native cache, prepend this directory to Python's module search path from the repository root. Use `storage.SOURCE_ROW` for each original little-endian uint16 key/value pair of width 128. Call `Writer.append(row)` in physical chronological order, retain the current handle with `Writer.pin()` if later appends may occur, get `source,index=writer.readers()`, and call `reader.query(source,index,handle,q)`. Convert each supplied BF16 query word with `storage.bf_units`. The returned NumPy uint32 vector holds the emitted FP32 words. Reuse the same two reader meters across heads for shared-line pricing. Release pinned handles when their queries finish.

## Observer correction after independent review

The original dense observer converted an unscaled wide integer score span to
binary64 before dividing by its physical scale. On a supported 952-bit query
this raised an exception although the final span was finite. The reader itself
returned the correct word. The [local adapter](observe.py) now reuses the
[corrected observer](../projection/observer.py) at the unchanged 0.039 RMS
tolerance. It scales in decimal arithmetic first and represents spans outside
binary64 as scientific strings. Two-row wide-query regressions and the existing
16,385-bit control exercise the corrected observer. Original author bytes are
preserved in the [fresh review](../review/robust-order/).
