# How did eight repairs finish before two?

*An illustrated guide to [Certified Compact Attention at Decode Time](rekv-certified-compact-attention.pdf) · [TeX source](rekv-certified-compact-attention.tex) · [Earlier guide](refinekv-mixed-state-rescoring-guide.md)*

Picture a language model partway through a book. Six attention heads share 32,741 visible rows of data. They start by reading most of those rows from a compact copy. Three heads can't yet certify their answers. Which parts of the original should they read?

On this query, choosing again after the first repair cuts four repairs to two. Yet the fastest of the three repair schedules reads **eight**. We'll follow tile 150 through all three schedules, then put the rest of the decoder back into the experiment.

The [earlier guide](refinekv-mixed-state-rescoring-guide.md) answered a question about *bytes*. Four constructed caches looked identical through their page summaries. Opening some pages revealed which others were worth reading. One new ranking saved 17.5% on average against the best common order under the matched byte charges. On [96 recorded Qwen groups](../records/01c69cc2-2f07-4024-b069-c7d04c00fd0b.md), the original box certificate at the 5% limit required every page on the 32-checkpoint grid, whatever the order.

The engineering extension changes what the first scan sees, how it bounds the remaining error, and what counts as a win. We can now time the whole calculation on an NVIDIA GB10. Our example comes from the [held-out attention measurements][groups] for Qwen2.5-1.5B-Instruct, PG-19 book 29973, layer 27, group 1, offset 36. The book, layer, group and tile numbers below let you [find the case yourself](#8-check-the-example). Indices start at zero.

## 1. Put two copies of tile 150 in memory

Each position supplies a **key** and a **value**. Call the pair a *row*. A head compares its **query** $q$ with each visible key $k_i$, including the one just added. A better match gives the corresponding value $v_i$ more weight. Here each vector has 128 coordinates. The exact answer is a weighted average.

$$
a_i=\exp(k_i^\mathsf{T}q/\sqrt{128}),\qquad
Z=\sum_i a_i,\qquad N=\sum_i a_i v_i,\qquad y_{\star}=N/Z .
$$

Call $Z$ the **mass**. We can add up masses and weighted sums one tile at a time. Multiply all weights by the same positive number and the answer stays the same. The device uses this freedom to keep the numbers in range as it combines tiles.

A **KV group** shares the stored keys and values among six heads. Each head brings its own query and gets its own answer. Group 1 has 255 complete tiles of 128 rows and 101 more rows at the end. Check the count by multiplying $255\times128+101$.

Tile 150 holds rows 19,200 through 19,327. In the original, every key and value coordinate occupies two bytes in the BF16 number format. That makes $128\times(2+2)=512$ bytes per row.

To **seal** a tile, make a compact copy and record bounds on what the copy loses. The earlier reader used one average for a whole page. Here we keep a code for *every* coordinate of *every* row. An offset and a slope convert each integer code back to an approximation.

$$
\text{approximation}=\text{offset}+\text{slope}\times\text{code}.
$$

![One pair of coordinates shrinks from 16 key bits and 16 value bits to 10 and 6. Across the tile, 32,768 code bytes and 1,216 header and bound bytes sit alongside the 65,536 original bytes.](rekv-certified-compact-attention-figures/01-tile.svg)

*Figure 1. The bit widths show the space each coordinate gets. The four 32-row pages in a tile share the offsets and slopes. Each page has its own bounds on the reconstruction errors.*

The compact tile costs **33,984 bytes**. Its codes occupy 32,768 bytes, the offsets and slopes 1,024, and the page bounds 192. The first scan uses all 255 compact tiles and reads the last 101 rows, the **suffix**, in BF16. It visits every visible row. On the coded rows, the GPU can do the integer dot products exactly within the supported ranges. It still has to account for the information lost in coding.

> **Predict.** If we repair tile 150, do we pay the difference between its two sizes or the entire 65,536 bytes?

The compact scan has already happened. Repair reads the original keys **and** values, so add 65,536 bytes of unique data. In the arithmetic, the new contribution *replaces* the old one. In memory, both copies stay in place. The next query can start from the compact copy again.

## 2. Ask each head whether it can stop

The device will return a vector $y$ rounded to BF16. For each head, measure the length of its error using the Euclidean norm, written $\lVert \cdot\rVert_2$. The allowed error is

$$
\lVert y-y_{\star}\rVert_2\le 0.05 V_{\max},\qquad V_{\max}=\max_i\lVert v_i\rVert_2 .
$$

The reference $y_{\star}$ uses **real arithmetic on the original BF16 query and all visible BF16 keys and values**. The scale is the length of the largest visible value vector. Even if positive and negative values nearly cancel and $y_{\star}$ is close to zero, that scale can be large. If all values are zero, the admitted return is zero.

The reader computes a number called **pressure** for each head. A passing pressure $p$ certifies that the returned vector's error is at most $p V_{\max}$. A pressure over 5% means the check hasn't established the requested accuracy. The actual error may already be small.

![In group 1 the first pressures exceed 5% on heads 1, 2 and 5. After one wave all six pass. Head 1 goes from about 6.07% to 2.19%.](rekv-certified-compact-attention-figures/02-heads.svg)

*Figure 2. Each pair of bars shows one head's pressure before and after eight parallel repairs. The dashed line is the 5% limit. Heads 1, 2 and 5 start above the line.*

Follow **head 1**. Its first pressure is about 6.07%. After repair the pressure is about 2.19%. Here $V_{\max}\approx77.27$, so the allowed error length is about 3.86 and the device certifies an error of at most 1.70. A separate computation that encloses the exact dense answer puts this return's error below **0.086%** of $V_{\max}$, or less than 0.067 in length. The device can stop using its own bound. The independent calculation happens outside the timed read.

### How can the check work without the full answer?

For each tile the scan supplies a mass, a weighted sum and allowances for errors in both. A key error can change the weights and affect *both* sums. A value error affects the weighted sum. The allowances also cover the device arithmetic, including rounding the final answer.

Here is the short argument from [§3 of the paper](rekv-certified-compact-attention.pdf). Put all sums on the same scale. Let $\widehat Z>0$ be the mass used by the device. Suppose we have bounds $B$ and $A$ such that

$$
|Z-\widehat Z|\le B,\qquad \lVert N-\widehat Z y\rVert_2\le A .
$$

The second bound already accounts for the BF16 return. To change $\widehat Z y$ to $Zy$, allow another $B\lVert y\rVert_2$. That makes $A+B\lVert y\rVert_2$ an upper bound on $\lVert N-Zy\rVert_2$. We still have to divide by the **true** mass. All we know from the mass bound is that $Z\ge\widehat Z-B$.

For the compact check to proceed with nonzero values, the reader needs a positive lower bound $L$ on $V_{\max}$. Set $t=0.05L$. To meet the tolerance, it suffices to show

$$
A+B\lVert y\rVert_2\le t(\widehat Z-B).
$$

Move $tB$ to the left and divide by $L\widehat Z$. This explains the expression the pressure bounds from above.

$$
\frac{A+(\lVert y\rVert_2+t)B}{L\widehat Z}\le 0.05 .
$$

The extra $tB$ accounts for uncertainty in the divisor. If the pressure passes at $p\le0.05$, then $t\ge pL$ and the same argument gives the sharper error bound $pV_{\max}$. The [implementation][device] uses conservative bounds on the vector lengths and rounds the threshold down.

If any heads still fail after repair, the reader computes **checked dense attention** for those heads using the original rows. Dense arithmetic also has rounding error and must issue a passing pressure. An unsupported return gets infinite pressure and cannot be consumed. The guarantees depend on the [arithmetic and data validation requirements][attention].

## 3. Watch tile 150 change places

The first check does two jobs. It tells us which heads need help. It also gives each sealed tile a score from its contribution to the error calculation. For a shared tile, take the largest score among eligible heads that still fail. Here those are heads 1, 2 and 5.

In the initial ranking tile 174 comes first. Tile 150 comes **sixth**. Now try three schedules with a budget of up to eight repairs each.

![The frozen sequential reader repairs tiles 174, 157, 193 and 140. Refresh jumps from 174 to 150. The parallel reader takes all eight initially ranked tiles together. The schedules require five, three and two checks respectively.](rekv-certified-compact-attention-figures/03-repairs.svg)

*Figure 3. Each column is a place in the initial ranking. Filled boxes are tiles actually read from BF16 backing. Tile 150 keeps the same column so you can see the jump.*

- **Frozen, one at a time.** Check after each repair, following the original list. After four, all heads pass. Tile 150 stays compact.
- **Refresh, one at a time.** After repairing 174, score the remaining tiles again using the updated statistics and failing heads. Tile 150 now comes first. Repair it and all six pass.
- **Frozen, one wave.** Issue all eight repairs together, including 150. Then check once more. Figure 2 shows this result.

After the wave all six heads, including the three that passed initially, use updated masses, weighted sums and error allowances. Each combines 8 restored tiles, 247 still compact and the original suffix. That's the **mixed state**. Freezing the *order* for this query leaves the *test for stopping* free to use everything the repairs revealed.

> **Predict.** Which schedule reads the fewest original bytes? Which one waits for the fewest check results?

| Schedule for this group | Unique BF16 repairs | Checks including the first | With reuse | After scrub |
|---|---:|---:|---:|---:|
| Frozen, sequential | 256 KiB | 5 | 123.1 µs | 186.6 µs |
| Refreshed, sequential | 128 KiB | 3 | 92.5 µs | 147.1 µs |
| Frozen, parallel | 512 KiB | 2 | 67.2 µs | 119.4 µs |

These are [median synchronized wall times][groups] over 48 replays. **Reuse** means running the same reader just before timing it. A **scrub** writes a separate 64 MiB buffer before timing. Both conditions include writing the current row, attention, checks and output. The layouts are already in memory.

Refresh wins the comparison between sequential schedules. The parallel reader needs four times as much unique repair data as refresh, but can start all eight without waiting for the result of tile 174. It also uses a static CUDA graph, a prearranged sequence of GPU operations. The sequential readers use conditional dispatch. The last row measures the whole change in schedule.

Across the [64 held-out groups][group-summary], this was the only path changed by refresh. It cut the sequential total from 25 to 23 tiles. The parallel reader issued 80 tiles in 10 groups and finished sooner than both sequential readers in every group under both conditions. None needed dense completion. For the 384 parallel head returns the largest independent error bound was 0.532% of $V_{\max}$.

### Count the bytes three ways

For this group the [receipt's accounting][report] gives

$$
\underbrace{255\times33{,}984}_{\text{sealed tiles}}
+\underbrace{101\times512+192}_{\text{suffix and its page fields}}
=8{,}717{,}824\text{ bytes}.
$$

Add 512 KiB for the wave and the unique operands plus headers come to about **8.81 MiB**, compared with **15.99 MiB** of raw keys and values. That counts each selected tile once. A KiB is 1,024 bytes and a MiB is 1,024 KiB. The [GPU kernel][device] requests it separately for all six heads, so the wave alone can request **3 MiB** of loads before cache reuse. Neither count measures bytes transferred from device memory. Those transfers also depend on what is already cached, and kernels use scratch space.

Finally, *resident capacity* counts even the original tiles never opened by this query. Each sealed tile occupies $65{,}536+33{,}984=99{,}520$ bytes across both copies. A smaller first scan costs **about 52% more storage per sealed tile** than keeping only the original.

## 4. How can 32 extra bytes save a 65,536-byte repair?

The compact reader is useful only if the test can pass while many tiles are still compact. Here's a small example of how the *same codes* can give a tighter test.

Suppose the error in one reconstructed key is $e=(1/2,1/32)$ on two coordinates, and the query is $q=(0,32)$. All other coordinates are zero. This is a pencil calculation for one part of the check. The error in the dot product is exactly

$$
e\cdot q=\tfrac12\times0+\tfrac1{32}\times32=1.
$$

But during the scan we don't have the individual errors in front of us. Multiplying the lengths of $e$ and $q$ gives a safe upper bound of $\sqrt{257}\approx16.03$. The large error on the **first** coordinate inflates the bound even though the query uses only the **second**.

The scan already loads the slopes to use the key codes. Suppose those slopes are $w=(1,1/16)$. Divide the errors by these slopes and multiply the query by them, coordinate by coordinate.

| | First coordinate | Second coordinate |
|---|---:|---:|
| Rescaled key error | $1/2$ | $1/2$ |
| Rescaled query | $0$ | $2$ |

The dot product is still 1. Now the product of the two lengths is just $\sqrt{2}$. After the attention scaling by $1/\sqrt{128}$, the old bound is about 1.42 and the new one is **0.125**. We improved the bound without changing the answer or reading the original key.

In the real reader a seal records two extra numbers per page. One bounds the largest rescaled error length of a row. The other bounds how much the whole page's error matrix can stretch a query. These cost $4\text{ pages}\times2\text{ numbers}\times4\text{ bytes}=32$ bytes, already included in Figure 1. The scan takes the smaller of the original and rescaled bounds for each purpose. Very small slopes are raised to a positive floor for this calculation. Query coding and arithmetic errors have their own allowances.

A second change concerns the **logit**, the number inside the exponential. Previously, a packed page with a logit error bound above 1 failed the compact check for that head. Now, up to 2, the reader can bound the change in the exponential and multiply by the page's weights. A page carrying little weight may contribute little error even with the larger bound. Above 2, that page still prevents a compact pass for the head. The output limit stays at 5%.

In a [separate development replay][bounds] on 16 difficult groups, at a cap of eight *sequential* repairs, the original check passed 13 groups, rescaling passed 15, and the two changes together passed all 16. Total repairs were 61, 44 and 33. This comparison measures what the tighter bounds buy. The parallel schedule pays for a whole wave whenever it needs one.

## 5. Put the other KV group back

So far we've compared three ways to repair. Could we just read the original data faster?

**Raw split-K** divides the rows into chunks, calculates partial sums in parallel and combines them. **Packed exact** does that with a lossless representation of the original BF16 words. “Exact” describes the recovered inputs. The attention calculation still uses finite-precision arithmetic.

![For book 29973 with reuse, raw split-K is fastest on group 1 at 28.7 microseconds. With both groups, compact wins at 97.2. After a scrub packed exact narrowly wins at 180.2 versus 182.2 for compact.](rekv-certified-compact-attention-figures/04-scope.svg)

*Figure 4. Median synchronized wall time on the same book, position and layer. Compare [group 1][groups] with [both groups together][layers]. Shorter bars are faster.*

With immediate reuse, raw split-K beats every repair schedule on group 1. Now run both groups together and assemble the 12-head result. Each group issues eight repairs, yet compact wins. Scrub the cache first and the lossless reader edges ahead. In fact, this is the **only** scrubbed two-group loss to packed exact among the 32 held-out cases.

Why might a second group matter so much? GB10 has 24 MiB of L2 cache, fast memory shared across the GPU. For this layer the original keys and values occupy about 32 MiB, the lossless inputs 23.9 MiB and the compact inputs counting both waves once about 17.6 MiB. The difference could matter when the same reader runs again. A comparison of sizes alone can't tell us which data stayed in L2. The experiment didn't measure cache misses or memory traffic.

The [full near-32K panel][attention] covers four PG-19 books and four RULER prompts, two positions and two layers each. For two-group attention, the workload medians were 36–37% lower with compact than with packed exact under reuse, and 7.6–8.8% lower after the scrub. At 8K on an earlier panel, packed exact won all 12 two-group comparisons in both conditions. A shorter scan leaves less time to save against the cost of running the check.

## 6. Let the cache grow by one row

Let's return to book 29973, layer 27, group 1, **earlier in the book and in a separate experiment**. This time it runs alongside RULER seed 37. Every step executes all 28 decoder layers and appends each group's new key and value. A device counter tracks which rows are visible. The append updates the bounds for the raw page and the largest value length before the read. If the new value is longer than any seen so far, the 5% allowance grows with it.

At 31,615 visible rows, 246 tiles are sealed and 127 rows are waiting. One more row completes tile 246. We can **promote** it now by building its compact copy and measuring its errors on the GPU. Or we can keep reading those 128 rows in BF16 for a while. In either case the new row takes part in attention immediately.

![At 31,616 rows tile 246 is full. Immediate promotion leaves no raw suffix. With a 124-step delay the suffix reaches 251 rows at length 31,739, then drops to 124 at 31,740 when tile 246 is sealed.](rekv-certified-compact-attention-figures/05-promotion.svg)

*Figure 5. Follow the [staggered schedule][driver] for this group. The strips start at row 31,488. They omit the 246 older sealed tiles. The first strip shows the state just before the timed run.*

The [promotion rule][promotion] sets a delay $d$ from 0 to 127 per group. At visible length $n$, the number of sealed tiles is

$$
\left\lfloor\frac{\max(n-d,0)}{128}\right\rfloor .
$$

Here the book is the first request. Its group 1 in layer 27 has index $4\times27+1=109$ out of 112 groups. The driver assigns it delay $d=\lfloor128\times109/112\rfloor=124$. The suffix can grow to $127+d$ rows, at most 254. In this group it reaches $128+123=251$ raw rows. Append one, seal 128, and $251+1-128=124$ remain raw. While the full tile waits, each first scan uses its 64 KiB of original rows. The scan on the promotion step itself already uses the new compact copy, as do subsequent scans. The originals remain available for repair.

**Promotion adds a lasting copy. Repair uses the originals for one query.** Both can happen in the same decode step.

### What does staggering save?

Count two requests, 28 layers and two KV groups per layer to get $2\times28\times2=112$ groups. The layers run in order. Immediate promotion puts 112 seals into a single decoder step every 128 steps. Staggering gives the groups different delays. In this [256-step run][paired] it puts one seal into each of 224 steps. **Both schedules do 224 seals.**

Compare the two steps where the visible length reaches a multiple of 128. With staggering, the step at 31,616 rows takes 22.971 ms, down from 23.246. At 31,744 rows it takes 21.371 ms, down from 21.807. Yet the slowest step anywhere in the run takes 23.429 ms with immediate promotion and 23.473 ms with staggering. The total also rises slightly, from 5.610 to 5.633 seconds. The schedules also leave different rows compact. At the first boundary, for example, the 112 groups issue 680 tile repairs with immediate promotion and 312 with staggering. These whole-step times include that change in work.

## 7. Whose answer is within 5%?

As the model advances, each reader's outputs feed later layers. Those layers produce new queries, keys and values. Even if we feed the **same tokens** to two runs, their stored vectors can differ.

![On the compact run's current inputs, the 5% test compares the BF16 return to dense real attention. The return feeds the next layer. A separate packed run has its own inputs and continues from its own return.](rekv-certified-compact-attention-figures/06-reference.svg)

*Figure 6. Imagine pausing the compact run at one head and giving a copy of its inputs to a mathematician. The mathematician's exact answer is the reference. Only the device return goes on to the next layer.*

The contract follows the **actual state of the run**. It gives no 5% bound on the distance between two decoders' final predictions. In greedy generation each run also feeds back its own highest-scoring token, so a single disagreement can change the text both readers see from then on.

In the [three primary pairs][paired] near 32K, each book and RULER prompt came from the earlier attention panel. Staggered promotion gave $3\times256\times2\times28\times12=516{,}096$ head returns. Of these, 3,073 used checked dense completion. Every head passed. A [separate audit][audit] on development prompts checked 576 returns around promotions under both schedules by independently enclosing the dense answer. Its largest error upper bound was 0.711% of the largest visible value norm.

When the runs were fed the same next tokens, the staggered and lossless readers chose the same top token on **1,506 of 1,536** predictions. The raw and lossless controls disagreed on 31. In [two greedy runs][greedy], staggered and lossless agreed at **358 of 512** generated positions. These are observations about predictions. The guarantee in Figure 6 holds locally even after the runs diverge.

### How much time is left to save?

The [decoder timer][serving] includes projections, appends, promotions, attention, checks and any dense completion, the rest of each layer, and the final scores and token choice. **Prefill** processes the prompt and builds the initial model state. Each schedule starts from the same prefill. Prefill, cache setup, graph capture and warmup are outside the timed steps. The lossless control packs the prefill and keeps the growing suffix raw.

Here are the length comparisons with two requests following fixed token sequences in CUDA graphs. Compare **total synchronized decoder time** for staggered compact against **lossless packed split-K** on GB10. Ranges describe the tested prompt pairs.

| Visible length | Pairs | Steps per pair | Staggered time relative to lossless |
|---|---:|---:|---|
| [About 8K][short] | 2 | 128 | 1.5–2.7% longer |
| [About 16K][medium] | 2 | 128 | Within 0.4% |
| [About 24K][long] | 2 | 128 | 2.1–2.8% shorter |
| [Near 32K][paired] | 3 | 256 | 2.3–6.2% shorter |

The full decoder does substantial work outside attention. The near-32K reduction here is much smaller than the 36–37% measured by immediately repeating an attention layer. The two experiments also give the cache different opportunities for reuse.

**Batch size matters.** Near 32K, staggered won against both split-K controls on four of the [six prompts run singly][single]. In [one four-request run][four], 256 steps took 7.14 s with staggered promotion, 7.06 s with immediate promotion, 8.06 s with lossless packing and 8.23 s with raw split-K. The requests share model weights but each brings its own KV cache. With four requests the staggered schedule can put two seals in a step.

**Memory and setup matter.** At capacity 31,871 for two requests, compact reserves 2.585 GiB for both copies and metadata. Raw KV alone takes 1.702 GiB. Scratch and model weights cost extra. On the book 29973 pair, immediate compact saves 0.367 s of timed decode against raw, but its first graph setup takes 2.355 s versus 0.408 s. That extra setup time exceeds the saving. Setup can include first-use compilation. Reusing a graph spreads this cost over many steps.

So the useful questions for a deployment are concrete. How many caches are active together? Can both copies stay resident? How often will a prepared graph run? A separate [two-slot test][turnover] reused a graph when a request changed, but paused both slots for admission. Paged compact storage, concurrent prefill and adaptive scheduling remain open.

## 8. Check the example

You can inspect the archived timings without a GPU. Run this from the repository root with Python 3. It prints the tiles in Figure 3, the number of checks, and the times with reuse and after a scrub.

```python
import gzip
import json
from statistics import median

path = "artifacts/rekv-engineering/panel/results/heldout-groups.jsonl.gz"
with gzip.open(path, "rt") as stream:
    case = next(
        r for r in map(json.loads, stream)
        if r.get("prompt") == "pg19-test-29973-32768"
        and (r["layer"], r["group"], r["offset"]) == (27, 1, 36)
    )

for arm in ("sequential", "refresh", "fixed"):
    times = [round(median(case["latency"][c][arm]["wall_us"]), 1)
             for c in ("warm", "after_scrub")]
    print(arm, case[arm]["selected_tiles"], case[arm]["checks"], times)
```

For Figure 2 compare `initial_pressure` and `pressure` under `fixed`. Look under `directed_normalized_error` for the independent upper bounds. In the [decoder receipt][paired], `boundary` marks a multiple of 128 visible rows and `promoted` counts groups scheduled to seal on that step. They answer different questions.

For a fresh run, start with the [attention build and capture instructions][attention] or the [decoder replay instructions][serving]. The [attention verifier][verifier] and [decoder summary][summary] check the archived runs against their protocols.

[attention]: ../artifacts/rekv-engineering/README.md
[groups]: ../artifacts/rekv-engineering/panel/results/heldout-groups.jsonl.gz
[group-summary]: ../artifacts/rekv-engineering/panel/results/heldout-group-summary.json.gz
[layers]: ../artifacts/rekv-engineering/panel/results/heldout-layers.jsonl.gz
[device]: ../artifacts/rekv-engineering/device/README.md
[report]: ../artifacts/rekv-engineering/panel/report.py
[bounds]: ../artifacts/rekv-engineering/bounds/README.md
[serving]: ../artifacts/rekv-engineering/serving/README.md
[driver]: ../artifacts/rekv-engineering/serving/decode.py
[promotion]: ../artifacts/rekv-engineering/serving/promotion-contract.md
[paired]: ../artifacts/rekv-engineering/serving/results/long-paired.jsonl.gz
[audit]: ../artifacts/rekv-engineering/serving/results/audit-decoder.jsonl.gz
[greedy]: ../artifacts/rekv-engineering/serving/results/greedy-paired.jsonl.gz
[short]: ../artifacts/rekv-engineering/serving/results/short-paired.jsonl.gz
[medium]: ../artifacts/rekv-engineering/serving/results/length-16k.jsonl.gz
[long]: ../artifacts/rekv-engineering/serving/results/length-24k.jsonl.gz
[single]: ../artifacts/rekv-engineering/serving/results/long-single.jsonl.gz
[four]: ../artifacts/rekv-engineering/serving/results/long-four.jsonl.gz
[turnover]: ../artifacts/rekv-engineering/serving/README.md#reusing-a-request-slot
[verifier]: ../artifacts/rekv-engineering/panel/verify.py
[summary]: ../artifacts/rekv-engineering/serving/summary.py
