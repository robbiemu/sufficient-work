# How much information does a flag answer reveal?

[HS criterion](../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) · [Prior round](hs-actions.md) · [Assessment and attribution](../records/60190de5-9f32-4d60-a4ac-0ed3b63da80e.md) · [Reproduction record](../records/d33cab9d-bcb6-4f51-9d6e-97435159a343.md)

**Unrestricted HS remains open.** On a raw sign Hadamard $A$ of dyadic order $d$ we need one shared sign mask $s$ for all $m$ normalized nonzero inputs $u_i$, with $\|A\operatorname{diag}(s)u_i\|_\infty\le\sqrt{2\ln(4md)}$. The deterministic $\widetilde O(md)$ budget pays for all [scalar reads, arithmetic and setup](../artifacts/kh-sprint-2026-12-19/h1/scan.md#statement). Probe results allow unlimited computation between reads.

## The decision this round changes

The strongest reason to change direction is the [two-packet comparison](../artifacts/hs-flags/identification.md). With arbitrary promised kernels, asking which of two groups contains more set flags can already force **exact labelled identification** in deterministic probe complexity, up to polylogarithmic factors and a polynomial change of order. The reduction tolerates $\lfloor N/32768\rfloor$ wrong bits on a side of length $N$, public kernel dimension, an inverse-polynomial gap and a fresh witness every call. A [different one-bit family](../artifacts/hs-flags/comparison.md) captures just exact row sums. These implications concern worst-case access. They give neither an efficient arithmetic decoder nor a necessity theorem for signing.

The distinction matters because each flag describes whether a coordinate of **one common** long boxed kernel vector is small. Magnitudes at most $\tau$ force zero, those at least $2\tau$ force one, and the middle is free. The solver chooses the vector. In the comparison construction one group of private table pairs agrees, while many pairs in the other group disagree. Only the **differing** group can have a nonzero output packet. Length forces enough of that packet above threshold. Among eight copies, at least $Q/4$ bits are forced on in that group for packet width $Q$. Even $Q/16$ errors leave at least $3Q/16$ there and at most $Q/16$ in the other group. Every legal choice reveals the same comparison. While the replies remain consistent with equality inside every private pair, the two possible active groups can both be realized until enough independent blocks have been identified. The all-equal input need never be promised. The proof accounts for this across many small tables. It does not read out a dense table in near-linear time.

**The question to take to a fresh review is whether that obstruction survives on actual signing requests.** The unrestricted solver may be much stronger than the algorithm needs. We paused after comparing the two directions, at robbiemu's request. The evidence does not yet favor either sign of a resolution.

## Independent assessment

ChatGPT 6.3 Pro supplied all three leads, the experiment and the replay after reviewing [the base revision](https://github.com/robbiemu/sufficient-work/commit/1c52e28b35da825eea800b21a2ac51753692d3a1). robbiemu commissioned the assessment and selected the continuation. The following table separates the checked leads from the ensuing investigations.

|Outside lead|Finding after independent checks|Limit|
|---|---|---|
|[Hidden switch](../artifacts/hs-flags/rounds.md)|At powers of four, $r$ fixed read batches require $\Omega_r(n^{1+1/(2^r-1)})$ probes at the fine coded radius. Near-linear cost needs $\Omega(\log\log n)$ batches.|The target sums are known. The actual regular center is hidden. The obstruction depends on limiting rounds.|
|[More wrong magnitude flags](../artifacts/hs-flags/lift.md)|For any fixed $0<\epsilon<1$, $\lfloor N^{1-\epsilon}\rfloor$ extra arbitrary errors per invocation suffice in the charged HS implication, including $N^{3/4}$.|The solver is hypothetical. Each call must have a common exact witness. The construction uses the explicit expansion bound linked in the proof.|
|[Noisy interval queries](../artifacts/hs-flags/intervals.md)|Recovering every exact sum needs $\Omega(\log d)$ batches with a fixed positive error fraction per batch.|Only linear interval measurements are available. A single raw column solves the sign ambiguity on the example.|

## What survives adaptive reads?

At order 4096, the [public-layout replay](../artifacts/hs-flags/rounds_check.py) gives two genuine tables that agree for a strategy making two batches of 2,048 probes. Starting afresh, the decoder uses 57,344 then 37,888 reads to narrow the location, and 1,024 more to find the $256$ by $16$ switch. In general one extra batch after the $r$-level construction suffices with the stated layout. Even after hiding both axes under signed permutations, the [single hidden path](../artifacts/hs-flags/hidden.md) admits near-linear charged reconstruction in $O(\log^2 n)$ rounds using the earlier rank disperser. One additional sum-changing minimum rectangle across the regions can be **detected**, with an abnormal line as evidence. This latter guarantee need not locate both supports.

At an arbitrary regular center we still need a way to find the first abnormal line or certify its absence. The [subset test](../artifacts/hs-flags/switches.md) can finish cheaply with a seed and a polylogarithmic affected side. [Learning shared pair correlations](../artifacts/hs-flags/bias.md) helps with a two-row exchange under a structural promise. The general [regularity verification bound](../artifacts/hs-flags/verification.md) and [one-switch certificate gap](../artifacts/hs-flags/pairs.md) remain within near-linear scales. A super-near-linear probe obstruction for exact sums would [rule out HS](../artifacts/h-geometry/amplification.md). Equality at one center still falls short of computing arbitrary products.

## Where the positive route stops

The [signed subtotal](../artifacts/hs-flags/lift.md#one-signed-subtotal-despite-bad-edge-information) lets different calls choose different witnesses while retaining useful length. When the target is fixed, such as the action $A\mathbf1$, even a sufficiently small **inverse-log fraction** of extra errors still allows [charged exact decoding](../artifacts/hs-flags/fixed.md) under the solver assumption. On moving slices, the [fixed moment argument](../artifacts/hs-flags/moments.md) gives the sharp signing peak in $\widetilde O(md^{1+\zeta})$ for each fixed $\zeta>0$, with flag powers chosen accordingly. Taking $\zeta$ to zero is unjustified. A [one-report obstruction](../artifacts/hs-flags/width.md) explains why simply preserving every possible point while halving the radius fails for a broad class of sets.

A smaller request can become too weak. On the [moving grids](../artifacts/hs-flags/resolution.md), sufficiently short lists of thresholds can admit a valid answer with no private reads. Longer lists on some families already require exact products. A promise of a feasible subtotal is material. We lack a general charged procedure to obtain useful flags from raw entries.

### Why the local fixes stop short

In the [one-row example](../artifacts/hs-flags/first.md), use four positive entries of magnitude one and four negative entries of magnitude just under one to illustrate two scales. At scale $1/2$, only the four positives need be marked. At $1/4$ all eight must be marked. Maximizing scale squared times count gives $1$ against $1/2$ and loses the cancellation. Subtracting the other four restores it. On growing cosets the winning report can defeat the first measured correction on every promised bin. For this specific report the two scales together recover a long motion.

There is a second issue. Even with small overall clipping loss, [two nearly cancelling rows](../artifacts/hs-flags/erasure.md) can cost $\sqrt d/16$ movement to halve their peaks. [Public auxiliary tests](../artifacts/hs-flags/slabs.md) exclude those examples under the moment hypothesis for fixed group sizes on large supports. They leave the number of independent violations uncontrolled. Neither fix provides the missing information about an arbitrary table.

## What to ask next

Before adding another correction, isolate the **first actual request** of the signing procedure. Give the solver the public layout and allow a single unknown supplied table. At the initial state use one flat input, uniform weights, zero score and the full support. Keep the packet, scale and edge measurements of the [first-call construction](../artifacts/hs-flags/clipping.md#how-large-a-subtotal-suffices), with $N^{3/4}$ errors. Ask whether every legal reply can still be forced to reveal which of two private groups differs.

The first check is to try to realize the two opposite promises using only that initial layout. A valid transfer must keep both extensions of an adaptive transcript, the promise on length, and separation after errors. It may not append a private comparison circuit or choose arbitrary new equations. Conversely a common legal response on the two extensions defeats that proposed encoding. It would leave open both another encoding and a general efficient signing algorithm. This is a proposed test for an outside review, with no result claimed.

## Evidence by question

Each result links the proof or construction and pins the evidence. The review beside it gives the independent checks and limitations. All claims are partial relative to HS.

|Investigation|Independent check|
|---|---|
|[Read batches and noisy measurements](../records/101f6c6c-9df9-4c33-a575-e53e371acb20.md)|[Review](../records/79d1bb78-28a2-498c-93a4-352f84827efb.md)|
|[Hiding the axes and finding a switch](../records/d6afa45c-377d-4ec5-b9fe-ee9a8dbd0225.md)|[Review](../records/7a8a2ae2-f6ba-4718-ac1c-0ffbc1e0898d.md)|
|[Arbitrary targets and two-row certificates](../records/cd7a0e4b-d9d4-4119-98da-4e440b122a76.md)|[Review](../records/6ff4618c-d92a-4712-876c-513f02ab70cb.md)|
|[Learning correlations from failed samples](../records/692d6021-c360-435e-b463-d7286b06db99.md)|[Review](../records/11ad46bb-1d08-41d5-b001-78703fcae3e6.md)|
|[Counting, comparing and identifying](../records/82c29ff2-92f2-441d-bab4-6d5ad3e73453.md)|[Review](../records/e3858cbc-d680-4b41-80f0-a96c4881f6c6.md)|
|[Power-saving flag errors](../records/2ce8477f-5396-41d1-b251-4b0877ae7a46.md)|[Review](../records/2388aca9-0e4a-4c9e-ac59-8ea917633821.md)|
|[Fixed actions and rectangle equality](../records/84b4555d-7559-4436-9d95-eb542c2e9518.md)|[Review](../records/aa50117f-6279-4cdb-9323-a6a5a86fba50.md)|
|[Moving slices and fixed moments](../records/8a4b16f1-c475-4118-91db-1e59f54ae232.md)|[Review](../records/c3dd6482-bf71-4389-aada-e9745cb43b3f.md)|
|[When fixed answers or scattered reads work](../records/a227894b-6b7e-4e3d-8be5-afc372096b8d.md)|[Review](../records/48214203-5fad-45f3-b557-ebe29f70d935.md)|
|[A transition in measurement resolution](../records/6db76c8e-c519-4ba5-b1cd-9813e28ec893.md)|[Review](../records/cb155965-590b-4bb9-b727-8a764439003b.md)|
|[Limits of shrinking every possible set](../records/25ebdd9a-7dc0-45dc-bbeb-0359a6cb778e.md)|[Review](../records/40853687-442f-422f-8962-6d3dc44e93b7.md)|
|[Limits of adaptive weighted solves](../records/d368b04e-c873-4ad0-8c65-fb7344ace0c4.md)|[Review](../records/57555bb9-24ad-47f4-a0b1-d7852d79e9c1.md)|
|[Measured progress and the first subtotal](../records/c96b7ff3-e4bf-4168-a2a9-8bb14c33f8b8.md)|[Review](../records/782c5aae-776f-4e75-a05e-7c77f1b3aa7a.md)|
|[Small excess and short spans](../records/9b25e95f-f84c-46dc-9b90-b0fe68f0d9c2.md)|[Review](../records/19124621-f545-4daf-98ac-c04a32a82985.md)|
|[Repair to a genuine Hadamard](../records/88c023a6-e836-40e1-a9b8-06597be3d2fa.md)|[Review](../records/a0c8ad77-1d8b-45c3-bbab-422447fe5d4b.md)|
|[Cost of a universal prediction](../records/e10b2426-1ddf-4bfc-b37c-52f315989c2a.md)|[Review](../records/f215e559-2fe5-4f8f-8f54-f0c33e3c0eb0.md)|
|[One mask over a neighborhood](../records/41fec23c-0b8a-4064-b3c4-c6157dab6023.md)|[Review](../records/b9de58a5-13ca-4a6f-aa0c-8dcc82de94b6.md)|
|[A weighted certificate of existence](../records/9c4fd608-4268-42a8-8efe-bf39f1ab9605.md)|[Review](../records/6b45d275-5e8b-4289-95da-cee4f1af4d1a.md)|
|[Predicted peaks on a sparse support](../records/cb76f07e-2782-4d37-b22b-5687fedae67d.md)|[Review](../records/654a9372-6e25-44c7-853c-11132d6ac50c.md)|
