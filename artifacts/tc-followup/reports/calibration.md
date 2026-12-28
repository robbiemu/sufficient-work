# What must a calibration service remember?

*Evidence for [C in PR 22](../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md) · [earlier result](../../../records/631be862-18a4-407e-aa31-545b3c886c56.md)*

On one constructed BF16 bank at the shape of a feed-forward expansion, **15,928 bits are necessary and sufficient** to return one optimal weight mask and its exact price at every second-product budget. The same number suffices to recover the exact losses of **every** mask. The reader already has all the weights and the encoded activation banks. Dropping the mask and keeping the price saves exactly **369 bits**. The issue is how much information the unquantized activations can hide inside the same rounding cells.

On the trained model the answer depends strongly on the service requested. With a wider activation menu, storing an attaining decision at every change of optimum took 29,908 bytes across 168 projections. One packed table retaining every mask's losses took 535,379. Both consume the same calibrated loss cells. A separate improvement to forming the original products reduced checked resident calibration time by **8.25%** against a compact dense implementation. We distinguish these three questions below.

## 1. Decide the contract first

Freeze a BF16 matrix of $m$ outputs and inner dimension $k$ and two batches of 32 BF16 input columns. Use the same W4 weights in both products. Measure the exact sums of squared differences from the original products on the represented numbers. For a rational ceiling $B$ on loss two, minimize loss one, allowing equality at the ceiling. The price means this optimal first loss. Report infeasibility below the least second loss. A witness is any attaining mask, including at ties.

Use the [registered grid](../../tc-overnight/plans/shared.md). Identity transforms, nearest-even scale and code rounding, endpoint saturation, positive binary16 scale clamping and scale one on zeros. For each consecutive tile of up to 64 outputs choose divisor 7 or 8 on the maximum magnitude of each row. Weight codes run from $-7$ to 7. Divide the maximum of each activation column by 127, with codes from $-127$ to 127. The deployed fields use $m(4k+16)+64(8k+16)$ bits, including scales. A retained calibration packet serves decisions. Emitting quantized tensors still requires access to those fields or the underlying operands.

**Precheck before calibration.** Verify disjoint tile supports, a fixed pair of batches, and a loss adding over outputs. These hold for isolated linear projections serving two known input populations. Switching a tile changes only its own terms. Each task's baseline loss and the signed changes from switching each of $g=\lceil m/64\rceil$ tiles recover the entire loss function by addition. This gives zero error at every mask, hence exact feasibility, prices and ties. With a mixed output metric the identity can fail already for $(w_1+w_2)^2$, where two costs of one combine to four.

For $l=\lceil\log_2 k\rceil$, let $a=1046+\lceil\log_2(32m)\rceil+2l$ and $b=517+2l$. The [original frame bound](../../tc-overnight/reports/calibration.md#before-calibration) for finite BF16 inputs and positive 32-bit dimensions is
$$
             56+\lceil 2a/8\rceil+\lceil 2gb/8\rceil\text{ bytes}.
$$
Add this bound over all consumers of a source bank and test against $128k$ input bytes. For the larger menu in §3 use **five** times this bound. Failure of the size test affects only the storage recommendation. At $m=64,k=2$ even the fixed frame bound loses. Wide maps at $k=896$ have many more input scalars than tile choices. Even two 76-tile consumers have a five-frame bound of 105,300 bytes against 114,688. All 96 distinct Qwen banks pass both size tests. One bank can feed several projections.

## 2. A lower bound even for the optimized answer

There are two distinct precision results. In the [full finite BF16 domain](../../tc-overnight/shared/theory/loss-information.md#necessary-even-for-optimizing) at $m=4864,k=896,g=76$, a priced witness can require **76,622 bits** while 83,792 payload bits suffice for every mask loss. This worst-case example uses extreme exponents. The following result keeps the same shape and replaces that construction by [fixed public data](../normal-bits/construction.md) at moderate scales.

Every nonzero source weight has magnitude in $[2^{-12},2)$ and each nonzero activation in $[2^{-14},16)$. Fix the constructed weights and both entire encoded activation banks. Allow all sources in this envelope producing that public information, including rounding ties. Supply those public data at no packet cost. The service has no source access at query time. Count fixed length or the worst-case length of a prefix-free code. All rows in the table include infeasibility detection. This is one synthetic, sparse bank, with no claim of typicality.

| Required output | Necessary bits | Sufficient bits |
|---|---:|---:|
| Every labelled mask's two losses | 15,928 | 15,928 |
| One optimal mask and price | 15,928 | 15,928 |
| Price alone | 15,559 | 15,559 |
| One mask alone | 8,358 | 15,717 |
| One mask, private lexicographic priority promise | 8,334 | 8,334 |
| One mask, public lexicographic priority promise | 7,964 | 7,964 |

The last two rows restrict the possible first-task preferences. At equal count the largest differing priority decides. The [order test](../interfaces/README.md#inverting-a-choice-only-service) is checkable from the gains by sorting and prefix sums. Without it, knowing both tile orders can still leave a forced answer ambiguous. The [longer comparison](../reviews/interfaces/windows.md) and [verification](../reviews/window-check/review.md) improve the first mask-only lower bound. The [corrected price proof](../interfaces/value-bit/README.md) closes the earlier one-bit interval. Use the table above for the full bank. The narrower early families in [normal-bits](../normal-bits/README.md) have their own counts.

### Why a budget oracle reveals the table

Write the losses on switching $S$ from /8 to /7 as
$$
              f_0-\sum_{i\in S}a_i,\qquad b_0+\sum_{i\in S}p_i.
$$
All $a_i,p_i$ are positive. Within either list the minimum exceeds $80{,}192{,}465$ and the spread is below $1{,}277{,}318$ by the [cell bounds](../reviews/price-challenge/capacity.py). For a list $z$ with mean $\bar z$, a $j$-set sum differs from $j\bar z$ by at most $j(g-j)/g$ times the spread, strictly less than $\bar z/2$. Hence counts strictly separate on each axis. The first feasible budget and the slack tail determine both first-loss endpoints and the second baseline. Round the improvement divided by mean first gain to infer the count, even without masks.

At the first budget allowing each new count, the cheapest tiles are forced, with greatest first gains first within an equal-price group. Successive differences therefore identify the multiset of **paired** prices and gains. For example, for prices $(8,8,9)$ and gains $(10,12,11)$ the first budgets relative to baseline are $8,16,25$. Improvements $12,22,33$ reveal pairs $(8,12),(8,10),(9,11)$. The improvement at budget 17 is 23. Using arbitrary later budgets in place of first ones would break the inversion.

With masks, compare the final masks of consecutive runs of identical price and gain at these thresholds. Their difference identifies the labels of the entire run, even if intermediate replies are nonnested. Thus a priced witness recovers all labelled losses. With prices alone a simultaneous permutation costs at most $76!$ in the count of possible tables per curve. With masks alone the run ends for second prices reveal all labelled second costs. The first offset can disappear. [Tie argument](../reviews/price-challenge/ties.md) · [Three interfaces](../interfaces/README.md)

### Where the last bit comes from

For each task the [construction](../interfaces/value-bit/README.md#common-displacements-and-distinct-vectors) supplies $N$ labelled tables with distinguishable gain vectors and aligned baseline sites. Hidden BF16 fields fill contiguous gain intervals in units of $2^{-83}$. The common displacement moves a cube of possible private gains. A unique largest digit identifies the shift. Within a fixed gain vector one can spread out or balance the displacements, changing the squared loss while preserving all gains. Short intervals of independent adjustments join the resulting baselines. Counting their average lengths yields
$$
           \frac{N^2}{76!\,2^{15558}}>1.0053515,
           \qquad\frac{N^2}{2^{15927}}>1.57643 .
$$
The two batches vary independently. Thresholds lie on a finite grid, so a zero-error randomized reader with a sure cap cannot evade this counting argument by varying its tie choices.

The [first proof](../interfaces/value-bit-first/README.md) overlooked the change to 52 repeated rows on columns 0 through 12. At fixed gains the low digits can still move. The repaired estimate adds $12(7/4096)^2+(7/32)^2$ in normalized units. The total for the affected and other residual terms stays below 0.657 against an allowance of one. The 511-entry prefix in the earlier lower argument also reaches three exactly. Both corrections are needed in reading the proof. [First check](../reviews/value-bit/review.md) · [Separate fixed-gain regression](../reviews/value-bit-recheck/review.md) · [Prefix correction](../reviews/price-challenge/review.md)

For sufficiency, [index the first containing cube](../codec/README.md) and give each gain vector an aligned interval of baseline addresses. Rounding down **cumulative** masses avoids losing a bit to independent rounding. Prefix counts, sums of digits and sums of minima suffice to rank and unrank without visiting the alphabet. The labelled product fits below $0.957120\cdot 2^{15928}$. To omit labels, sort one task and apply the same permutation to the other. Counting nondecreasing words including repeats bounds the product below $0.610393\cdot 2^{15559}$. Packing uses 1,991 or 1,945 bytes respectively, before headers and integrity fields. [Codec review](../reviews/price-index/review.md) · [Sorted address check](../reviews/interfaces/review.md)

Construction still pays for the original products and both decoded alternatives. Straight dense work is $O(64mk)$ plus quantization and packing. The address arithmetic has polynomial bit cost given the public bounds. Pricing a supplied mask needs at most $2g$ additions after decoding. Optimizing over arbitrary masks can take $2^g$ trials by direct search. A restricted priority promise gives a quadratic greedy solve. If all activations are known to equal their supplied A8 decodes, zero extra retained bits suffice with recomputation. Coarse budgets or tolerances can erase distinctions the lower bound uses.

## 3. A trained bank with independent activation clipping

Keep the same two groups of eight MMLU validation subjects and 32 columns each on Qwen2.5-0.5B. Use every one of the seven projection families on each of 24 layers. The [follow-up plan](../plans/clipping.md) adds four independent choices per batch between A8 divisors 127 and 128, one per eight columns, with the same code endpoints. These choices are private to each task and projection. Each weight bit remains shared. The deployment rate per projection is unchanged. The [96-bank comparison](../frontier/README.md) uses one activation bit per task and projection. Its fused policy also requires all consumers of a bank to agree.

A tile and column block have four losses $A,B,C,D$ indexed by weight and activation bits $00,01,10,11$. Their contribution is exactly
$$
            A+(C-A)w_i+(B-A)x_j+(D+A-B-C)w_ix_j .
$$
Sum over the disjoint rectangles. One baseline frame and four frames switching each block in turn on both tasks recover all coefficients. The two channels permit different choices in the tasks. All 38,016 mixed coefficients were nonzero. Treating each activation change at weight mask zero as reusable unchanged failed **15,120 of 21,504** checks.

At every second budget, try the surviving activation assignments and merge the two possible weight costs per tile, discarding dominated prefixes. Each remaining suffix is still available to the dominating replacement. Signed bounds remove a choice when its alternative is no worse for both tasks under every remaining opposing choice. A limit refusal means unknown. An [independent solver](../reviews/packet/review.md) checked all 43,008 activation branches, all 577 efficient pairs and every saved witness. On 163 projections allowing these choices strictly improved the optimal first price somewhere on the previously feasible domain. Two more gained only feasibility and three had identical staircases. These gains follow from enlarging the menu.

On projection 009, a layer-12 value map, an inclusive ceiling of 54.2 gives first loss about 53.55 with masks $(0,61)$. At 54.4 it gives 51.17 with masks $(1,204)$. Below approximately 54.15777 it becomes infeasible. Use the [exact knots](../calibration/curves/solve-009.json.gz) at boundaries.

## 4. Three costs to compare

### Producing the losses

Both methods start with resident verified BF16 operands and own activation caches. Both produce five checked frames per map, verify integer code products and sample original dot products directly. Charge each the same measured search and witness checks. Keep layers 0 and 12 for development and the other 154 projections for the alternating and reversed comparison. The [first sparse proposal](../reviews/packet/review.md#storage-and-clocks) for **quantized** products declined all 308 calls and took 111.256 s versus 111.091 s dense. The rejection work cost time.

The [second comparison](../plans/repair.md) targets the **original** product. Split each exact operand into leading and trailing digits with $w=\lfloor(53-\lceil\log_2 k\rceil)/2\rfloor$ bits per digit. The compact dense control omits zero trailing rows. The alternative computes the leading product, corrects trailing weights against both activation pieces and trailing activations against leading weights. It counts the interaction once. Admit when $128N_W+mN_X\le mk$ for the numbers of nonzero trailing entries. Otherwise use compact dense, and if two digits fail use the original exact route. Checks and refusals are included.

| Both passes, seconds | Compact dense | Guarded repair |
|---|---:|---:|
| Construction through packet checks | 12.908310 | 11.021921 |
| Direct arithmetic and digest checks | 9.255452 | 9.269933 |
| Common search and witness charge | 0.513584 | 0.513584 |
| **Total** | **22.677346** | **20.805438** |

Each pass used repair on 147 maps, compact dense on six and fallback on map 153. Overall, repair won 289 of 308 calls and 149 of 154 paired maps. On map 150 faster original products accompanied slower loss assembly and a 0.017723 s total penalty. The 8.2545% aggregate saving compares these implementations only. Capture including model setup cost 27.349 s separately. Builds, comparison startup, shared layer overhead, output receipts and independent audits are outside these resident totals. Search was timed once per map and charged equally on reuse. Arithmetic checks used the archived driver and receipts. Raw operands are unavailable locally. [Synthetic failures and checks](../reviews/repair/README.md) · [Full cost audit](../reviews/repair-clock/README.md)

### Retaining decisions instead of arbitrary mask costs

| Cohort | Five frames | Single coefficient table | Solved list, one witness per knot |
|---|---:|---:|---:|
| Development, 14 maps | 48,508 B | 45,172 B | 2,113 B |
| Comparison, 154 maps | 527,146 B | 490,207 B | 27,795 B |
| All 168 | 575,654 B | 535,379 B | 29,908 B |

The original fixed-/127 experiment used 115,420 bytes for the signed packets and an estimated 28,058 bytes for stored decisions. The new table compares the enlarged menu only. Unique BF16 source banks occupy 23,199,744 bytes. The three measured formats include headers, byte padding and integrity checks. A list answers optimum queries by binary search. It discards information needed for a supplied suboptimal mask.

**After computing the cells, before solving**, count the $u$ remaining weight bits and $v$ remaining private bits after signed elimination. There are at most $2^u$ efficient pairs because for a given weight mask the private choices can minimize both losses simultaneously. Further exclude a two- or three-bit pattern if flipping its bits improves at least one loss strictly and worsens neither for every allowed private setting. Use the surviving count to bound packed bytes. For search reservations still use $n=2^u,m'=2^v$ and test
$$
 m'(2n-1)+n\left(m'(m'+1)/2-1\right)\le50{,}000{,}000,\qquad
                     2m'n\le1{,}000{,}000 .
$$
The [proof and implementation](../serving/bound/README.md) give a sufficient screen for the actual empty-meter solver. The retrospective refinement certified smaller lists and bounded search on 165 projections by weight count, two more by pair exclusions and the last by triple exclusions. Earlier a looser screen abstained on 16. On 131 the pair exclusions left 232 settings, then two triple cuts left 216 and 204. The corrected upper list size is 7,808 bytes against 8,052 for the table. The [independent replay](../reviews/serving-bound/review.md) includes the correction to the number of triple cuts. No population guarantee follows.

The [boundary example](../serving/README.md#a-valid-input-where-the-storage-recommendation-reverses) uses one active row $(7,7/8)2^{i-4}$ per tile, and tasks with repeated inputs $127e_1$ and $127e_2$. First loss falls and second loss rises strictly with the sum of $4^i$ over /7 tiles. All subsets are efficient. At four tiles the list wins 244 to 320 bytes. At five it loses 452 to 389. Twenty active tiles already force more than a million knots.

### Serving the next query

The [paired service comparison](../serving/README.md#work-and-measurements) starts with identical calibrated cells. Both paths solve once and cache. Building the list costs more than encoding a table, but the list can be read back without solving. Across both comparison passes, build through replies took 0.453506 s for the table and 0.307120 s for the list. Common preparation, optional screens and retrospective audit cost extra. The refined screen alone took 0.063580 s and 0.063386 s on two separate passes. After loading, both use the same binary search. [Independent replay](../reviews/serving/review.md) checked 8,560 replies and all bytes. Local in-memory clocks cannot be added to worker measurements as an end-to-end benchmark.

## Assessment

The fixed objective, exact error bound and setup and use accounting meet the written criterion for a constrained answer. The storage theorem, the cost of building the exact cells and the service comparison stand separately. A fresh calibration against a fully optimized direct solver allowed the same sparse product repair and caching, timed from acquisition through delivery, remains open. So do generalization to new inputs, adaptive quantization feedback and downstream quality.

For reproduction, the [packet](../reviews/packet/review.md#reproduction), [repair](../reviews/repair-clock/README.md#reproduction), [service](../serving/README.md#replay) and [screen](../serving/bound/README.md#replay) checks use saved tables. The [bit count](../reviews/value-bit/review.md#reproduction) uses only constructed examples and integer comparisons. All reviews in this report are internal.
