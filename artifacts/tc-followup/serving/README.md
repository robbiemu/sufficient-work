# What to save for repeated hard ceilings

For the 168 [Qwen W4A8 projections](../plans/clipping.md), a packed list of every efficient loss pair and one attaining joint mask per pair used **29,908 bytes**. A single packed table answering arbitrary-mask loss queries used **535,379 bytes**. On this bank, if the only question is which mask minimizes one loss subject to a ceiling on the other, save the solved list. It costs more to build. An exponential counterexample below puts a limit on the advice.

The [comparison](../plans/serving.md) starts with the *same supplied exact loss cells*. Both readers cache the entire search across queries. Neither path skips acquiring the calibration data or computing the loss cells. [Independent raw-cost analysis](../reviews/packet/review.md) · [Code](service.py) · [Captured totals](totals.txt)

## Why both forms are exact

There is one binary shared weight choice per 64-row tile, $g=m/64$. There are eight private column-block choices, four per task. The frozen operands, grid and saturation rules are [specified separately](../plans/clipping.md). Each output entry has a unique tile and block. With $a,b,d,e$ the four cell losses in order $00,01,10,11$, its contribution is
$$
 a+(d-a)w_i+(b-a)x_j+(e+a-d-b)w_ix_j.
$$
Thus two offsets, $2g$ weight, 8 activation and $8g$ mixed terms suffice in units $2^{-532}$. The two task offsets include any shifts from [restoring the supplied five frames](../calibration/packet.py). This representation recovers the whole loss function, including interactions.

Alternatively sort the attainable pairs by increasing second loss. Keep one witness for each strict decrease in the first loss, minimizing first at equal second. Any discarded pair can be replaced without increasing either loss. For budget $B$, return the last affordable triple, or signal infeasibility if $B$ precedes the first knot. The first knot gives the matching feasibility threshold. Both readers compare exact rationals. The common [solver](../calibration/block_search.py) removes uniformly weakly dominated options, then applies this pruning after each tile within each surviving activation assignment and across the resulting lists. Within a branch the possible remaining additions are identical, so discarding a prefix preserves the entire lower envelope. The contract requires one attaining choice, with arbitrary ties. A resource stop propagates as `Stop`, never infeasibility.

Both formats include 24 header bytes and 32 checksum bytes per projection. In each stream remove the largest common power of two, pack the remaining integers at one width (at least one bit, including sign for nonzero signed magnitudes), then pad to a byte. For $n$ knots and widths $a,b$ in the respective forms, payloads including overhead in bytes are
$$
\begin{aligned}
 L_T&=56+\lceil 2a/8\rceil+\lceil(10g+8)b/8\rceil,\\
 L_F&=56+\lceil 2na/8\rceil+\lceil nb/8\rceil .
\end{aligned}
$$
The streams hold offsets and signed terms for the table, or both losses and a joint mask for the frontier. Counts and widths are per frame. The version fixes units and bit semantics. The joint mask packs the $g$ weight bits first, then the eight activation bits, low to high. The checksums protect against accidental corruption. Rechecking the source requires the supplied cells, or the operands to go further back. No code for emitting quantized tensors is stored. The deployed payload remains $m(4k+16)+64(8k+16)$ bits per map.

## Before running the search

In [`predict`](service.py), let $f$ count all remaining binary choices after removing universal weak dominations. Check each coordinate by summing the extreme differences over the current opposing choices. A removed alternative can always be replaced, with the same remaining choices and both losses no larger. Thus $n\le 2^f$. Decline when this exceeds the point cap. Bound either loss by its offset plus the positive weight terms for that task and all positive activation and mixed terms. A common power of two dividing all coefficients also divides every loss. These give a width upper bound, with one bit for zero. Use $g+8$ bits for each mask. If this bound on $L_F$ is strictly below the actual $L_T$, a completed frontier is guaranteed smaller. A sign screen is natural when the two workloads frequently prefer the same recipe. On this bank 83/168 maps fix every bit by that test alone. This first bound checks storage after the loss coefficients are available. A search-state limit needs its own accounting.

| Cohort | Maps | Knots | Separate requests | Five frames | Single table | Frontier | Predicted smaller | Observed smaller |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Development | 14 | 37 | 134 | 48,508 | 45,172 | 2,113 | 13 | 14 |
| Comparison | 154 | 540 | 2,006 | 527,146 | 490,207 | 27,795 | 139 | 154 |
| Total | 168 | 577 | 2,140 | 575,654 | 535,379 | 29,908 | 152 | 168 |

The original five-frame storage promises arbitrary-mask loss queries as well. Across all cases, 16 abstentions and zero wrong size assurances. Projection 131 has 58 knots. Its bound is 9,961,528 bytes against the table's 8,052, yet the actual frontier is only 2,239. On projection 009 the second loss is approximately 54.15777 or 54.38275. Raising the ceiling from 54.2 to 54.4 changes the attaining weight and activation masks from $(0,61)$ to $(1,204)$ and improves the first loss from about 53.55 to 51.17. See [the two exact points](../calibration/curves/solve-009.json.gz).

## Work and measurements

The [comparison](compare.py) repeats the saved maps in order with the two methods reversed on the second pass, alternating first method across maps within each pass. The first 14 development maps are blocks 0 and 12. Results on this bank were already known. Both methods use the same integer solver per map once per pass, totaling 31,480 logical admissions per method per pass across all 168, with peak reservation 311. The comparison subset uses 31,076. These are logical search counts. Buffers, decoded tables and the retained in-memory query index are separate. The query index on both sides uses $O(n)$ entries and $O(\log(n+1))$ comparisons per ceiling.

The table decodes to the identical restored cells and shifts. The frontier rechecks every decoded witness on those cells. Then each loads fresh from bytes. Loading the table includes solving. Building the frontier includes solving. Both solve paths check witnesses. The retrospective audit compares **all** knots and masks with the saved exact curves and checks every answer, including one tick on either side and an interior ceiling in each gap, against a linear scan. No mismatch in either pass. The saved curves also have an [independent solver replay](../reviews/packet/review.md). [Receipt](saved/pairs.json) · [Table bytes](saved/table.bin) · [Frontier bytes](saved/curve.bin)

| In-memory seconds, both comparison passes | Table | Frontier |
|---|---:|---:|
| Build and encode | 0.079780 | 0.238592 |
| Readback and integrity | 0.060698 | 0.054619 |
| Fresh load and index | 0.300770 | 0.001722 |
| All subsequent lookups | 0.012258 | 0.012188 |
| **Build through replies** | **0.453506** | **0.307120** |
| Additional retrospective audit | 0.001892 | 0.001521 |

Common file-ledger initialization took 0.000223 s once, and input checking, restoration and reference preparation took 0.169822 s on the comparison passes. The optional size test separately took 0.109900 s. Charging that test to the frontier and still building it everywhere brings its comparison total before common preparation and retrospective audit to 0.417021 s. Neither main method used the prediction. With no size test the frontier path was slower in two of 308 build-through-reply calls, both projection 131. All 308 fresh-load-plus-query batches favored the frontier. Once the lists are cached, lookup is the same routine. A process allowed to keep the solution in RAM across requests can simply keep it. The timings cover one local Python 3.11 implementation and exclude saving the receipt and disk reads of the two retained formats. They do not measure end-to-end calibration, inference, or an optimum implementation. Keep them separate from worker clocks.

## A valid input where the storage recommendation reverses

Take $k=896$, $g$ tiles. For $i=0,\ldots,g-1$ place $(7,7/8)2^{i-4}$ in one row of tile $i$, with remaining entries zero. Use 32 copies of $127e_1$ and $127e_2$ for the two tasks respectively. All values are BF16 and both scales per operand are exact binary16 through $g=20$. Weight codes on the active coordinates are $(7,1)$ with either divisor. Activation code 127 is exact or saturated. Write $S$ for the sum of $4^i$ over tiles using /7, $A=\sum 4^i$, $c=32\cdot127^2/256$. After the best private clipping decisions, the losses are
$$
 D_1=c\,49(A-S)/64,\qquad
 D_2=c\min\left\{S/64,\frac{49(A-S)+14400S}{1024^2}\right\}.
$$
Indeed the first task always prefers /127. For the second task the signed errors in units of $127\cdot 2^{i-4}$ with divisors /8 and /7 are $0,1/8$ at /127 and $-7/1024,15/128$ at /128. The four identical blocks minimize independently. Both affine second losses are strictly increasing in $S$. The first strictly decreases. Base four makes every subset distinct, so **all $2^g$ choices are efficient**.

At four tiles the frontier still wins 244 bytes to 320. At five it costs **452 bytes to 389**. The [controls](boundary.txt) check every knot for one through eight tiles, rational neighbors, zero losses and ties, corruptions, and the resource-stop path. With 20 active tiles padded by 56 zero tiles to the actual broad shape, 1,048,576 distinct efficient pairs exceed the one-million cap purely by counting. This is a statement about explicating this list. The coefficient table still answers specified-mask queries, and a structured procedure might answer a particular ceiling much more cheaply.

## Replay

Use the repository root, Python 3.11 and assertions. These commands reconstruct all bytes and non-clock results, then separately tabulate the original clocks.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/serving
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/compare.py"
python3.11 -B "$d/compare.py" --timing | cmp - "$d/totals.txt"
python3.11 -B "$d/boundary.py" | cmp - "$d/boundary.txt"
~~~
