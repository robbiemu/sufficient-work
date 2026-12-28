# Independent review of the finite shared-weight solver

**Verdict.** I support the exact finite BF16 cost computation, the complete deterministic Pareto frontier on completed calls, and the lower frontier in expectation under the two-prescription model. The work guard applies independently to each deterministic call. Enforcing the combined per-projection budget is a driver integration obligation. A finite BF16 example exceeds that allowance despite passing both guards. The timing fields alone cannot establish all the requested separate measurements.

This review covers the specified plan and two source files. I used synthetic inputs only. I did not inspect model data, saved outcomes, a driver, a deployed kernel or end-to-end timings. Nothing here establishes the wider finite-rate problem or a speedup.

## Pinned inputs and replay

The paths are relative to `artifacts/tc-overnight`. Copies of the reviewed files are under `pinned/` for replay across later source revisions.

| Path | SHA-256 |
| --- | --- |
| `plans/shared.md` | `6ad98b56c050bf09ee627ff8c312bd50e068097593f7e560dd89cb8720d16fae` |
| `shared/dyadic.py` | `d1ebe7d8abc37668b60de7e0320b5ca69da596dca60794ed9c29e468ef7ebb9e` |
| `shared/frontier.py` | `037ec0bd2a4ac6289590400a02c5db3639c01ae8eef915f1a6c683edd2b50cd6` |

I used Python 3.11.15, NumPy 2.3.5 and one CPU thread. Run from this review directory with NumPy available. To verify an external copy, replace `pinned` with the path to the corresponding `artifacts/tc-overnight` directory. The check sets thread controls before importing NumPy, verifies the three hashes, uses the built-in seeds 1408 and 98123 and needs no external data.

```sh
shasum -a 256 -c SHA256SUMS
python3.11 -B check.py pinned | diff -u stdout -
```

## Numerical claim

Require nonempty real matrices of genuine finite BF16 values, exactly preserved when converted to binary64. Both activation matrices store one column per **row**. The shared inner dimension satisfies `1 <= d < 2**30`. Use normal IEEE binary64 arithmetic, nearest-even rounding, half subnormals, ordinary dot products whose partial sums use binary64 precision or better, and enabled assertions. The proof assumes that the BLAS implementation forms sums of the stated products. It does not apply to approximate or reduced-precision replacements. `checked` tests values after conversion. For example, the integer `2**60+1` first becomes `2**60` and passes. This matters for an expanded input contract.

* **Rounding.** The prescribed maxima divide by 7, 8 or 127. At zero the scale is 1. At the positive-half endpoints the outward decision interval is unbounded. Elsewhere the midpoint between adjacent half values multiplied by the divisor is an exact dyadic with at most 19 significant bits. The code checks the proposal against both boundaries in the original units, including low-bit parity. Integer-code tests use the exact products of the scale with `2*z ± 1` against twice the entry. Saturation removes the outer test at each code endpoint. A BF16 input has at most eight significant bits. Distinct input and boundary values of comparable magnitude are separated by at least one step on a common grid of at most 20 significant bits, far beyond binary64 division error. Exact ties are dyadic and exactly representable. Grossly oversized quotients only matter through their saturated code.
* **Products.** Each BF16 row is an integer vector times its selected power of two. The smallest nonzero magnitude determines a factor dividing all entries, with exponent at least −133. Even the largest rescaled entry is below 2^261 and retains at most eight significant bits. Splitting by powers of two via truncation and exact subtraction yields signed digits of magnitude below 2^h. For the chosen width h, `d*(2**h-1)**2 < 2**53` bounds every digit dot product and its ordinary partial sums. Similarly the coded dot bound is `d*7*127`. The code converts to Python integers before recombination and multiplying by both integer scales in units of 2^−24.
* **Losses.** The product unit 2^e divides the exact target and decoded result since e is at most −48 and at most the smallest sum of the two row exponents. Squared residuals sum as integers. Aligning tiles by left shifts and dividing by a common gcd preserves both tasks and both prescriptions, with physical unit `gcd * 2**unit`. All-zero costs use gcd 1.

The replay generates BF16 and positive half grids from their fields using integer ticks. It searches the half grid by exact distances and rounds signed codes by integer quotient and remainder. It tests all 32,640 nonnegative finite BF16 maxima per grid, both signs, adjacent values, clipping, every reachable interior half-code boundary by scale, and the first two exterior half-code boundaries where attainable. The three grids have 17, 127 and 0 interior scale ties respectively. Independent scalar integer and Fraction products agree for zero rows, cancellation at extreme exponents, multiple tile sizes, a digit sum of 8,932,604,195,651,584 and seeded widths through 4,864. It also checks the code and curve serializations.

Two diagnostics need care. `saturated` counts inputs beyond the represented range. At 8 with divisor 7 the unbounded rounded code is already 7 while the counter increments. `ties` tests boundaries of the final clipped cell. At 8.5 × 2^−24 with divisor 8 the ratio is 8.5 but the counter is zero. Neither affects the loss.

## Attainment

Write A for first loss, B for second. Tables store (A,B), and returned points store (B,A,mask). A set bit selects clipping for the corresponding contiguous group, starting at the least significant bit. Additivity requires fixed activations, separable squared errors and a single shared encoding. There is no downstream feedback.

1. Within each group, choose the lexicographically least (B,A,bit). The other choice is redundant unless it strictly decreases A and strictly increases B. Every remaining switch has positive cost c in B and positive gain g in A.
2. For each switch, the two possibilities are the old staircase and its translation by (c,−g). Merge in B order, keep the lowest A at equal B and discard every weakly worse A encountered thereafter. A discarded prefix has a replacement at least as good in both coordinates with the same remaining choices. Induction proves all distinct nondominated pairs survive, even unsupported ones. Ties keep a valid mask. The next bit is uniform across prefixes, so toggling it preserves their relative mask order. A predecessor query gives the optimum at any feasible integer or Fraction budget.
3. In expectation, each switch contributes its marginal probability times (c,−g). Every vector of marginals in the unit box is realizable, for example by independent switches. Moving a fixed expected cost from a smaller gain/cost ratio to a larger one strictly improves A until one variable reaches an endpoint. Sorting exact ratios and coalescing equal ratios therefore gives every lower vertex. Linear interpolation between consecutive complete masks attains the whole intervening segment, including ties. The randomization is over single copies used for both products. A realized copy can exceed the budget.
4. Below the minimum B there is no feasible policy. Beyond the last vertex the minimum A is attained. A cap refusal makes no statement about deterministic infeasibility.

The independent oracle enumerates complete masks on original rows, checks pairwise dominance, and minimizes over all feasible singletons and all chords spanning a budget. An optimum under one expected inequality and normalization needs at most two supported masks. All 4,096 three-group tables with binary costs passed 28,510 budget tests. Another 120 seeded tables passed 2,079 budgets. Further cases include coincident costs, reversed decisions, equal slopes, slopes distinguishable only at high precision, invalid masks, and a 65-output test with 32 columns per population and a short last tile.

### Small unsupported point

Take weight rows (8,1) and (16,4), with columns (127,0) and (0,127). Activation scales are 1 and weight scales are (585/512, 1) and (585/256, 2). In units 127²/512² the row pairs are

| Row | Absmax (A,B) | Clipped (A,B) |
| --- | --- | --- |
| 0 | (1,5329) | (262144,0) |
| 1 | (4,85264) | (1048576,0) |

The deterministic points (B,A,mask) are (0,1310720,3), (5329,1048577,2), (85264,262148,1) and (90593,5,0). At B = 85264 the deterministic minimum is 262148. A mixture of mask 2 with probability 1/16 and mask 0 with probability 15/16 attains expected A = 262163/4. Mask 0 exceeds the realized budget. Separate weights could attain (B,A) = (0,5), outside the shared model. Grouping both rows together removes the two individual-switch options.

Removing the third deterministic point leaves the same lower convex hull. A suboptimal predecessor then still passes `verify_choice`. The hull and feasibility probes alone cannot certify completeness. The induction and independent enumeration address this gap.

## Work limits and measurements

With s points before a transition, the two lists require at most 3s entries and the charged expansion is 2s. Equality at either allowance passes. A conservative refusal can occur even when the eventual list would fit. For at most 16 groups, worst-case total expansion is 131,070 and the largest list pair is at most 98,304 entries. These bounds concern the deterministic lists within a call. They exclude other curves, serialized copies, tables, Python object overhead and memory in bytes.

### Combined allowance for the driver

Use 4,864 rows equal to (8,1), replacing zero-based rows 3 through 1009 inclusive and 2922 by (16,2). Repeat each activation column from the example 32 times. Padding every input with zeros preserves scales and costs. After normalization every switch is (cost,gain) = (5329,262143) times a multiplier v of 1 or 4. Stable sorting preserves input order. Each v is at most one plus the sum of its predecessors, so every prefix attains every integer subset sum from zero through its total. All are nondominated. The exact row work is twice the sum of the 4,864 pre-transition sizes, each one plus its prefix total. This equals **50,000,000** with final size 7,889. The check proves the count, runs a 70-row prefix, and runs the full width-64 solver against independent subset sums. The latter adds **65,210** expansions. Each call fits separately. Together they exceed the plan's per-projection limit. A driver must carry forward the remaining allowance, charging even the completed expansions in a refused call. This is a composition requirement. The example makes no claim of an actual run exceeding the allowance.

For a conservative resident bound, reserve space for any other live curves and emitted copies. Count tuple objects and list references separately. A prefix hull can temporarily exceed the final hull length. Three groups with (cost,gain) pairs (165,164), (40,117) and (193,178) produce eight deterministic points. Their first seven yield five hull entries, falling to four on the last point. The hull holds references to existing point tuples. The staircase check also slices the list. With D deterministic outputs, allow up to 2D list entries for these checks plus constant temporary references and other live curves, or stream verification. During expansion D ≤ 2s for the new list, so allowing 4s plus that margin and other curves would cover both stages conservatively.

### Costs and timing boundaries

For m weight rows and N total columns, logical payload is `m*(4*d+16) + N*(8*d+16)` bits per realized copy. Each tile uses its recorded digit GEMMs and two candidate GEMMs. The hashes use byte codes even for INT4. A retained policy or replay table has additional storage. For k conflicts, sorting costs O(k log k) comparisons, deterministic merging takes linear work in charged states, and a query uses logarithmically many exact comparisons plus interpolation if needed. Mask and integer operations depend on bit length. Checking a recovered mask visits every group.

`deterministic_s` combines sorting, merging and pruning. `queried_s` combines available policies over the probes. `checks_s` includes extra work such as formatting when emitted. In `costs`, quantizer checks are inside the corresponding evaluation times, `check_s` includes hashing and normalization, and some table assembly falls outside these fields. Baseline table evaluations in `summarize` have no isolated timer. Separate pruning, direct-baseline and exhaustive comparison timings and aggregate resource compliance need additional evidence from the caller.
