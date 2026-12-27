# Nine deterministic error curves on the archived W4A8 tables

**All nine fresh runs completed.** Seven projection curves supply 784,791 deterministic points. Two independent ways of merging the 96 bank menus agree on all 29,974 separate and 29,650 fused points, including the encoding choices. Over all budgets feasible for both, the extra first error from fusion has minimum **20.9644593591** and maximum **178.7663472983**, rounded. The [exact fractions](receipts/penalty.json) describe attained values.

This [post-hoc experiment](../plans/frontiers.md) tests the orders and heap proposed in [the PR #22 review attributed to ChatGPT 6.3 Pro](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428). The costs, menus and earlier certificates are frozen at `8e0069e1566e73d77940a5c363b619a09b0ceaa7`. The [row census](../../tc-overnight/reports/shared.md) and [global study](../../tc-overnight/reports/fusion.md) stopped seven and two searches respectively. The later [row midpoint proofs](../../tc-overnight/reports/midpoint.md) and [global point proofs](../../tc-overnight/reports/fusion.md#an-exact-hard-point-between-exposed-vertices) answer particular budgets. All four historical accounts stand separately.

## Results by projection

Each link opens this run's deterministic receipt. The counts match the review's reported switches, point counts, pair counts and reservations. The hashes and timings here come from the new run. All 42 earlier requests agree, including the seven midpoint masks. The seven hulls reproduce all 4,645 expected vertices with their masks. Together with the original 161 completions this covers the entire registered projection census across the two experiments.

| Projection | Switches | Points | Fresh pairs including tiles | Peak reserved slots | Original census pairs | Earlier midpoint charge |
|---|---:|---:|---:|---:|---:|---:|
| [123](receipts/row-123.json) | 607 | 87,445 | 23,814,434 | 255,819 | 49,931,730 | 7,788 |
| [138](receipts/row-138.json) | 595 | 82,987 | 20,884,070 | 222,972 | 49,837,708 | 3,212 |
| [144](receipts/row-144.json) | 594 | 92,331 | 22,702,854 | 265,627 | 49,982,548 | 4,756 |
| [151](receipts/row-151.json) | 628 | 103,782 | 26,116,258 | 306,789 | 49,956,982 | 1,564 |
| [158](receipts/row-158.json) | 630 | 102,705 | 25,440,492 | 280,525 | 49,850,744 | 7,748 |
| [165](receipts/row-165.json) | 798 | 156,055 | 46,403,180 | 446,565 | 49,925,900 | 5,700 |
| [166](receipts/row-166.json) | 786 | 159,486 | 43,349,708 | 375,225 | 49,949,618 | 6,276 |

The fresh runs charged 208,710,996 pairs, including 186 for repeated tile solves. The 50 million pair and one million slot limits apply per projection. Even excluding those 186 pairs and the earlier midpoint charges, adding fresh row merges to the original census exceeds 50 million on **each** of the seven. The original stopped runs remain stopped. The reservation for a row merge from $n$ points is $3n$ plus the saved tile output, room for the expected frontier and 128 metadata slots as in the [original measurement](../../tc-overnight/shared/measurement.py).

**A consequence for reading the old table.** All seven midpoint plateaus extend strictly past the original certificates' exclusive right ends. At index 165 the exact midpoint is about 1121.511724565. The [tree](../../tc-overnight/shared/midpoints/midpoint-165.json) certified the optimum only up to about 1121.511724615, short of the printed 1121.511725. The [next deterministic change](receipts/row-165.json) is about 1121.511881373. The printed request therefore has the same optimum. This also happens at 158. The [receipt check](test_run.py) compares exact fractions and finds the other five rounded requests inside the old intervals. Can a small price tree be extended to certify the next change directly, without constructing the entire curve?

## Global penalty and work

| Policy | Points | Large first pairs | Large first reserved slots | Heap pairs | Heap peak entries | Original stopped pairs |
|---|---:|---:|---:|---:|---:|---:|
| [Separate](receipts/separate.json) | 29,974 | 4,572,719 | 189,227 | 10,256,109 | 55,988 | 2,354,807 |
| [Fused](receipts/fused.json) | 29,650 | 4,567,507 | 203,005 | 10,913,041 | 55,324 | 2,648,508 |

Both solvers reproduced the reported point and pair counts. The heap run matches the first 90 historical stages per policy. For $n$ current points and $m$ menu choices the original reservation was $n+2nm$. The next historical reservations were 1,070,680 and 1,371,755. Continuing that order with full materialization would need peak reservations of 6,788,871 and 6,495,269. The heap column counts live entries in the old list, heap and growing output. Including the completed reference for comparison raises those peaks to 85,962 and 84,974. Fixed menus, scalar variables, allocator overhead and verification scratch are separate from logical list counts.

Separate becomes feasible near 102594.338454 and fused near 102620.553495. Below the second floor there is no common-domain penalty. Each hull has 222 vertices. On the common domain the [sweep](receipts/penalty.json) visited **52,565** left-closed cells. The maximum occurs on a cell from about 102620.556948888 to 102620.557023384, exclusive at the right. The minimum is attained on the constant tail starting near 102837.691078460. The exact midpoint difference is $5288067579325553863235897/151115727451828646838272$, about 34.993495836, matching the previous point proof. The extremal values lie within the [earlier enclosure](../../tc-overnight/reports/fusion.md#what-holds-globally-at-every-budget). Use the receipt fractions for boundary queries. The sharper maximum here concerns deterministic delivery only.

### Measured costs

The [worker log](timing.jsonl) gives a single serial Python 3.12.3 run. Logged setup took 0.082 s and the ten case intervals totaled 49.576 s. Peak process RSS was 230,660 KiB. The ten deterministic receipts occupy 9,650 bytes. These intervals exclude wrapper startup, acquisition and the archived work.

| Phase | Elapsed seconds | Included components in seconds |
|---|---:|---|
| Seven projections | 40.081 | 0.034 reading, 0.009 tiles, 0.051 row preparation and mean, 36.296 merges, 3.195 checks and mask replay, 0.487 proofs and probes |
| Two global policies | 9.269 | 0.006 setup and mean, 1.858 large first, 6.599 heap, 0.776 checks and proofs |
| Penalty | 0.225 | Cache verification and interval sweep |

Across those intervals, midpoint response construction took another 0.005 s and saving with readback took 0.029 s, both included in the totals. Algorithm and order changed together in the bank comparison. The clocks do not isolate a heap speed effect, assess model inference, or measure acquisition costs.

## What the computation checks

Use one stored W4 recipe per output row in each individual projection study. The global policies instead use a W4 recipe per 64-output tile and private A8 activation menus. Separate permits each projection its own activation pair. Fused gives all consumers of the same bank one common pair. Every weight choice is shared by the two products.

At a hard budget $B$, minimize first squared error subject to second squared error at most $B$. Each point stores (second error, first error, witness) in integer ticks. Sort lexicographically and retain strict improvements in the first error. A discarded pair has a replacement with both costs no larger and exactly the same possible suffixes. Equal pairs retain the least integer witness. Since later bits occupy disjoint positions, attaching the same suffix preserves that tie-break. This establishes the recurrence for independent choices. Activation compatibility has already been enforced *within* each bank in the [published menus](../../tc-overnight/shared/fused/stack.json).

* **Single projections.** Use the [original reduction and two-stream merge](../../tc-overnight/shared/frontier.py). Start each row at its second minimum, then first minimum, then smaller bit. Retain a switch only when paying $c>0$ second ticks saves $v>0$ first ticks. Process in decreasing $c+v$, stable in original row order. For expected loss, decreasing $v/c$ remains the correct order because a price $p$ on second error gives net gain $v-pc$. Group equal slopes. Compare the full lower hull including masks. Reprice the first mask from raw costs and reprice each subsequent mask by scanning every bit changed since its predecessor. Check one tick below feasibility, both endpoints, the midpoint and the two uniform recipe budgets. Recheck the original midpoint tree and its interval.
* **Sum across 96 banks.** Preserve the original [bank tag offsets](../../tc-overnight/shared/fusion.py). Materialize each product largest menu first, with ties by original bank index. Independently process the smallest menus first, the historical order. Each local choice gives one lexicographically sorted translated copy of the preceding frontier. A heap holds one head per nonempty copy. Advance only the copy just popped. Thus equal second costs arrive cheapest first, including the tag tie-break. Check equality point by point across implementations, decode every retained tag against all 96 menus, and compare each tagged lower hull with both the summed expected curve and its archived digest. Check the original price partitions, midpoint witnesses and ranges of validity. This reuses the bank tables and does not regenerate weights, activations or rank checks.
* **Fusion penalty.** Subtract the separate optimum from the fused optimum. Begin at the larger feasibility floor. At each left endpoint take the last affordable point of each curve, then advance to the earlier next change of either curve. Both values are constant up to that change, which belongs to the next interval. Include the last interval through infinity. The receipt gives the earliest attaining cell for tied extrema. This is a sum of isolated squared projection errors. It does not model propagation through later layers.

## An order that costs more

Consider rows with (cost, gain) equal to $(6,5),(4,4),(2,4)$, starting from (second, first) equal to $(0,13)$. The sum order takes the first two rows first, leaving four partial points. The slope order takes the last two first, leaving only three because paying 2 already saves 4. The respective expansion counts are $2+4+8=14$ and $2+4+6=12$. An allowance of 12 would stop the proposed order. Both complete runs give

$$
(0,13),\ (2,9),\ (6,5),\ (8,4),\ (12,0).
$$

At budget 8, switching rows one and three attains 4. A mixture between the points at 6 and 12 gives expected first error $10/3$, but one draw exceeds the hard budget. This is why checking the expected envelope alone would miss a deterministic answer.

The [small controls](test_run.py) also test $(3k,2k+1),(2k,2k),(k,2k)$ for $k=2,3,17$. For banks of sizes 4 and 2, large first needs $4+8$ candidate pairs and small first needs $2+8$. Neither rule minimizes work in general. Taking $c_i=v_i=2^i$ gives all $2^m$ subsets as distinct efficient points in any order.

## Replay and query

Run from this directory with Python 3.11 or newer, the standard library and assertions enabled. The local tests use synthetic controls and compact archived evidence. They check the recorded receipts without reconstructing large curves.

```sh
python3.11 -B test_run.py -v
```

Use a measurement host for the full replay or a query. The [input manifest](inputs.txt) gives repository-relative paths. The [driver](run.py) pins the previous checksum manifest and checks source modules and input files against it. A query reconstructs one whole curve and checks its receipt before answering. It needs no network or model. A rational or decimal argument denotes physical second squared error. `middle` uses the projection's own efficient endpoints for a row case and the **separate** endpoints for either global policy.

```sh
python3.11 -B run.py solve fresh
for f in receipts/*.json; do cmp "$f" "fresh/${f##*/}" || exit 1; done
python3.11 -B run.py query row-158 middle
python3.11 -B run.py query separate 102621
python3.11 -B run.py query fused 102621
```

The returned `second` and `before` are the inclusive and exclusive ends of the optimal plateau. A null upper end means unbounded. For a row, bit zero of `mask_hex` is the first output row and a set bit selects the clipped recipe. A global answer gives 168 triples of projection index, two activation bits and a hexadecimal weight tile mask. For budgets below the minimum, the query reports infeasibility. An interrupted or resource-limited search leaves the answer unknown.

For a full replay choose a new directory. Each receipt contains the driver and snapshot digests and a checksum of its canonical JSON body. The curve digest uses the [original serialization](../../tc-overnight/shared/frontier.py), including every mask or tag. The sweep hashes compact JSON lines of integer left endpoint, exclusive right endpoint or null, penalty and both tags in separate then fused order. Files are linked into place exclusively after writing. Rerun on the same directory after an interruption to validate and skip complete receipts. Keep both temporary global `.cache` files until the sweep finishes. An interrupted case starts over and its earlier time still counts. The [worker policy](../plans/worker.md) governs the measured run.
