# Independent check of the variable dyadic frontier

**Reproduced.** On SmolLM3 PG-19 nominal 64K, layer 17, group 0, offset 127, even free metadata leaves at least **14,734 additional native K rows**. With 65 initial K and 651 V rows this is 3,955,200 B. The historical split pays 3,808,384 B on its own grid, 146,816 B less. Both exclude the same 128 B norm line. This tests the [five-check grant](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/review/grants/review.md) at its earned stops. The p95 and ordinary missed-mass questions remain open.

I checked first-review receipt `e348d6a30af497b02ca9612104510bc8d6a13a9062a2bdb3e7383d511fe92a63` and reproduced its bytes. The [independent program](frontier.py) imports no reader or prior checker. It decodes BF16 fields, encloses logs with 96-bit fixed-point arithmetic and the positive atanh series, recovers 11 pairs of hit and heavy masks, and checks both V unions. It accepts the archived RMS checks to identify stops `[1,3,1,2]`. The first review separately tests the guard and FP32 words.

## Why the floor holds

Use one disjoint cover across the four earned cuts, with aligned dyadic widths 4 through 256. Each node uses one layout, contiguous or rotary pairs, and buys a nonempty set of distinct local, nonretained prototype IDs shared by all four groups. Every prototype or raw proposal costs 256 B once per address. The frozen prototype consumer adds four separate group maxima and Euclidean radius terms. Its outward rounding can only enlarge the necessary proposal set.

Projecting onto any nonzero direction's unit vector lower-bounds distance from the other rows' hull. For $c$ smaller than the node's eligible row count, the $(c+1)$-st largest leave-one-out bound in each group is at most its radius. At least one of these $c+1$ rows is omitted. Selecting all eligible IDs already pays for the node. The sink copy cannot be proposed. Duplicating row one in its place preserves support. A duplicate competitor can only lower separation in any fixed direction, and an extra candidate cannot raise the $c$-th smallest bound at fixed radii. For every chosen ID each group cap dominates both its true support and that ID's dot plus the lower radius term. Summing these maxima and taking the $c$-th smallest result over IDs lower-bounds the cap, separately per head. Billing the larger of $c$ and the forced count grants all possible overlap.

I used integer square roots and collapsed the head comparisons to one mark cutoff per node. All three node-cost digests match. I checked a prefix potential $D$ against [32,321 intervals per layout option](receipt.json). Every eligible $[a,b)$ satisfies $D(b)-D(a)\leq\mathrm{cost}(a,b)$. Summing over any cover proves the floor. A cover attains equality for the relaxed costs. The rotary width-32 grant separately gives 14,734 proposals. The variable-width result uses all seven widths in its minimizing cover.

## Boundary

Common IDs matter. Take eight cube vertices $12(a,b,c)$ with binary coordinates. Swap the first two coordinates in group two and query along the first axis in both groups. The two other groups contribute zero. Selecting each group's left face separately costs six distinct IDs. Each radius is 12 and the total raw cap is 24. Only two rows lie on both faces, so a positive separation bound would incorrectly put the sixth order statistic above 24 if the union were treated as common IDs. The executable checks this example. The exclusion also leaves open multi-stage ancestor filtering, cheaper proposal refinements, joint supports and different earned grids.

## Reproduction

Use the repository root at `43ba6a4221b72b403f44703509f686729da84f02`, assertion-enabled Python 3.12.10 and NumPy 2.5.5. Set `Y` to that interpreter, `FIRST` and `HERE` to the two review directories, `SUBJECT` to the pinned dyadic reader, `RAW` to the authenticated SmolLM3 root and `TAPE` to the archived Darwin tape. Spark's local clock disagrees at 8,958 addresses. Use fresh scratch `OUT`.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy timeout -k 5 150 "$Y" -B "$FIRST/check.py" --variable --subject "$SUBJECT" \
  --raw "$RAW" --tape "$TAPE" --out "$OUT/regenerated.json"
rtk proxy timeout -k 5 10 cmp "$OUT/regenerated.json" "$FIRST/receipt.json"
rtk proxy timeout -k 5 160 "$Y" -B "$HERE/frontier.py" --receipt "$FIRST/receipt.json" \
  --subject "$SUBJECT" --archive "$RAW/pg19-65536/layer_17.npz" --tape "$TAPE" > "$OUT/receipt.json"
rtk proxy timeout -k 5 10 cmp "$OUT/receipt.json" "$HERE/receipt.json"
~~~
