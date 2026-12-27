# What prevents early approval on the saved models?

For the readout plus one key-gradient line per head in every layer, 29 of 32 first-query centered directions passed. On **27 of those 29**, a test with 5% false-assurance risk on each bad completion can save **at most 3.2 full candidate rows in expectation**, including fallback. This holds on those particular recorded arrays under unrestricted missing gradients. It includes 11 of 13 perfect top sets. A test supplied with the missing lengths has a very different problem. There only **11 of 1,856** candidate positions can individually turn a pass into failure. Protecting several missing positions at once needs another test.

This is a [retrospective comparison](../plans/omission.md) using a [pointwise information bound](theorem.md) and the [paired proxy study](../reviews/depth-lines/review.md). A counterfactual changes one gradient in the information model. It does not show that the same trained checkpoint can produce that counterfactual.

## What a probe reveals

Use the [64-row cosine order and centered target](../papers/selection.md#1-the-decision). Fix the actual Pythia model coordinates. Supply an orthogonal projection of every candidate and the full query. Use that projection for the proposed selection $S$. Each probe buys one additional full row. Reselect $F$ on every alternative panel with that panel's **full** scores and evaluate both centered updates in that same panel. A cosine below $4/5$ or undefined is a failure. Each fixed failing panel permits at most $1/20$ probability of authorizing the proxy. Reuse all probes on fallback to 64 full scores. No training or new model runs.

For each observed pass, change one missing vector at a time while preserving the public observations. If changing row $j$ suffices to give a failing panel, the probability of approval while skipping it is at most $1/20$ on the **original** panel. A policy taking that path on the original takes the same path on the failure. Sum over the 64 candidates. When every one qualifies, expected full-row cost is at least 60.8. A blind 5% approval coin followed by full fallback attains that work count. At a cap of 32 probes before approval, approval probability is at most 10%. This argument charges no other operations, so even making the visible part and query free does not avoid the bound.

Three regimes in the table use the **same observations** except for the length promise.

* **Free lengths.** Allow any hidden vectors. The full key with common query denominator omitted can be driven arbitrarily close to either signed length of the hidden query, while the unknown row dominates the two centered sums with opposite signs. Column 'All 64' counts passes where the strict full-cut test (4) proves all rows individually necessary for zero-error approval. This is a sufficient condition. 'Critical' counts individual positions detected by (3), including on the other passes.
* **Fixed lengths.** Additionally reveal every true hidden length and allow every orientation. 'Fixed' counts positions admitting a failure in *some* orientation with this length. Both membership cases are decided with certified signs. An individual safe omission may become unsafe in combination with another.
* **Limited alternatives.** For each position try the two axial directions at $1,2,4,8,16,32,64$ times its hidden length. 'Axial 1' and 'Through 16' count positions where at least one trial up to that multiplier fails. These are lower counts. The multiples above one are witnesses for a model allowing that change, never evidence against a fixed-length rule.

## Same requests, different information

Both checkpoints, 70M and 160M, use the [same 16 panels](../plans/depth-lines.md). Four new tasks from the earlier trial and indices 1 through 3 of each prior transfer corpus. The 32 first queries and their four-query means are two views of the same examples. Compare the readout, [all key lines added](../selection/depth_lines.py) and the [query-selected suffix](../plans/query-policy.md) retaining at least 90% of query energy. Every suffix here was proper. 'Rank' gives Kendall agreement at least .5 among 32. All other counts after 'Pass' concern **only actual direction passes**. Positions count possible one-row changes, not changed training examples.

| Query and proxy | Rank | Pass | All 64 | Critical | Fixed | Axial 1 | Through 16 | Positions |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| First, readout | 3 | 1 | 1 | 64 | 0 | 0 | 64 | 64 |
| First, key lines | 32 | 29 | 27 | 1,760 | 11 | 8 | 1,467 | 1,856 |
| First, suffix | 32 | 28 | 25 | 1,648 | 9 | 7 | 1,180 | 1,792 |
| Mean, readout | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Mean, key lines | 32 | 30 | 23 | 1,585 | 37 | 30 | 1,300 | 1,920 |
| Mean, suffix | 32 | 31 | 20 | 1,456 | 40 | 37 | 1,079 | 1,984 |

For first-query key lines, 25 passes already have a concrete failing axial replacement for **every** row by multiplier 64. Eleven do by 16. Two do by eight. The two passes outside the full-cut condition are `70-bool` and `70-same`, each with 16 critical positions by (3). At `160-same` the proposed set retained 13 winners and the first query had 147 discordances. Holding lengths fixed, changing row 21 or 51 alone suffices to spoil direction, yet neither axial direction at that length works on either row. At `70-quartz2` all 16 winners agreed. Row 62 alone can spoil direction even with its length unchanged.

## Why the fixed-length count is exact

The [one-row reduction](theorem.md#a-finite-test-at-a-fixed-hidden-length) gives one spherical cap per possible membership. Here each visible and hidden Gram is positive definite. Thus each centered visible sum is nonzero. Full equality of the two sets proves the target in that branch. Empty caps are discarded. An axial failure in another branch is already a witness.

For the remaining branches, use the notation $X,Y,Z$ of the reduction. At fixed hidden length $r$ these are affine in the hidden vector $u$. For positive $s$ a lower bound on $10Z-8\sqrt{XY}$ is
$$
                     10Z-4(sX+Y/s).
$$
Its linear part is $2\ell^\top u$, with $\ell=(5d-4sc)x_h+(5c-4d/s)y_h$. Write the appropriate cap as $v^\top u\ge t$ after signing $v$. If $-r\ell/\|\ell\|$ is inside it, this vector minimizes the lower bound. Otherwise take
$$
 u_*=\frac{t v}{\|v\|^2}-
      \sqrt{\frac{r^2-t^2/\|v\|^2}{\|\ell\|^2-(v^\top\ell)^2/\|v\|^2}}
       \left(\ell-\frac{v^\top\ell}{\|v\|^2}v\right).
$$
This follows by taking the extremal perpendicular component at fixed axial projection and minimizing in the axial projection, or by tangency of the objective to the ball. The displayed vector lies on the sphere. With a strict membership boundary use the closure for a lower bound. A strict failure there persists just inside the cap by continuity because the boundary is strictly between the axial endpoints.

The [code](cap.py) uses 64 floating bisections in log scale to propose $s$, following the sign of $Y-s^2 X$ at the support point. It then encloses all operations at this particular dyadic $s$ by integer intervals in units $2^{-144}$ with directed endpoints. If the lower bound is positive, every point passes. Otherwise the actual support point must have $Z<0$ or $25Z^2<16XY$. An undecided sign, endpoint tie or degenerate denominator aborts the check. The exact original ranking uses signed squared keys, with no ties encountered. Across all passing panels the branch codes in [cases.json](cases.json) are `a` for identical sets, `e` for empty, `s` for a certified pass and `f` for a witnessed failure, in excluded then included order. The `same` list identifies the latter positions under fixed length. A zero in `factors` means no axial witness found through 64. [Counts](counts.txt)

## Cost and replay

The queries and proxy rows already require work. With all key lines the input still needs backpropagation through all blocks. With a suffix it needs the full validation backward pass plus the selected candidate depth. Acquiring exact hidden lengths from ordinary full gradients would already spend all 64 rows. The comparisons expose the price of the information required to do better. They give no speed claim for norm acquisition.

Use Python 3.11 and NumPy for the positive-definiteness proposals only. The [split checker](realize.py) and the [prior integer congruence routine](../scales/positive.py) verified [226 blocks](split.txt) by role and depth. This checks existence of an orthogonal realization of the recorded dyadic Grams. The [sweep](sweep.py) reproduces all 192 reference and proxy top sets, discordances, overlaps and direction verdicts, with the continuous cosines checked to $2\cdot10^{-12}$ absolute or relative accuracy. No implementation equivalence for exact real network derivatives is asserted.

One local rerun spent 8.93 seconds on the summary analysis and 7.95 on block positivity with one thread. These times exclude previous measurements. The first sweep wrote an identical result before the extended system timing wrapper failed to read host clock metadata. The simple elapsed-time wrapper below completed.

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/omission
shasum -a 256 -c "$d/inputs.sha256"
cd "$d"
shasum -a 256 -c SHA256SUMS
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
/usr/bin/time -p python3.11 -B sweep.py | cmp - cases.json
python3.11 -B -c 'import json,sweep; sweep.summary(json.load(open("cases.json")))' | cmp - counts.txt
/usr/bin/time -p python3.11 -B realize.py | cmp - split.txt
~~~
