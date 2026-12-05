# Absolute-bit split keys

The [reader](compact.py) extends the [shared packing floor follow-up](../../../records/01c69cc2-2f07-4024-b069-c7d04c00fd0b.md). It stores the exact sum of deferred key bits within each page, so the true key centroid is known initially. Exact per-row score deviations and the gain in page mass remain hidden. The centered exponential bound uses intervals for the deviations and exploits their zero sum. The receiver recomputes the exact scores from a visible high-score tape and the projected low residual after opening a page.

For an exponent offset $j$ in its seven-value channel window, defer the mantissa places in the intersection of the word's physical bit positions and the channel's allocated interval. The concrete allocation averages three bits per channel, starts at absolute place five, and allows up to five bits per channel. Subtract the signed midpoint of the omitted digits. Then all low parts are integer multiples of the same channel scale, independent of the sign and exponent of the original word. A 32-row page needs at most 128 bytes for the exact low sums. The [codec](absolute.py) checks bitwise round trips for the original BF16 words.

The value page center and an upper radius $\rho$ enclose every row. A conditional mean at any scores lies in the same ball, reducing the normalized distortion coefficient to $a\min(1,\rho/(2V_{\rm hi}))$ with representative mass upper endpoint $a$. A 12-bit tape bins nonnegative distances below each head's page high-score maximum. Bin widths double over successive two-unit intervals, and the last bin includes all distances of at least 24. The implementation checks decoded intervals against the original score enclosures before using them.

The compact reader with observed-gain halfway refresh used 97.629% and 95.512% of independently losslessly packed K plus raw BF16 V at p95 on 96 generated groups and 32 reused teacher-forced groups. Every group beat that dense layout. The refresh saved 0.232 and 0.215 percentage points on average over the plain fixed order. Predicting gains from initial margins reproduced every observed policy byte count on the reused 32 groups. Results assume resident running totals. Spilling totals each batch raised p95 to 103.628% and 118.878%. The [two-byte distortion encoding](plane2.py) gives a sensitivity with p95 of 97.391% and 95.277% and exactly the same chosen pages and outputs.

The ledger includes record directories, sidecars, temporary tape and rankings, exact reads, and a separately priced full-page seal. All 7,168 issued certificates passed with maximum 0.048006. Six separate cases compare the BF16 returns to independently directed dense references. The dense comparison here compresses keys. It stores original BF16 values.

## Reproduction

Run from the checkout root with the inputs described in the [panel guide](../README.md). The saved `full` and `held` receipts are the generated panel and the first teacher-forced panel.

```sh
evidence=artifacts/rekv-solve/absolute
PYTHONPATH=scripts python3 -B "$evidence/compact.py" --fresh "$fresh" --audit --codec > generated.jsonl
PYTHONPATH=scripts python3 -B "$evidence/compact.py" --heldout "$first" --audit --codec > heldout.jsonl
PYTHONPATH=scripts python3 -B "$evidence/plane2.py" --heldout "$first" > distortion-plane.jsonl
python3 -B "$evidence/comparison.py" heldout.jsonl --plane2 distortion-plane.jsonl
```


## Observed-vector stopping

The [centered reader](centered.py) uses the opened numerator and mass to bound the current mixed output's distance from a static anchor. Let $Z,Y$ be exact mixed mass and output, $a$ the closed page centroid mass, $g$ its hidden exact mass gain, $c$ its centroid and $\nu$ its exact weighted value. The exact dense residual is

$$
(Z+\textstyle\sum g)(Y_*-Y)=\sum \bigl(a(\nu-c)+g(\nu-Y)\bigr).
$$

Bound each of the two differences by an enclosing value radius and a common bound on $\lVert Y-u\rVert$. With the same fixed order, the observed-vector stopping rule saved 4.403 percentage points of exact-key packed dense traffic on the second layer-0 panel. Observed reordering saved no mean bytes against the frozen global forecast with raw V. With both operands independently packed, the observed mean was 5,683,047 bytes and the frozen global mean was 5,683,039. [Second-panel comparison](extended-second-summary.jsonl.gz)

The [BF16 twins](twins_actual.py) have identical keys, true masses and page summaries and reveal different value associations. The two hidden cases need eight pages each under observed reordering. Any shared initial-only order needs eight pages in one case and at least fifteen in the other to reach the actual 5% error requirement for the centroid-based mixed return. [Exact twin receipt](twins_actual.json)

## Signed midpoint mass

The [midpoint reader](midpoint.py) bounds the hidden mass from both sides. If $\mu$ is the mean logit in a page, the difference between true mass and centroid mass uses $e^\mu \sum_i (e^{s_i-\mu}-1-(s_i-\mu))$. The score intervals enclose each nonnegative term. Intersect this interval with the sum of the per-row exponential intervals. Use the represented midpoint $p$ as proxy mass, and let $\delta$ bound its deviation from the true $z$.

For a stored center $c'$ and true weighted residual $\xi=\sum_i w_i(v_i-c')$, the closed page contributes $(z-p)(c'-Y)+\xi$ to the exact numerator residual about the mixed output $Y$. The guard bounds the first term using $\delta$ and the distance to $Y$. It bounds $\xi$ with the smaller of the value-radius and centered weight-spread bounds. A spectral cap for the value residual matrix uses a Cholesky factor as a proposal. Verifying $G=\lambda I-LL^T+E$ with an outward entrywise residual gives $\lambda_{\max}(G)\le\lambda+32\max|E_{ij}|$ in a 32-row page. This check allows for the Gram and factor-product errors. Multiplication by the centered weight norm and a separate center rounding term then enclose the value association. The directed certificate also accounts for the represented BF16 return.

The midpoint reader used 87.006% of fully losslessly packed dense bytes at p95 on the 96 deeper groups. The per-workload p95 was 88.960% for PG-19 and 79.205% for RULER. It saved 9.957 percentage points on average against the previously frozen centered reader with feedback. A global fixed forecast matched its p95 and used 1,243 fewer mean bytes per group. Charging checkpoint spills raised p95 to 109.019%. All 5,760 policy cases reproduced using saved integer price witnesses. The spectral calculation adds a 32-by-32 factorization when sealing each page. Query ledgers price reading the compressed summaries and the tape. Append and seal costs are recorded separately. [Matched deeper results](midpoint-deep-summary.jsonl.gz)

```sh
evidence=artifacts/rekv-solve/absolute
PYTHONPATH=scripts python3 -B "$evidence/extension.py" --artifacts artifacts --second "$second" --audit --codec
PYTHONPATH=scripts python3 -B "$evidence/twins_actual.py"
PYTHONPATH=scripts python3 -B "$evidence/drift.py" --artifacts artifacts --deep "$deep" --audit --codec
```

The CPU replay raises on unsupported arithmetic or layout. A checked completion implementation would charge its own traffic.

### Independent eight-prompt replay

The expanded panel gave p95 84.81% of fully packed dense, compared with 92.45% for the earlier centered guard. The midpoint reader won all 128 comparisons against the centered reader. The frozen global forecast for the midpoint guard used 7,452 fewer mean bytes and stopped at the same or an earlier checkpoint in every group. The midpoint p95 with full totals spilled each checkpoint was 90.11%. These figures account for query traffic. Construction and seal timing are separate. [Expanded results](expanded/summary.json.gz)

The following replay verifies all 6,272 saved cases with integer price witnesses and checks the byte ledger independently from the raw exponent and mask data.

```sh
evidence=artifacts/rekv-solve/absolute/expanded
PYTHONPATH=scripts python3 -B "$evidence/frozen.py" --input "$expanded" --witness "$evidence/expanded.jsonl.gz"
python3 -B "$evidence/traffic.py" --input "$expanded" "$evidence/expanded.jsonl.gz"
```

## Separate key and value refinements

Probing exact keys before packed values removes a page's mass uncertainty and replaces its association cap with one using the observed score weights. On the reused 128-group panel, this saved 0.034 percentage points of packed dense traffic against full KV with the same four-page stopping interval. The observed ordering saved one byte per group against its frozen high-score forecast. A forecast reconstructed from the public low sums saved 685 bytes per group over observations. Key rereads and weight spills erased the small benefit against full KV. [Probe comparison](probes/expanded-summary.json)

Deferring separate low planes in both K and V allows exact V-only refinement in 2,029 bytes per full page with a retained weight tape. The two high streams already cost at least $B_{\mathrm{dense}}-3{,}072P$ under the same escape windows and three deferred bits per channel on average. Each 32-row stream can discard at most $128\cdot32\cdot3/8=1{,}536$ bytes before alignment, and each aligned record can shrink by at most the same amount. It averages 74.05% of dense on the 12 development groups, above the earlier midpoint reader's 63.68% mean. Directed replays of two layouts found identical aggregate bytes for observed and forecast order in all 24 comparisons. [Two-plane replay](probes/report.json)
