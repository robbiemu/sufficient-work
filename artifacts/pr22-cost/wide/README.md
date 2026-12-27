# Does a stronger exact product change the 7B result?

[Protocol](width-test.md) · [Results](RESULTS.md) · [Arithmetic](arithmetic.md) · [Lean](lean/README.md) · [Parent study](../README.md)

The original comparison favored the service that computed the first loss exactly and bounded the second. On Qwen2.5-7B it saved a mean 16.30 seconds on the new population against eager direct at request 64. One kind of layer accounted for 18.34 seconds. On the six other projection families combined, direct was faster. That concentration gave us a specific baseline to challenge.

**The price advantage was smaller in the second run.** The new check avoided 80 of 88 slow chunks per order in eager direct. The exact-first saving against that method at request 64 was **2.77 s through delivery**, down from 16.30 s at the same stopping point in the first test. Including release in the second test gave a difference of **2.27 s**, or 0.22% of the mean direct cost. The original test did not measure release at 64. Method orders and process history also changed. The two runs cannot isolate the timing effect of the new arithmetic.

The two width rules led their respective comparisons when we included disposal. They serve different clients.

| Client | Rule through width 8,192 | Rule above 8,192 | Mean cold seconds | Margin in seconds |
| --- | --- | --- | ---: | ---: |
| Mask and exact first loss | Eager direct | Tile screen then exact price | 1,019.9977 | +0.0275 to +2.0202 |
| Mask alone | Global screen | Tile screen | 998.9109 | +1.2583 to +2.3848 |

The margin is the fastest other eligible method's bill minus the full bill for the indicated rule, in each of four orders. The rival gets polling and reply encoding free. Every entry includes disposal. Before disposal at 64, the price rule lost in order four by 0.3500 s. It won after disposal by just 0.0275 s in that order. The deeper discount, which also waives parts of the rival's search and setup, erased that win. The mask rule stayed ahead with that discount. It beat all eligible rivals with the ordinary discount on only three of the 26 layers individually. Whole-model totals can favor a consistent rule even when the fastest per-layer alternative changes. [Matched stopping points](RESULTS.md#does-the-stopping-point-matter)

All 559,104 certified replies agreed with the original exact service. These repeats of the same refreshed inputs expose a weakness in the initial baseline. They do not establish a lower-cost priced solver across tasks.

## Why a wide dot product can be cheap

The initial direct product used an exact split into two smaller digits and checked a worst-case coordinate bound. On some wide activation vectors, a few large entries made the test fail. Those chunks went through a much slower exact routine. The same test applied to direct and to any screen that needed exact cells.

Write both inputs in two signed digits times powers of two. The weight digits have magnitude at most $2^{19}-1$. For an activation digit vector $V$, test

$$ (2^{19}-1)\sum_i |V_i| < 2^{53}. $$

When both digit vectors pass, the four integer products and all partial sums fit the exact integer range of binary64. This condition can pass even when bounding every coordinate by the largest one fails. To illustrate, a length-18,944 digit vector whose only nonzero value is $2^{25}$ easily passes. Repeating that value in every coordinate fails. A failed check says to use the slower route. It does not predict rounding error in an individual dot. The [borderline example](arithmetic.md) changes one digit by one unit of total mass.

The [proof](lean/README.md) checks the split and reconstruction under the stated operation assumptions. The [test with signed outputs](test_signs.py) and [five common examples](test_shared.py) exercise both exact routes with an independent integer oracle. A zero decoded product can hide a sign mistake in a squared residual. The nonzero examples catch it.

## What changed between the comparisons?

All methods got the same additional digit test. The [two width rules](wide_rules.py) use the input width alone to select a method. They reflect the earlier observation that each down projection has its own activation bank. Every projection pays for dispatch. The new comparison also bills disposal of each service and the final shared activation caches at request 64. Earlier prefixes end at delivery. There is no second sequence of boundary probes here. [What the clocks include](arithmetic.md#measurement-boundary)

The 26 layers, 182 refreshed projections, previous minimum, ceiling schedule, activation capture and exact reference all stayed fixed. The two new rules changed the number of methods and their order. We compare complete methods within each run. Subtracting the two runs from each other would conflate the arithmetic effect with the timing environment.

## Check the evidence

After the [primary replay](../REPRODUCE.md), run from the repository root

~~~sh
A=artifacts/pr22-cost/wide
python3.11 -SB "$A/replay_width.py"
python3.11 -SB "$A/report_width.py" | cmp "$A/RESULTS.md" -
python3.11 -SB "$A/lean/verify.py"
~~~

The [receipt verifier](replay_width.py) compares the selected cells, loss bounds, tied answers, exact fallback, cutoff rules and recorded work with the original evidence. The [full offline test](../verify.sh) also checks portable native products and the recovery journal. These checks do not load a model or repeat a timing.
