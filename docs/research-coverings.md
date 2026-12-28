# Generate and update research coverings

A covering gives each main question a square. Each colored region shows one result’s estimated reach. Measure distance along a named pole from 0% at the center to 100% at the edge. A solid gold outline and a labeled check mark a resolved main question. A dashed yellow outline marks a result that meets the project's current goal under the conditions shown.

## Choose the poles

1. Read the node, its parent framing, and its settlement criterion. Use the contribution records, manuscripts, and replays to identify the remaining mathematical and measured work. [Research map](../investigation/README.md) · [Research records](../CONTRIBUTING.md#research-records)
2. Give each important condition or regime a short pole label and a sentence defining its endpoint. A pole can represent a precise special case. For example, the exact-real Walsh peak theorem reaches its own edge while the arbitrary Hadamard pole has a separate endpoint.
3. Spread the poles around the square at irregular angles. Angles are in degrees and increase clockwise from the right. Reuse the same directions in later snapshots so movement is easy to see.

## Place the partial results

Edit [coverings.json](../artifacts/research-coverings/coverings.json). The top-level `evidence_revision` gives the first edition's evidence revision. When updating a square, set its own `evidence_revision` to the revision used for that square. For each partial, keep its label, distinct color, brief statement of what was established, and links to the evidence that supports it. The `reach` object maps pole IDs to coarse difficulty estimates from 0 to 100. An omitted pole contributes zero from that partial.

Read the evidence at its stated scope. Include the baseline, tolerance, and input regime when they affect what the result covers. Estimate reach from the difficulty of the work addressed and the obstacles that remain. For example, certifying attention within 44% of modeled dense reads on the pinned 16K panel extends the read-savings pole. The growing-cache pole also calls for charged serving measurements with changing requests and a fixed memory budget.

Counterexamples and negative replays can earn coverage when they resolve a regime or identify a concrete obstruction. Reassess reach when a correction changes the evidence. Give results that cover the same direction overlapping regions and read that shared area once. Use the blank stretches along the named poles to locate the gaps.

The square uses the same radial scale in every direction. For a unit ray with coordinates `(x, y)`, draw a partial with reach `r` at `(r / 100) × (x, y) / max(|x|, |y|)`, in units of half the square’s width. The color boundary interpolates between the reaches at neighboring poles.

## Mark a goal met under stated conditions

For an open square, reserve the optional `milestone` for a result that delivers the original objective under a condition common in the intended workload. Reaching 100% on a narrower spoke is sufficient to color it to the edge. Give it a short `label` naming the node and condition, a list of `results` with UUIDs from the plotted sources, and a `scope` explaining what remains open. Each UUID must identify a record with `kind: result`. Cite supporting reviews in the region’s `sources`. The renderer draws the contributing boundary and legend swatch with dashes. Only an adopted resolution earns a check. Remove the milestone if the goal changes or the main question is resolved.

For [H1](../investigation/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), the [full-table theorem](../records/1bf3c7a8-fc85-4273-9b8c-4fd926918005.md) and [practical test](../artifacts/h1-qwen4/README.md) share the **Full-table scan** region. The dashed outline follows that region alone at its existing reach. The condition $m\ge d$ applies to the known bank. The separate [layer-error test](../artifacts/h1-qwen4/layer-error.md) belongs to H2.

For **C**, the [GF1 result](../records/e9c78104-76f1-4c8d-9702-1e87ac33faa6.md) reaches the **Shared weight** endpoint. It characterizes simultaneous attainment under the joint ternary model with free axes. The [W4A8 result](../records/9afbc65c-b984-40b1-8c1f-63b855b48a90.md) independently reaches **Retained bits** on its fixed bounded bank and **Loss and winner bounds** for the declared quantizer. Constructing that summary still requires both choices. The [W4A8 decisions](../artifacts/pr22-cost/README.md) region separates the new measurements from both results. It reaches **Loss and winner bounds** for certified replies. Its 75% reach on **Total calibration cost** is an editorial estimate. The [initial study](../artifacts/pr22-cost/RESULTS.md) charged construction, fallback and reuse. The same mask screen beat five direct methods on each refresh, but no single screen beat every eligible competitor across all three checkpoints. For priced 7B replies, the exact-first mean advantage through delivery was 16.30 seconds initially and 2.77 seconds in the [test with stronger controls](../artifacts/pr22-cost/wide/RESULTS.md#does-the-stopping-point-matter). The order and process history also changed. A [separate menu](../artifacts/pr22-cost/menu/README.md) asks for a range of choices on those same inputs, without prices. Its interval method led every certified rival on 7B. Other screens were faster on the smaller checkpoints. Returning the exact mask meets [C’s parameter guarantee](tc-criteria.md#total-calibration-cost-under-c). A scoped milestone could cover masks alone. We still lack a condition a caller can check before a new job to predict a saving with setup, fallback and reuse charged.

For **T**, the [T1c2 result](../records/a9af9efb-5253-47e9-9053-dc5706852cfa.md) reaches **Full-row probes** for four decisions on 64 rows. Its count ends at approval or refusal. The [32-row ranking pilot](../artifacts/tc-followup/reports/measurements.md) contributes separately to the speed estimate because the CPU timings include completion after refusal. The [prepared affine result](../records/0dfc1a71-53e4-4366-9a95-97ffe1251bf3.md) reaches the strict cutoff and score-count targets even though direct evaluation won with one-use setup charged.

The new poles keep all previous directions and reach values in place. Interpolation between neighboring poles changes when a pole is added. Compare snapshots along named directions.

For C, H and T, `evidence_revision` is `sha256:` followed by the digest of the concatenated bytes of the distinct `sources[].path` files in lexicographic path order, relative to the repository root. The covering tests verify each digest.

## Mark a resolution

Use the [adopted decisions](../catalog/investigation.json) and [main questions](../investigation/R.md). Give a resolved square one `resolution` object. Set `decision` to the decision UUID, `results` to the result UUIDs behind the answer and `scope` to a short statement of what the decision settles. Each result must appear in the `sources` of one plotted region. Remove the object if the question reopens or needs fresh review. A resolved subquestion or a pole at 100% earns no check of its own.

The renderer traces the full outer boundary of the contributing regions and marks their legend swatches. Where two regions cross, it switches at the intersection. Taking the larger reach on each ray after interpolation preserves gaps between the regions. Leave the reach estimates unchanged when recording a decision.

For example, [K’s decision](../records/04fcad04-44b9-4fc5-b286-ea1ddb577b51.md) uses the [integer result](../records/904c501e-4f4b-45d0-b388-73bcb722b718.md) and [Lean proof](../records/827a1f78-f193-471f-9bdd-c8ed279f474d.md). Both appear in **FP32 from halfspaces**, at 98% on the output pole. **Rolling value refinement** extends to 99% on that pole independently. The gold outline follows the halfspace result alone. K has a sufficient read budget. The minimum cost and a serving-time advantage remain open.

## Read breadth and choose a milestone

The edge of each pole is relative to that pole’s target. A square with more ink shows broader coverage across its chosen targets. To choose a milestone, identify a specific claim under the parent criterion and estimate what it will take to finish and verify it. For example, [H](../investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md) reaches 100% on the Walsh peak pole. For arbitrary supplied Hadamards, the time target remains open when the bank is much smaller than its width.

## Regenerate the README figure

After updating the [research map](../CONTRIBUTING.md#contribute-with-a-pull-request), run from the repository root with Python 3. The renderer and tests use the standard library.

```sh
python3 scripts/render_research_coverings.py
python3 scripts/render_research_coverings.py --check
python3 -B scripts/test_research_coverings.py
```

Open the [generated SVG](../artifacts/research-coverings/research-coverings.svg) and check that each pole label and legend entry is readable, that the colored regions reach the intended spokes, and that the cited records still support the stated scope. Check each gold outline against the decision and its contributing results. Include the JSON and regenerated SVG in the same change. For an interactive chat version, use the same data and let the legend highlight each partial and show its evidence note and links.
