# Generate and update research coverings

A covering gives each research question a square. The center represents 0% and every named pole reaches 100% at the edge. Distance along a pole is an estimate of the share of difficulty already addressed. Each colored region shows the reach of one partial result across the poles it informs.

## Choose the poles

1. Read the node, its parent framing, and its settlement criterion. Use the contribution records, manuscripts, and replays to identify the remaining mathematical and measured work. [Research map](../investigation/README.md) · [Research records](../CONTRIBUTING.md#research-records)
2. Give each important condition or regime a short pole label and a sentence defining its endpoint. A pole can represent a precise special case. For example, the exact-real Walsh peak theorem reaches its own edge while the arbitrary Hadamard pole has a separate endpoint.
3. Spread the poles around the square at irregular angles. Angles are in degrees and increase clockwise from the right. Reuse the same directions in later snapshots so movement is easy to see.

## Place the partial results

Edit [coverings.json](../artifacts/research-coverings/coverings.json). The top-level `evidence_revision` gives the first edition's evidence revision. When updating a square, set its own `evidence_revision` to the revision used for that square. For each partial, keep its label, distinct color, brief statement of what was established, and links to the evidence that supports it. The `reach` object maps pole IDs to coarse difficulty estimates from 0 to 100. An omitted pole contributes zero from that partial.

Read the evidence at its stated scope. Include the baseline, tolerance, and input regime when they affect what the result covers. Estimate reach from the difficulty of the work addressed and the obstacles that remain. For example, certifying attention within 44% of modeled dense reads on the pinned 16K panel extends the read-savings pole. The growing-cache pole also calls for charged serving measurements with changing requests and a fixed memory budget.

Counterexamples and negative replays can earn coverage when they resolve a regime or identify a concrete obstruction. Reassess reach when a correction changes the evidence. Give results that cover the same direction overlapping regions and read that shared area once. Use the blank stretches along the named poles to locate the gaps.

The square uses the same radial scale in every direction. For a unit ray with coordinates `(x, y)`, draw a partial with reach `r` at `(r / 100) × (x, y) / max(|x|, |y|)`, in units of half the square’s width. The color boundary interpolates between the reaches at neighboring poles.

## Read breadth and choose a milestone

The edge of each pole is relative to that pole’s target. A square with more ink shows broader coverage across its chosen targets. To choose a milestone, identify a specific claim under the parent criterion and estimate what it will take to finish and verify it. For example, T has results across cutoff decisions, numerical checks, and full-gradient ranking. K’s 16K replay gives a shorter route to a scoped read-budget answer because it already pairs a fixed byte budget with a per-head certificate on pinned traces. [T research question](../investigation/b5b93d2d-6e5b-4679-92be-417d295592cf.md) · [K packed-read replay](https://github.com/robbiemu/sufficient-work/blob/b8cfa9896a969b7dba3adb365ce7827de0de1aee/records/7697b28c-157f-4341-beeb-c184a265bbe7.md)

## Regenerate the README figure

Run from the repository root with Python 3. The renderer uses the standard library.

```sh
python3 scripts/render_research_coverings.py
python3 scripts/render_research_coverings.py --check
```

Open the [generated SVG](../artifacts/research-coverings/research-coverings.svg) and check that each pole label and legend entry is readable, that the colored regions reach the intended spokes, and that the cited records still support the stated scope. Include the JSON and regenerated SVG in the same change. The README embeds the SVG at the top of Open Questions. For an interactive chat version, use the same data and let the legend highlight each partial and show its evidence note and links.
