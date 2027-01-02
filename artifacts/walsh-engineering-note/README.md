# A Bridge from Machine Learning to Matroid Theory

*Walsh table checks and alternating circuit covers*

Draft engineering note for Sufficient Work, 2 January 2027

This is a proposed four-page revision. It retains Robert Thomas Collins's byline and the project credits. It cites the [2 January correction of the Walsh manuscript](https://github.com/robbiemu/sufficient-work/blob/f97f11264ad81df9be9ced0977ae885a14058043/drafts/walsh-circuit-covers.tex). The [1 January version](https://github.com/robbiemu/sufficient-work/blob/bc91c9509f355aaf46465ad34fa94913d9476536/drafts/walsh-circuit-covers.tex) remains available for historical comparison. [Peng and Wu](https://doi.org/10.5281/zenodo.25009393) gave the earlier rank-ten binary counterexample. The note makes no priority claim.

The [counting supplement](COUNTING.md) spells out the two uses of earlier work on page 4. The edge count in Peng and Wu and SolvedMath 56 applies in every field once the required dependent sets exist. The real existence argument adapts SolvedMath 55 to random sign matrices with a fixed identity basis. The earlier statements concern binary matroids. We claim no novelty for the existence of a real counterexample.

## What to take away

Follow a single missed column swap through the two figures. The four changed cells determine a circuit that the graph misses. Yet the swap only permutes and negates output rows, preserving the peak for every common signing mask. A limit on checking a given table leaves the signing problem open.

The real proof works for all leading Walsh blocks of order at least 1,609. It gives a missed edit from a list of three kinds. The adaptive equality argument uses full Walsh tables of power-of-two order at least 2,048 and counts distinct reads in some column on the reference run. The separate field comparison and smaller-rank investigations are outside this note. A lower rank for the matroid obstruction would need its own argument to support the same edit guarantee.

## Build the PDF

From the directory containing this file, run

~~~sh
python3.12 -B build.py
~~~

The tested environment used Python 3.12.16, ReportLab 4.4.10, pypdf 6.21.4, Tectonic 0.17.0 with a populated cache, the system Arial family including Arial Bold, and Poppler's pdftoppm. The build uses cached TeX packages only. Native font paths can differ on other systems. Fonts and TeX packages are external dependencies.

Edit [bridge.tex](bridge.tex) and [figures.py](figures.py). The build checks the diagram's swap, the title, page count, bibliography targets, HTTPS link inventory and TeX diagnostics. It writes the PDF to output/pdf and page images plus links.txt to tmp/pdfs. The link checks inspect annotations locally. They do not contact the sites.

## Reproduce the checks

From the repository root, run

~~~sh
python3.12 -B artifacts/walsh-cover/check_examples.py
sh artifacts/walsh-engineering-note/proof/verify.sh --prebuilt
~~~

The second command requires the pinned Lean 4.36.0 toolchain and prebuilt Mathlib and dependencies on LEAN_PATH. See [replay instructions](proof/README.md) and [independent replay](review/lean/REVIEW.md). The Lean log omits the local build path. The dependency build from scratch was not tested.

The [example run](examples.log) checks the original small circuits, paths and counting argument. The [Lean run](verification.log) checked 82 original declarations and 5 new declarations. The new theorem concerns fixed observations. The adaptive equality argument is a written corollary.

## Review trail

Independent Astra Max checks covered the edit argument, the Lean replay and the draft's scope. These were automated reviews. The mathematical check also enumerated all 14,641 lists of at most two checks per column at order four. Of these, 3,172 catch all 16 individual edits, while 2,716 cover every circuit. The original example script omits empty lists, which automatically fail the column-negation test.

The initial text review used SHA-256 48c7ffbd29b03306bc83facfbc4224ded7a4d16bc55173badf8e6948c8286d8d for the manuscript and e4c00c110c6e1918f5078190a77dfbcad1bd1dd16a3df9c55515d55029b4e74d for the figures. The first revision spells out the signing bound, specifies the cell access model and reference run, clarifies the open minimum real rank and tightens the prose. The second revision explains which ideas from the binary papers apply over the reals, adds the written counting proof and shortens the engineering examples on page 4. To recover the text from the initial review, run this in the note directory.

~~~sh
patch -o reviewed.tex bridge.tex < review/reviewed.patch
~~~

A fresh Astra Max review checked the revised section and counting supplement against the three pinned manuscripts. It verified the field-independent edge count, the Fano limitation, the disjoint four-entry comparisons, the probability bounds and the alternating path extension. The reviewed hashes were 0d9a42634c91b99239a2000b6559ea8b3d0ccd9182e15812273c62cf18219d56 for bridge.tex and 2fa13eeaf41c604b8f7bcd529ca41639eca3c6745ef785989d5dfb62c3cd1a71 for COUNTING.md. The final sentence on minimum rank now describes what our proof leaves open. The reviewer checked the GitHub sources. The DOI resolver was unavailable to the reviewer.

The local copy prepared after [PR #24](https://github.com/robbiemu/sufficient-work/pull/24) updates reference 7 to the corrected Walsh manuscript. The proof sources are unchanged. The review instructions now refer to the pinned dependencies without a machine-specific path.
