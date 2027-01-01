# Two bases with no alternating path covering all circuits

[Paper](../../drafts/walsh-circuit-covers.pdf) · [TeX](../../drafts/walsh-circuit-covers.tex) · [Illustrated guide](../../drafts/walsh-circuit-covers-guide.md) · [Exact examples](../../artifacts/walsh-cover/README.md)

The [main file](../WalshCover.lean) gives a real counterexample in every rank $n\ge1609$. In `WalshCover.counterexample`, the matroid and the two bases are fixed before the graph is chosen. A cover must have some left vertex with at least three distinct neighbors. Right degrees are unrestricted.

The final corollary `WalshCover.not_pPlus` negates the [all-circuits conjecture](https://arxiv.org/pdf/2302.01445#page=12) for finite matroids. It spells out both basis differences, path adjacency, and containment of a circuit in the union. Specializing the proposed universal assertion to our disjoint bases of rank 1,609 contradicts the theorem.

## Read the proof in paper order

The names below are in `WalshCover`. Only the counting argument uses the binary field.

| Step in the paper | Lean declarations |
| --- | --- |
| Watch the entries where both coefficients are nonzero, equation (1) | [`Hits`, `hits_iff_detects`](Observation.lean) give the precise condition and its interpretation for the update $H+(Hf)f^\top$. |
| Turn a list of observations into a graph | [`left`, `right`, `Covers`](Representation/Defs.lean) use two labeled copies of the index set. A covered circuit contains both ends of one cross edge. |
| Use the real columns of $[H\mid I]$ | [`columnMatroid_indep_iff`](Representation/Matroid.lean) identifies Mathlib independence with real linear independence. [`columnMatroid_dep_iff`, `covers_iff`](Representation.lean) prove the dependence description and both directions of the claim. |
| Prove that the leading block gives a basis | [`minor`](Minor/Entries.lean), [`subsetZeta_det`, `minor_factorization`](Minor/Factorization.lean), [`minor_det_ne_zero`](Minor.lean), [`isBase_left`, `isBase_right`, `columnMatroid_rank`](Representation/Matroid.lean). |
| Test one column, then add and subtract two columns | [`Hits.nonempty`](Observation.lean), [`Hits.both_signs`](Pairs.lean) and [`minor_apply_low`](Minor/Entries.lean). Only the left labels need to fit in the chosen number of bits. |
| Form the two test matrices and the identity (2) | [`testMatrix_apply`, `hadamard_B`, `hadamard_C`](Binary/TestMatrix.lean) and [`twoSignIdentity`](Binary.lean) in the `Binary` namespace. |
| Bound the ranks | [Squarefree monomials and cancellation](Binary/Monomials.lean), [row degrees](Binary/TestMatrix.lean), [entrywise product bound](Binary/Rank.lean) and [`twoSignBound`](Binary.lean). |
| Retain the first 1,609 left labels | [`Hits.prefix_bound`, `eleven_bits`, `no_hits`](Obstruction.lean) compare 1,609 with $2\cdot12\cdot67$. All right neighbors remain available. |
| Exclude alternating paths | [`HasAlternatingCover.graph`](Path.lean) bounds the number of neighbors by counting the predecessor and successor. [`three_neighbors`, `counterexample`, `not_pPlus`](../WalshCover.lean) assemble the result. |

A path may start on either side and omit vertices. Its sequence is injective and only consecutive positions count. The statement checks expand this definition and the graph predicate. They also verify that watching every cell really does cover every circuit.

## Reproduce the checks

Use [Lean 4.36.0](../lean-toolchain) and the [locked dependencies](../lake-manifest.json), including Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. The [separate Lake configuration](../walsh-cover.toml) leaves the pinned configuration of earlier manuscripts unchanged. From the repository root, run

```sh
sha256sum --check --quiet lean/WALSH-COVER-SHA256SUMS
cd lean
lake -f walsh-cover.toml --no-cache --wfail build WalshCover ManuscriptAudit
lake -f walsh-cover.toml env lean -DautoImplicit=false -DwarningAsError=true CheckWalshCoverAxioms.lean
lake -f walsh-cover.toml env lean -DautoImplicit=false -DwarningAsError=true CheckWalshCoverStatements.lean
python3 -B ../artifacts/walsh-cover/check_examples.py
```

On the reviewed sources the [audit](../CheckWalshCoverAxioms.lean) checked 82 declarations in 15 modules and printed 24 named axiom reports. The only axioms used were `propext`, `Classical.choice` and `Quot.sound`. [Statement checks](../CheckWalshCoverStatements.lean) also passed with warnings as errors. The small finite replay is separate. The theorem uses no computed input from Python.

The proof requires cross edges and a cover of **all** circuits. It gives no minimum rank and does not decide the variant for fundamental circuits alone. It does not settle the [adaptive signing question](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
