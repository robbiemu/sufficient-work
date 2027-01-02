# Review of Circuit covers of representable matroids in different characteristics

[Manuscript](field-covers.tex) · [Nine-page PDF](output/pdf/circuit-covers-of-representable-matroids-in-different-characteristics.pdf) · [File hashes](CHECKSUMS.sha256)

**Theorems A and B have written proofs.** The separate Lean developments below establish parts of the argument. They are research files outside this draft. This directory includes an exact replay for the ten-label example. The [engineering note’s Lean proof](../walsh-engineering-note/proof/README.md) concerns a different result.

## Independent comparison with the Lean proofs

A fresh GPT-6.3 Astra Max reviewer compared the manuscript at SHA-256 `ea8385973bc5d7d4a2c28990b6e03b71dadc5cff83be1dff1369756304a5011e` with the formal statements, earlier reviews and exact examples on 2 January 2027. These are automated reviews. There has been no external mathematical review.

| Manuscript claim | What Lean checked separately | Remaining written argument |
| --- | --- | --- |
| Section 1, pair weights | `PairWeights.real_weights` gives the inequalities over the reals by a compact determinant-product argument. | Passing from characteristic zero to complex matrices and obtaining the prescribed diagonal by the regularized log determinant. |
| Sections 2–3, Theorem A | `PairWeights.size_tangent` gives the pointwise algebra. `PairWeights.sharp_fractional_bound` assumes two scalar budgets. | The cover in (2), its simultaneous cost and degree bounds, and the rational family attaining equality. Attaining a scalar bound alone does not construct a matroid. |
| Twenty labels | `PairWeights.twenty_sixteen` bounds the number of pair-disjoint dependent sets over the reals using integer set sizes. | The general characteristic-zero corollary. The count limits a lower-bound technique. It gives no upper bound of 16 on the number of edges needed for a cover. |
| Sections 4–5, Theorem B | `PairRounding.real_cover` bounds total edges over the reals using greedy selection. | The maximum-degree guarantee by sampling and the lower bound at every sufficiently large rank in each fixed prime characteristic. |
| Section 6, alternation | `WalshCover.ChangeField.counterexample_all_fields` gives the cross-edge obstruction for each field at every rank from 1,609. The representation may depend on the field. | The separate observation about paths covering only fundamental circuits. |
| Section 7 | The example below checks the ten-label instance by exact arithmetic. | The general clique bound. Both open problems remain open in this paper. |

The [three review criteria](../../docs/lean-formalization.md#local-review) apply to the whole statement and its proof.

- **Accuracy is partial.** The real weight and greedy proofs use different arguments from Sections 1 and 4.
- **Correctness was checked for the individual statements.** Earlier independent reviews covered the six component packages. The project also rebuilt them on the PR base with Lean 4.36.0, warnings as errors and prebuilt dependencies. The audits reported only standard axioms. No theorem assembles A or B.
- **Elegance was assessed for the components.** The modules separate scaling, trace estimates, finite counting and field transfer. A paper-wide assessment needs main proofs that assemble the lemmas in manuscript order.

The next verification step is to state A and B with their full field and rank quantifiers, prove the common characteristic-zero lemma and assemble the witnesses. A new review should compare that revision with the paper and repeat the builds and axiom audits.

## Checks

From this directory run `python3.12 -B build.py` with pypdf, system Arial fonts, Tectonic 0.17.0 with a warm cache and Poppler. The build renders nine pages. It checks the title, ten bookmarks, three internal section targets, twelve bibliography targets and twenty distinct HTTPS links. All nine pages were inspected. The pre-correction draft used the same external URLs as the earlier eight-page draft. The open problems appear on page 8 and the references on page 9.

Run `python3 -B check_example.py` from this directory with assertions enabled. The check uses only the Python standard library.

## Section 7. Open problems

The introduction and Section 4 now link to [Section 7 of the draft](output/pdf/circuit-covers-of-representable-matroids-in-different-characteristics.pdf#page=8). The first question restricts Bérczi and Schwarcz’s Question 3 to two disjoint bases in characteristic zero. The second asks for the ordinary edge cost on the rational family of Section 3. Unbounded cost per unit of rank on this family would disprove the first bound. Bounded cost on the family alone would leave the general question unresolved. These are questions left open by this paper.

Two independent GPT-6.3 Astra Max readings checked the formulation and the implication. The first checked them against the preceding draft and suggested the clique construction. The second verified the proof for all circuits and rechecked the final text, including the ten-label example, at source SHA-256 `cfe3f1b7f94057e3daa519c879f5ffb6ee9423a3a90dff729b2b59fb9caece11`. The clique bound is a written argument. This revision did not include a new literature search or external review.

The [exact check](check_example.py) constructs the ten-label matrix and selects all pairs within each of the parts 0–3, 4–6 and 7–9. For each of the 1,024 subsets, compute the rational rank of the corresponding columns of $3I+C$. A subset is dependent when the rank is smaller than its size. A dependent subset is a circuit when every single deletion is independent. All 491 dependent sets, including all 30 circuits, contained at least one of the twelve edges. Each pair lies in exactly two of the fifteen four-element circuits, so seven edges cannot suffice. This checks the bounds $8\leq\tau(M_3)\leq12$ without assuming either endpoint is optimal.

## Earlier independent automated readings

Two fresh GPT-6.3 Astra Max agents read SHA-256 3ab9beaff6a313231e2ff59456c9b026af847e6c69957b9afebb5d0d142d6181. To reconstruct that draft from this one run `patch -o reviewed.tex field-covers.tex < reviewed.patch`. These checks confer no external assessment of priority.

- The first supported Theorem A, its equality examples and the twenty-label comparison. Exact checks found fifteen four-circuits with pair multiplicity two at ten labels, and five four-circuits plus sixteen five-circuits with pair multiplicity one in Peng and Wu's example. The reviewer requested an explicit integral qualification for the bound of 16. The revision supplies it, the design-matrix rank comparison, the reference locator and a direct ten-label upper bound.
- The second supported Theorem B, the rounding tail including the smallest size, digit carries, rank padding, field quantifiers, alternating paths and Lean scope. The revision clarifies the lower limit on digit length, the status of the scalar bound and why the neighbor lists are nonempty.

The manuscript makes no claim to a first result. External mathematical and priority review remain outstanding.

## Citation update after PR #24

The revision on top of `e187a315d0ad22abb5df03a0ee68dff9b837af1d` updates only reference 11 in the manuscript. It links to [the corrected Walsh source](https://github.com/robbiemu/sufficient-work/blob/f97f11264ad81df9be9ced0977ae885a14058043/drafts/walsh-circuit-covers.tex) and gives both the original and revision dates. The preceding nine-page manuscript had SHA-256 `cfe3f1b7f94057e3daa519c879f5ffb6ee9423a3a90dff729b2b59fb9caece11`. No theorem or attribution changed. The reconstruction patch described in the earlier review still recovers the original eight-page text.
