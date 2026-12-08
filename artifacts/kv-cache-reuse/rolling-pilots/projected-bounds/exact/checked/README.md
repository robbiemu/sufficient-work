# Checked projection cell arithmetic

This revision retains the same serialized row cells and native two-call ledger. It checks the BF16 input, fixed dyadic scales and signed integer reduction budgets before issuing any cap. Publication checks the basis, bit allocation, rail range and actual enclosure before committing an append. The earlier overflow fixture produced a weighted pivot that skipped all 128 true maxima. The checked reader rejects it with `ReaderDomainError` before pruning. [Original layout](../README.md) · [Checked receipt](physical-ext-256.json) · [Directed issued words](../../screen/direct-guard-cells.json)

The range guard is part of the projected reader. A separate fallback fixture catches it, reads the entire raw K and V and certifies the actual dense FP32 words with exact shifted score intervals. The packed CLI checks a frozen evidence cohort. The fixture provides a reproducible out-of-range boundary for a serving integration. [Fixture](../../screen/range_completion.py) · [Fallback receipt](../../screen/range-completion.json)

## Checked domain

Publication admits full pages of 128-dimensional native BF16 words. The decoded keys must be finite and exactly on the 2⁻²³ lattice. The basis has signed int16 entries at step 2⁻⁹. The product of the largest absolute key-lattice entry and the largest basis row one-norm must be below 2⁵³, which bounds each product and partial sum in the binary64 projection. The exact projection must fit the signed int16 page rails at step 2⁻⁶. Each coordinate uses 0 through 7 code bits, with a positive byte-aligned total. The rail span is less than 2¹⁶. Even at seven bits, the code numerator is below 2⁴⁹, the decoded cell terms are below 2²³, and the radius numerators are below 2⁴³. These limits apply before the respective integer shifts, products, and conversions. Failed publication checks leave the existing record stream intact.

The query must contain finite decoded native BF16 words on the 2⁻²⁸ lattice. The solver proposes coefficients at step 2⁻¹⁹. The scaled query and proposal are checked before integer conversion. The integer reconstruction and remainder subtraction each have a checked signed int64 budget. The result establishes the signed dyadic remainder exactly. The signed global box bound for that remainder has an absolute dot budget below 2⁵³.

For all pages together, the reader multiplies the largest coefficient row one-norm by the largest absolute projected rail entry. This absolute page dot budget must be below 2⁵³. It must remain below 2⁵³ after a further factor of 2 to the power of one plus the largest code width. Every potential cell endpoint stays inside the page rails after the cell-scale shift. The additional factor of two bounds the sum of two endpoints for the midpoint and their difference for each support product. The bounds cover signed products, partial sums and exact binary64 conversions. The budgets use Python integers, and the row budget is checked in the constructor before opening any addressed code block. The floating support then uses the existing outward calculation on those exact inputs.

The CLI exits with a named diagnostic if a publication or query falls outside this conservative domain. It writes the completed receipt after both endpoints succeed. The exact-dot routine verifies paid tie comparisons and the offline score observer. The archived dense completion uses nominal binary64 scores for its FP32 proposal. The boundary regression shows its certificate rejects a finite-BF16 example with a common 2¹⁰⁰ dot and a genuine 16-unit difference that the nominal scores lose.

## Reproduction

Run from the research worktree with the authenticated archive, the pinned SmolLM3 config and the same assertion-enabled Python and environment as in the [original layout](../README.md). Set `CHECKED` to this directory. The original packet is its parent.

~~~sh
rtk proxy "$PYTHON" -B "$CHECKED/check_domain.py"
rtk proxy "$PYTHON" -B "$CHECKED/physical_rows.py" "$RAW" "$OUT/physical-ext-256.json" --basis external-ends --bits 256
rtk proxy "$PYTHON" -B "$CHECKED/check_receipts.py" "$OUT/physical-ext-256.json"
~~~
