# One address bit on the two frozen stacks

**Internal AI evidence review.** The four exact minimax losses, their unique efficient second entries, the reported baselines and both storage charges reproduce. The [reviewed result](../../address-bit/README.md) has manifest SHA-256 `3b42624b889602bb1f7fce866c2046dedee06bf3d010cb3608cc4fa21214c6cd`.

| Stack | Service | Row stored with row zero | Worst extra first loss | Rows proving strict price exclusion |
|---|---|---:|---:|---|
| Separate | Hard | 4,174 | 127.406663 | 4,158 and 4,283 |
| Separate | Expected | 11,815 | 67.557665 | 11,540 and 11,969 |
| Fused | Hard | 4,279 | 128.477354 | 4,225 and 4,404 |
| Fused | Expected | 11,739 | 67.956393 | 11,624 and 11,909 |

At the second cost of separate row 11,815, mixing its two listed comparison rows lowers first loss by 0.0115474. For every positive weight on first loss, at least one of the two rows has a strictly smaller weighted sum. Pure second-loss minimization selects row zero among efficient pairs. Each of the four rows has a strict rational gap. A point on a straight hull edge could tie its endpoints. In these two tables every nonvertex efficient row lies strictly above its edge. [Exact gaps](check.txt)

Row zero is forced after removing dominated entries because the library serves the lowest feasible second ceiling. For each candidate partner I tested the last budget and one earlier budget. For hard service the earlier budget is the preceding efficient row. For expected service the same earlier row works for every candidate, row 2,505 separate or 2,501 fused. These two comparisons give a lower bound with a unique minimizer in each case. Checking that pair against every efficient row attains the bound. In hard service the plateaus cover all ceilings. In expected service convexity of the installed curve extends the upper bound to every mixture. Explicit three-entry tables serve one loss tick below each two-entry optimum. [Checker and witnesses](check.py)

All 4,200 small pair costs agree with enumeration of feasible singletons and mixtures. The original query at each exact optimum rejected a ceiling one tick below the floor. At the second installed row, hard queries returned that row. Halfway between the two rows, expected queries returned equal masses. The checker decoded every returned action for all 168 projections and summed both costs from the 96 saved bank menus.

The result applies to two known batches, fixed complete W4A8 configurations and sums of isolated projection errors. Two undeduplicated words cost 390,543,360 bytes separate or 382,267,392 bytes fused. Uniqueness concerns cost pairs. The audit uses saved summaries and gives no measurement of downstream accuracy, latency or compressed storage. External review remains open.

Run from the repository root with Python 3.11 and assertions enabled.

```sh
set -eo pipefail
d=artifacts/tc-followup/reviews/address-bit
s=artifacts/tc-followup/address-bit
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$s/check.py" | cmp - "$s/check.txt"
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
```
