# How much does hindsight buy the random search?

This is a post hoc stress test of the [frozen Qwen4 W4A4 comparison](../h1-qwen4/layer-error.md#how-widely-did-the-gains-extend). The site is the block-zero shared down projection, group width 512, both operands on the same 90%-peak signed INT4 policy. The original experiment paid for selection, scoring and verification. Its seven- and eight-draw search medians bracketed the six-row selector's 395.72–398.73 ms. We reuse those receipts and the 768 held-out parents. We have no new inference, timings or test split.

In each table and domain, sum squared output errors (SSE) over 128 parents, each contributing 12 positions. Give search all 18 calibration winners from the two adjacent budgets and nine seeds. They represent 12 distinct masks for Walsh, nine for Paley and ten for mixed. Exclude the separately labelled single draw and plain control. Plain itself wins three mixed search labels and remains eligible through those labels.

For each parent independently, choose the search winner with lowest held-out total. This lets the comparison use more information than the earlier best-per-domain check. A severe loss means the frozen mask costs strictly over 110% of this best total. The original allowance of 5% permits six parents per domain. These hindsight choices cannot be made from calibration scores alone.

| Table | Range of frozen / hindsight domain SSE | Domains with lower frozen SSE | Severe counts in domain order |
| --- | ---: | ---: | --- |
| Walsh | 0.956681–0.990825 | 6 of 6 | 0, 0, 0, 1, 0, 0 |
| Paley | 0.978584–0.993563 | 6 of 6 | 0, 0, 0, 0, 0, 0 |
| Mixed | 1.047398–1.078979 | 0 of 6 | 29, 18, 23, 31, 21, 9 |

Domains are news, CPython documentation, Git C, Git manuals, Python tests and C headers. Table and domain comparisons share inputs. The ratios measure totals, not the number of parent wins.

## Boundary with one change inside a parent

Allow the search to choose one winner before and another after a cut between positions. Each side can keep the same winner. For parent $i$, let $p_i$ be its best single-winner cost and $f_i$ its minimum two-part cost over the eleven cuts. With a budget of $B$ parents allowed a change, subtract the $B$ largest $p_i-f_i$ from $\sum_i p_i$. The savings add independently because the cuts and winners are chosen per parent.

| Table | Minimum number of parents allowed a cut for search to win strictly, in domain order |
| --- | --- |
| Walsh | —, —, 101, —, 57, 59 |
| Paley | 73, 32, —, 33, 102, 64 |
| Mixed | 0, 0, 0, 0, 0, 0 |

A dash means no crossover through 128 parents. For Paley documentation the frozen/search ratio goes from 0.999889 at 31 to 1.000067 at 32. With a freely chosen cut per parent, three Walsh and five Paley strict domain wins reverse, yet their worst ratios remain below the original 1.01 SSE allowance. Requiring one common cut per domain reverses only Paley documentation and manuals. Changing at every position beats all three frozen masks in all domains.

Run `python3 -B artifacts/h-followup/parent_oracle.py`. Columns `Parent`, `Common`, `Free` and `Token` use the four comparison rules above. The script pins the old manifest and score archives and sums stored binary64 values on an exact common dyadic scale. The [original all-gate replay](../h1-qwen4/full_product_check.py) remains the source for timing and tail verdicts. These new choices see evaluation answers and have no measured implementation budget. The results give neither a deployable switching policy nor a fresh [H2c](../../records/79813252-b561-485c-bcbb-273c83140b4a.md) test.
