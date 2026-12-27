# Can we still skip work with shared clipping decisions?

Yes, on 148 of the 168 saved maps. The [fixed-activation theorem](../cell-access/README.md) relies on optimizing the two tasks tile by tile at each endpoint. Here changing a column's scale can affect every tile. We allow divisor 127 or 128 on each block of eight columns in each task as in the [expanded calibration menu](../plans/clipping.md). Its deployment fields, clipping at 127, isolated loss and weight transformations are unchanged. The saved comparison below is a retrospective study of evaluation counts. It buys 143,365 cells against a lower bound of 141,657 and reproduces all 577 exact prices and witnesses.

[Plan](../plans/cell-access.md) · [Reader and lower bound](menu.py) · [By map](prices.csv) · [Tests](check.py) · [Summary](counts.txt)

## A valid rule before computing the full table

Check the same disjoint output tiles, two fixed **source** batches, nonnegative additive loss and independent activation choices per block per task as in the [calibration report](../reports/calibration.md#3-a-trained-bank-with-independent-activation-clipping). Activation choices are shared across tiles of a projection. They are private between tasks. Score and answer every budget for one projection. Require no extra data besides the dimensions and any cells already bought.

On each tile run the [two-sum rule](../cell-access/README.md#buying-the-entries-without-hindsight) at divisor 127. If it finds no common choice, buy the rest of the tile. Otherwise take its choice $w$ and complete that weight in both recipes. Use the following check on each task. Let $a_{jx}$ be the cost of $w$ at block $j$ and activation $x$. Let $b_{jx}$ be the other weight's recorded cost or zero if unpaid. If
$$
                        \sum_j\min_x(b_{jx}-a_{jx})\ge0
$$
on both tasks, retain only $w$. At any actual activation assignment it weakly dominates the other choice in both losses. Thus replacing the other weight is always safe. If the test fails, buy the first unpaid minimizing entry in block then activation order on that task and repeat. When it fails with no such entry or the first pass found no common choice, retain both weights and buy the entire tile. A checker can validate every elimination directly against the paid cells. On task one the code can stop and complete the whole tile before inspecting task two. A common winner can only be retained after checking both.

For each surviving weight vector, sum costs over the tiles in each block. Choose the less expensive activation at each block independently. Both tasks then have their separate minimum simultaneously. Keep just the nondominated pairs with one attaining combined mask per pair. Report infeasibility below the least second loss and use the last affordable pair otherwise. The bounded replay requires at most a million weight settings per map. Exceeding the cap would stop the replay without a claim. Mathematical attainment by exhaustive search is independent of this cap. With $u$ free tiles the solver uses $O(g+u2^u)$ arithmetic plus sorting $2^u$ candidates and storage for those candidates. The number of blocks and recipes here is fixed. Searching and verifying the result are separate from the cell count.

## A lower bound using both endpoint tasks

As in the fixed model, the reader must be correct on arbitrary nonnegative integer cells. It has no raw input or extra observations. Only the minimum first price at every rational budget and feasibility are required for the converse. Setting every unpaid entry to zero cannot lower either task's separate optimum, since that minimum is revealed by the tail or first feasible budget. The following calculation uses the actual full table **in hindsight**.

Work on each task separately. For activation assignment $x$ among the 16 possibilities write $L_{iw}(x)$ for tile $i$'s cost with weight $w$. Define
$$
 m_i(x)=\min_w L_{iw}(x),\quad G(x)=\sum_i m_i(x),\qquad
 \delta(x)=G(x)-\min_y G(y).
$$
For a putative set of omissions on one tile let $O_{iw}(x)$ be its omitted cost at that assignment. Define its nonnegative deficit
$$
          d_i(x)=\max_w \{ O_{iw}(x)-[L_{iw}(x)-m_i(x)]\} .
$$
The zero-filled optimum for fixed $x$ is $G(x)-\sum_i d_i(x)$. Therefore every valid transcript satisfies all 16 inequalities
$$
                         \sum_i d_i(x)\le\delta(x).                  \tag{1}
$$
In particular $d_i(x)\le\delta(x)$ for each tile separately. Enumerate subsets of each tile's 16 cells, pruning whenever this one-tile condition fails since deficits are monotone. For equal deficit vectors retain the largest omission count. A zero vector is always available. Drop any choice that omits no more than this zero-deficit option.

To strengthen the calculation multiply (1) by any nonnegative vector and sum. Maximize total omissions under this one capacity constraint, choosing one surviving option per tile. A dynamic program stores the least total weighted deficit for each count so far. Start at zero, add one tile at a time and drop counts exceeding capacity. Use the minimum of the resulting upper bounds on omissions for the 16 unit vectors, all ones and the vector with entries $\lfloor256\max\delta/\delta(x)\rfloor$ for positive $\delta(x)$ and zero otherwise. This last choice only changes tightness. A transcript answering both tasks needs at least the sum of their separate evaluation lower bounds, since the cells are disjoint. The full curve may require still more.

For example suppose two tiles each allow one extra omission spending one unit at the same activation, with just one unit of slack there. Separate checks allow both. Their sum permits only one. In projection 000, the one-tile lower bound is 364, the combined lower bound is 398 and the online reader uses 428 out of 448. In projection 002 both lower bounds already force every one of the 64 cells.

## What it buys

| Maps | One-tile lower | Combined lower | Paid | Direct | Saving on maps |
|---|---:|---:|---:|---:|---:|
| Development | 11,671 | 11,782 | 11,960 | 12,672 | 12/14 |
| Comparison | 129,423 | 129,875 | 131,405 | 139,392 | 136/154 |
| All | 141,094 | 141,657 | 143,365 | 152,064 | 148/168 |

The reader bought all 32 cells on 2,524 of 4,752 tiles. It retained both weights on 292 of those and eliminated one after full purchase on 2,232. On the other 2,228 tiles it eliminated one without completing both. With only 292 unresolved tiles across the maps, 11,658 shared settings remained in total and at most 8,192 per map. All knots and mask tags agreed exactly with the saved solver. It matched the combined lower bound on 42 maps. The lower calculation visited 94,786 omission subsets after pruning and tried 188,771 nontrivial count combinations. It improves the separate lower price on 57 maps. The code caps those two checks separately at one million per task per map.

The online rule saved 5.72% by cell count and came within 1.21% of the lower bound. Weighting a decoded rectangle by $512k$ scalar terms, the respective percentages become 5.59% and 1.23%. Original products still cost a full rectangle per tile and block. Dense reference plus four decoded alternatives therefore gives about 4.48% term savings if charged at equal prices. Each tile also requires at most 32 purchases, with checks of up to eight differences after each new entry. Setup, exactness checks, masks, schedules and kernel efficiency matter. The rule cannot in general supply every suboptimal mask loss. No measured runtime claim or lower bound for a solver exploiting the operands follows.

## Replay

Use Python 3.11, assertions enabled. The controls cover ties and zeros on 256 small binary arrays, compare 64 small multiple-tile decisions against unpruned search and check the shared slack example. Source cells and saved curves enter only the acquisition wrapper, offline checking and lower calculation.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/cell-menu
python3.11 -B "$d/menu.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/check.py" | cmp - "$d/counts.txt"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
