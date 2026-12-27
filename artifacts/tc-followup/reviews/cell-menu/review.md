# How many cells does the clipping menu need?

**Supported on the corrected revision.** This internal Codex review checked
the [reader and lower bound](../../cell-menu/README.md) at
[manifest](../../cell-menu/SHA256SUMS) SHA-256
`ba69099ccf7cd6797569c2f6e9c6530d212a0e825ff2dc088d97a2710a1a215f`.
The reader buys 143,365 of 152,064 cells. The endpoint constraints force
at least 141,657. The exact minimum across these inputs remains open.

The [first revision](../../cell-menu-first/README.md) at
[manifest](../../cell-menu-first/first-manifest.txt) SHA-256
`3cbf09e6f85d06418431779c679976d6c730d1edc57c7f8f07cbb01344fb4aa4`
used the count of unresolved tiles for completed purchases. On map 000,
tile 3 counting from zero, the reader bought all 32 cells and kept only
weight 1. In all, 2,524 tiles had complete purchases. Of those, 292 kept
both weights and 2,232 kept one. The other 2,228 tiles kept one after a
partial read. The [regression](check.py) checks this example and the
total. Only the explanatory paragraph changed.

## What the reader can infer

The [retrospective plan](../../plans/cell-access.md) grants access to
individual nonnegative integer losses. The reader knows only the shape
and its past replies. Each unknown cell can vary independently.
The service requires an exact first price
or infeasibility at every rational second ceiling. In the
[expanded menu](../../plans/clipping.md), each of the two tasks owns four
activation bits per projection. One bit controls a block of eight columns
across all output tiles. Each tile has one weight bit shared by both tasks.
The isolated squared errors add over the disjoint rectangles.

I checked the [W4A8 prescriptions](../../../tc-overnight/shared/dyadic.py)
and [loss construction](../../calibration/centers.py) against the
[original plan](../../../tc-overnight/plans/shared.md) and its extension.
Weight scales use divisors 7 and 8, with codes clipped at magnitude 7.
Activation scales use divisors 127 and 128, with codes clipped at
magnitude 127. The scale and code tests enforce rounding to nearest
with ties to even, positive binary16 scale limits and scale one for zero.
The stored scales suffice in both recipes. The fields cost
$m(4k+16)+64(8k+16)$ bits per map, totaling 1,562,173,440 bits.
BF16 dot products lie on the $2^{-266}$ grid, decoded products on the
$2^{-48}$ grid and squared errors on the $2^{-532}$ grid.

I intercepted every scalar access made by [read](../../cell-menu/menu.py).
The fixed pass used the smaller observed sum and a fixed tie rule.
For each proposed elimination I tested all 16 activation assignments
with unpaid rivals set to zero. When the test failed, the next request
was the earliest unpaid rival on a minimizing assignment or the reader
finished the tile. Each weight kept alone was fully paid and cost at most
as much as its rival on either task at every assignment. Increasing any
unknown cost preserves these inequalities. Replacing the rival while holding all
activation bits fixed therefore preserves every feasible optimum.

For each remaining weight vector I minimized the two tasks over their
respective 16 assignments. These minima are jointly attainable because the
bits are private. If both tasks shared one switch with losses $(0,1)$
or $(1,0)$, the two separate minima would incorrectly give $(0,0)$.
Using Gray code order for the weights and sorting by first loss reproduced
all 577 efficient pairs and witness tags. Every witness used only paid
entries. I checked the price at every knot and half a loss tick on either
side, including infeasibility below the first knot.

## What the endpoints force

The first feasible ceiling reveals the second minimum and the eventual
constant price reveals the first minimum. Zeroing every unpaid cell
preserves the transcript, so neither minimum may fall. For one task at
activation $x$, write $m_i(x)$ for the full minimum on tile $i$ and
$G(x)$ for their sum. With the other tiles fully observed, each of this
tile's weights must retain cost at least
$$
                 \min_y G(y)-G(x)+m_i(x).
$$
The check generated the feasible subsets of eight cells separately for
each weight, then paired them. Deleting more cells only lowers retained
costs. Taking the cheaper weight gives the new tile minimum, whose drop
from $m_i(x)$ is nonnegative.

The sum of the drops at each $x$ must fit $G(x)-\min_y G(y)$. I checked
the 16 individual constraints, their sum, and the stated weighted sum
using reciprocal positive slack rounded down after scaling. For each
combination I kept the largest remaining capacity at each omission count.
An equal drop vector with more omissions dominates a smaller count.
The best zero-drop option also dominates every count no larger than its
own. Each scalar constraint relaxes the simultaneous constraints, so the
smallest of the 18 maxima still bounds omissions from above. The two
tasks charge disjoint entries. Their purchase bounds add even when the
reader interleaves requests.

**One attaining mask costs no additional requests.** As in the
[fixed case](../cell-price/review.md), let every unpaid cell exceed all
efficient coordinates. A correct price transcript preserves each price
at its own knot. Any mask attaining it there must now use only paid cells.
Its second loss must equal that knot, since a smaller second loss at
the same price would contradict efficiency. Searching the paid entries
therefore supplies a witness. Conversely, if the zero completion gives
the desired curve and every knot has a paid witness, all completions give
that curve by monotonicity. Finding these witnesses can take extra search.

**Boundary case.** The endpoint tests alone can miss an interior change.
Use two tiles with one active block on each task and zeros elsewhere.
Entries in each row give the costs at the two activation choices.

| Tile | Weight | First task | Second task |
| --- | --- | --- | --- |
| A | 0 | 4, 6 | 0, 0 |
| A | 1 | 0, 1 | 1, 1 |
| B | 0 | 2, 2 | 0, 0 |
| B | 1 | 0, 0 | 4, 4 |

Omit the second 2 on tile B. Zeroing it leaves every tile minimum at
every activation unchanged. Both efficient endpoints $(6,0)$ and $(0,5)$
survive. At second ceiling one the weights $(1,0)$ now give first loss
one in place of two. The [check](check.py) enumerates the assignments.
It also shows how a discarded mask can cost four or eight on identical
paid replies.

## Accounting and scope

The [replay](check.txt) checked each map's order, dimensions, source hash,
table hash and saved curve. Layers 0 and 12 are the development set.
The individually forced column counts cells whose individual replacement by
zero lowers an endpoint.

| Maps | Individually forced | One tile at a time | Combined | Paid | Full |
| --- | --- | --- | --- | --- | --- |
| 14 development | 9,727 | 11,671 | 11,782 | 11,960 | 12,672 |
| 154 comparison | 106,813 | 129,423 | 129,875 | 131,405 | 139,392 |
| 168 total | 116,540 | 141,094 | 141,657 | 143,365 | 152,064 |

Combining the constraints raised the bound on 57 maps. The reader met
it on 42 and saved cells on 148. The bound forces every read on 17 maps.
The reader also paid for every cell on maps 023, 037 and 043, where
the lower bound leaves room for savings. The online search considered
11,658 settings, at most 8,192 per map. The offline bound used 94,786
feasible omission subsets
and 188,771 count combinations. All counts were within the replay caps.
Outside these inputs a cap refusal leaves the answer unknown.

At $512k$ scalar terms per rectangle, the combined bound, paid cost and
full decoded cost are 85,425,520,640, 86,479,273,984 and 91,603,599,360.
Adding 22,900,899,840 reference terms on both paths leaves 4.48% savings
under equal term charges. This simulation consumes the entire archive
to verify the decisions. The online cost counts only acquired cells.

For [question C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)
the objective change is zero at all feasible ceilings and feasibility is
exact under the stated access model. The converse allows arbitrary cell
arrays, including ones impossible with BF16 operands. Raw products,
physical scheduling, verification time and end-to-end speed were outside
this check. Whether the savings persist against an equally informed
direct solver after preparation and search remains open.

## Replay

Run from the repository root with assertions enabled. Python 3.11.15
reproduced both archived outputs and the independent checks.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/cell-menu
r=artifacts/tc-followup/reviews/cell-menu
shasum -a 256 -c "$r/inputs.sha256"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d-first" && shasum -a 256 -c first-manifest.txt)
(cd "$d" && shasum -a 256 -c SHA256SUMS)
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/menu.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/check.py" | cmp - "$d/counts.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~
