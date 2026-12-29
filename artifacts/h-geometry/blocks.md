# A flat mask without learning the two sets of factors

Let $t=2^r$, $d=t^2$. The supplied sign Hadamard $A$ has **public column blocks** $b=0,\ldots,t-1$, each with $t$ entries indexed by $v$. Physical row indices are in arbitrary hidden order. Promise the representation
$$
 A[(y,a),(b,v)]=P_y[a,b]Q_b[y,v] \qquad (0\le y,a,b,v<t).
$$
All $2t$ factors are arbitrary unknown sign Hadamards of order $t$. There is no requirement of shared factors or Walsh structure. For distinct $y$ the inner sum over $v$ vanishes separately on every block. For equal $y$ and distinct $a$, orthogonality of $P_y$ gives zero. This proves the Hadamard property. This is the square case of the [rank-one grid](../kh-sprint-2026-12-19/h1/grids.md) from the project’s identification work. The [weighted tree result](../kh-sprint-2026-12-19/h1/compact.md) uses recursive descriptions, while the [partial Walsh mask](../kh-sprint-2026-12-19/h1/flat.md) shows how a short description can suffice for selection alone.

**Result.** A deterministic algorithm returns a sign mask $s$ with $|(As)_p|=\sqrt d$ for every row, using $\widetilde O(d)$ work and scalar sign probes, including discovery of the hidden row classes. This is optimal peak for the all-ones input by Parseval. One can generate two such masks with orthogonal sign vectors if $t>1$. Their squared responses add pointwise to $2d$. The result assumes the representation above and leaves [HS for a general table](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.

## How to choose the signs

A row class consists of all $t$ physical rows with one value of $y$. Use [one pilot block](sampler.md) to learn these classes up to renaming. On the pilot each class is one row of its $Q_b$ up to sign, and distinct rows of $Q_b$ are orthogonal. Thus the repeated-pattern hypothesis of that lemma holds.

**A single block suffices as side information.** The other column blocks can also be hidden. Given just the $t$ positions of one full block, run the preceding discovery. Restrict to all rows of any one recovered class $y$ and apply the same lemma transposed. Each column in block $b$ restricts to a signed copy of $P_y[:,b]$, so we recover the column partition. A single row class works as the starting hint by interchanging the two steps. The order inside each recovered group is immaterial. Both calls together cost $\widetilde O(d)$. The theorem makes no assertion about finding an initial group from scratch.

Assign the $t$ classes bijectively to the $t$ blocks. On block $b$ take as mask the restriction of one physical representative of its assigned class $y_b$. This uses exactly $d$ additional probes without caching. At any physical row $(y,a)$, block $b$ contributes
$$
 P_y[a,b]P_{y_b}[a_b,b]\sum_v Q_b[y,v]Q_b[y_b,v]
 =t\,P_y[a,b]P_{y_b}[a_b,b]\,1_{\{y=y_b\}}.
$$
Exactly one block contributes. Cyclically shift the assignment to obtain $t$ mutually orthogonal masks at $d$ probes per mask after setup. Two different shifts choose orthogonal rows on every block. The transcript can leave the table undetermined. For $t\ge4$ with a column pilot, choose a class outside the optional transposed discovery panel. Two nonrepresentative rows of that class share their sign in the pilot column of $P_y$. Swapping those rows preserves the entire pilot and every chosen representative while changing other entries.

For a bank with $x_{i,b,v}=\gamma_{b,v}\beta_{i,b}$ for common signs $\gamma$, multiply the mask by $\gamma$. One may read $\gamma$ from the signs of the first nonzero bank row on each block, absorbing a block sign in each $\beta_i$. The raw peak is exactly $t\|\beta_i\|_\infty$ and $\|x_i\|_2=\sqrt t\|\beta_i\|_2$. Thus this mask meets the HS target precisely when
$$
 \sqrt t\,\|\beta_i\|_\infty\le \sqrt{2\ln(4md)}\,\|\beta_i\|_2
$$
for every input. Checking this class and its inequalities costs $O(md)$. A vector supported on one full block fails this test when $t>2\ln(4md)$. Failure concerns this mask. On arbitrary coordinates even the blockwise cancellations can disappear.

## A short implementation when a pilot is Walsh

If one specified pilot is a signed row and column permutation of Walsh, [`blocks.py`](blocks.py) uses a simpler recovery. Divide the pilot by its anchor column and row, including the corner sign, so each resulting entry is $(-1)^{u\cdot z}$ on hidden row and column label differences. Read the two anchors. Until $r$ pivots have been found, choose a nonanchor column whose label pairs to zero with all previous row differences. Such a column exists because those differences span fewer than $r$ dimensions. Read this column and take a row giving a negative normalized entry. Read that row on the pilot. The matrix of pivot pairings is triangular with diagonal ones, so the final $r$ columns distinguish all row types. Counting repetitions, setup takes $(r+1)(d+t)$ probes. It never needs the physical $a$ labels.

Run `python3 -B artifacts/h-geometry/blocks.py`. At $t=16$ the selector with supplied representatives uses 256 probes, even on a fixture where all 32 factors fail Walsh triple-product closure. With one hidden Walsh pilot it uses 1,360 setup probes and 256 more for the first mask. All 16 cyclic masks give absolute peak 16. The fixture uses seed $20261228+t$. The independent full-table checks lie outside selection.

At $t=2$ take both kinds of factors equal to the order-two Walsh table. The two representatives in physical order at positions 0 and 2 give mask $(1,1,1,-1)$ with peak 2. Reusing the first class or retaining stale representatives after exchanging columns 0 and 3 raises the peak to 4. The swap changes the classes, so fresh discovery would work there. These are tests of exact flatness. The HS limit at this size is larger than 4. At $t=16$ a switched pilot has no remaining anchor collision after three pivots. This rules out applying the short decoder to every pilot and motivates the [general method](sampler.md).
