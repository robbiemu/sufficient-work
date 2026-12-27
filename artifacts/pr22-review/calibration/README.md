# When calibration values determine switch counts

Section 3 of the AI-assisted second review of PR #22 proposed both the gain-deviation condition and the two-source W4A8 construction below. We checked them against the manuscript at `3b75e7ed` and wrote the operand replay independently from the description. The review's companion ZIP was unavailable. [Review comment](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8111394490) · [Manuscript, Lemma 2 and proof](https://github.com/robbiemu/sufficient-work/blob/3b75e7eddf18744b05c7fc6ce57867da94e1b33e/drafts/information-cost-of-tiled-calibration.tex#L169-L218)

## A sufficient condition for recovery from optimal values

Let the public number of tiles be $g\ge1$. Switching a subset $S$ gives first loss $f_0-\sum_{i\in S}a_i$ and second loss $b_0+\sum_{i\in S}p_i$, with all gains $a_i$ and costs $p_i$ positive. Use the manuscript's known bounded rational grid and its value reader, which returns infeasibility or the exact minimum first loss $F(B)$ at every inclusive rational ceiling $B$. Over the class of sources satisfying

$$
\bar a=g^{-1}\sum_i a_i,\qquad \sum_i|a_i-\bar a|<\bar a,
$$

these replies determine the two baselines and the multiset of **paired** costs and gains. The costs may have arbitrary spread.

**Proof.** Put $d_i=a_i-\bar a$. The positive deviations sum to half of $\sum_i|d_i|$ because $\sum_i d_i=0$. The negative deviations have the same total magnitude. A subset of size $j$ therefore has gain strictly between $(j-1/2)\bar a$ and $(j+1/2)\bar a$. These intervals strictly order all gains from different counts. The first feasible ceiling reveals $b_0$, where only the empty mask is feasible and $F(b_0)=f_0$. At the upper end of the grid the full mask attains $f_0-g\bar a$. Hence the reader knows $\bar a$ and can recover the common count of all optimizers at any feasible $B$ by rounding $(f_0-F(B))/\bar a$.

The first ceiling $\beta_j$ reaching count at least $j$ equals $b_0$ plus the $j$ smallest costs. Positivity of costs excludes all larger counts there, and strict gain separation excludes all smaller counts from the optimum. Among the minimum-cost $j$-sets one takes every cheaper tile, then the largest gains at the cutoff cost. Thus successive differences $(\beta_j-\beta_{j-1},F(\beta_{j-1})-F(\beta_j))$ enumerate the pairs in increasing cost and, within a tie, decreasing gain. The grid gives a finite set of queries for the argument.

The original gain-range hypothesis implies this one. If $k$ deviations are positive, their sum is $k(g-k)/g$ times the difference between the means of those $k$ gains and the other $g-k$. Hence $\sum_i|d_i|\le g(\max a-\min a)/2$, including the constant case. The manuscript assumes $g(\max a-\min a)/4<\bar a/2$.

For an additive table with $a=(7,10,10,13)$ and $p=(1,1,2,100)$, both original range tests fail, while the total absolute gain deviation is $6<10$. With second baseline zero, counts first appear at ceilings $0,1,2,4,104$. Their gain increments are $10,7,10,13$. Strictness matters to the rounding proof. With $a=(1,3)$ and $p=(1,2)$, the deviation sum equals the mean $2$. At ceiling $1$ the sole optimal mask switches the first tile, but the normalized gain is exactly $1/2$.

## Two physical inputs with the same value curve

Use 11 tiles of 64 weight rows, inner width 17, and two batches of 32 columns. Name the coordinates $(p,h,c,u_1,\ldots,u_{11},z_1,z_2,z_3)$. Tile $i$ has one row with $(p,h,u_i)=(7/4,15/32,1/16)$. Tile 1 also has three rows with $(p,z_j)=(7/4,1/16)$, one per $j$. In each batch only the first column is active. Its entries are $(0,1/8,127/8,\pm v/256,s/256)$, with $+$ for task 1 and $-$ for task 2. All unspecified entries are zero. [Quantizer and reader](https://github.com/robbiemu/sufficient-work/blob/3b75e7eddf18744b05c7fc6ce57867da94e1b33e/drafts/information-cost-of-tiled-calibration.tex#L65-L100)

| Source | $v$ | $s$ |
| --- | --- | --- |
| I | $6,8,8,8,8,8,8,8,8,9,12$ | $0,0,0$ |
| II | $6,6,8,8,9,9,9,9,9,9,9$ | $1,1,2$ |

All original entries are exact BF16 numbers. The nonzero row scales are $1/4$ for divisor 7 and $7/32$ for divisor 8, both exact binary16. At $p$ the code is 7 for both divisors, including saturation for 8. At $h$ in the first row of each tile the code is 2 for both. All $u_i,z_j$ weights encode to zero. The active column has scale $1/8$ and codes 1 at $h$, 127 at $c$, and zero elsewhere. In particular, $\max_i |v_i|/32=12/32<1/2$ across the two sources. Zero rows and columns have scale one. The full weights and every public code and scale agree across sources.

In units of $2^{-12}$ the true first-row product on tile $i$ is $240\pm v_i$. Its decoded products are 224 with divisor 8 and 256 with divisor 7. Its squared residuals in units of $2^{-24}$ are therefore $(16\pm v_i)^2$ and $(-16\pm v_i)^2$, respectively. Each extra row contributes $s_j^2$ for either divisor and either task. In both sources $\sum_i v_i=91$ and $\sum_i v_i^2+\sum_j s_j^2=773$. For $t=\sum_{i\in S}v_i$ the full pair in loss units of $2^{-24}$ is

$$
(D_1,D_2)=(6501-64t,\;677+64t).
$$

For each $j=0,\ldots,10$, subtract the sum of the $j$ largest $v_i$ from the sum of the $j+1$ smallest. The minimum difference is 1 within each source. This gives strict gain separation by count. The attainable $t$ values can be checked by adding $\{0,6\},\{0,9\},\{0,12\},8\{0,\ldots,8\}$ in source I, and $6\{0,1,2\},8\{0,1,2\},9\{0,\ldots,7\}$ in source II. Both sums give

$$
L\ \cup\ \{20,21,\ldots,71\}\ \cup\ \{91-x:x\in L\},\qquad L=\{0,6,8,9,12,14,15,16,17,18\}.
$$

The 72 attainable loss pairs coincide, so the two sources return the same value at every rational ceiling, including infeasibility below 677. At the inclusive ceiling 1445 the best $t$ is 12 and the value is 5733. Source I requires the single tile of weight 12. Source II requires both weight-6 tiles. Even the complete curve and public operands together cannot identify the optimal count or paired multiset on this class. A priced witness reports the mask, so its count is observable. Theorem 4 concerns a different fixed 76-tile bank where the original range hypothesis holds. The Lean modules at the reviewed revision prove range-based rounding and recovery from the count-recovery hypothesis. The weaker deviation condition and physical collision here are supported by the written argument and exact replay. [Theorem 4](https://github.com/robbiemu/sufficient-work/blob/3b75e7eddf18744b05c7fc6ce57867da94e1b33e/drafts/information-cost-of-tiled-calibration.tex#L374-L432) · [Formal rounding](../../../lean/CalibrationInformation/Value/Rounding.lean) · [Formal sorted-pair recovery](../../../lean/CalibrationInformation/Value/SortedPairs.lean)

## Replay

From the repository root, compare the Python 3.11 standard-library replay with its saved output. It rounds the physical operands using exact rational arithmetic, includes every zero row and column, and scores all 2,048 masks per source from the sums of squared product residuals. It also checks the first-affordable differences on the four-tile example. [Source](check.py) · [Expected output](check.txt)

```sh
python3.11 -B artifacts/pr22-review/calibration/check.py | cmp - artifacts/pr22-review/calibration/check.txt
```

The separate question of end-to-end construction, verification, and reuse costs on trained workloads remains open under [C](../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md).
