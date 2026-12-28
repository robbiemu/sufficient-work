# The best use of one address bit

**An encoding that never wins a weighted sum can be essential even for expected loss.** On both archived 96-bank stacks, the best two-entry library for all future ceilings has one such entry. This holds both for hard constraints and for constraints on the mean.

[Fixed study](../plans/address-bit.md) · [Known workloads and storage rules](../fixed-menu/README.md) · [Exact replay](check.py) · [Rational optima](check.txt)

We know the two activation batches and the shared weights at installation. Store two complete deterministic W4A8 configurations. After learning the second ceiling $B$, send one address bit. Require feasibility at every feasible $B$, reporting infeasibility below the floor. Minimize the **largest** extra first squared loss over those budgets, measured against unrestricted service under the same rule. In expected service use a distribution on addresses, with the ceiling binding in expectation. With hard service every chosen word must meet the ceiling. These are sums of isolated projection losses in the [original two discrete menus](../../tc-overnight/reports/fusion.md).

## The exact choice

Let $(b_i,a_i)$ be the efficient rows in second, first order, indexed from $0$ to $n$, with $b_i$ strictly increasing and $a_i$ strictly decreasing. Replacing dominated configurations never hurts. To cover $B=b_0$ the library must include row zero after this reduction. The one-entry overhead is $a_0-a_n$. For the second entry $j>0$, put $r_j=(a_0-a_j)/(b_j-b_0)$. The two losses from restricting the library are
$$
 H_j=\max\{a_0-a_{j-1},a_j-a_n\},\qquad
 M_j=\max\{a_j-a_n,\ \max_i[a_0-a_i-r_j(b_i-b_0)]\}.
$$
Take the minimum over $j$, also allowing the one-entry solution. Hard service pays $a_0$ until $b_j$ and $a_j$ thereafter, proving $H_j$. For expected service the selected curve is the larger of the extended chord $a_0-r_j(B-b_0)$ and the constant $a_j$. Mix row $j$ with probability $\min(1,(B-b_0)/(b_j-b_0))$ and use zero's row otherwise.

The largest deficit of the constant is on the tail. For the extended chord, subtract the full lower convex interpolation. On each edge the difference is affine, and after the last vertex the chord decreases. A maximizing endpoint therefore exists. Maximizing against **all** efficient rows gives the same answer since points above an edge can only reduce this deficit. This proves $M_j$. At a full vertex attaining the maximum or on the tail, no other mixture on those addresses can do better. Convexity makes the extended chord deficit unimodal along the full hull. With $h$ hull vertices this costs $O(n\log(1+h))$ comparisons for expected service and $O(n)$ for hard service, after the efficient rows are known.

A useful boundary is $(0,4),(1,3),(2,1),(3,0)$ and $j=1$. The extended chord's first maximizing vertex occurs at index **two**, outside the installed segment. There the extended deficit is one. The tail costs three and still determines the answer. An early replay assertion that the supporting index could never exceed $j$ failed here. The control now checks that any such contribution is bounded by the tail.

## What happens on the trained tables?

All values are excesses in absolute squared-loss units, rounded. Row numbers refer to the [archived sorted tables](../frontier/tables/). The first entry is zero in each case. The last column fixes the two extreme efficient rows.

| Stack and service | One entry | Best second row | Best pair | Best pair of hull vertices | Two extremes |
|---|---:|---:|---:|---:|---:|
| Separate hard | 254.813360 | 4,174 | 127.406663 | 127.585367 | 254.808624 |
| Separate expected | 254.813360 | 11,815 | 67.557665 | 67.931041 | 135.589450 |
| Fused hard | 256.965202 | 4,279 | 128.477354 | 128.963071 | 256.960466 |
| Fused expected | 256.965202 | 11,739 | 67.956393 | 68.359227 | 135.988949 |

In each row **exactly one efficient second cost pair minimizes the overhead**, and it lies strictly above the full lower convex hull. An optimizer of $a+\lambda b$ for any $\lambda\ge0$ cannot return it. The limiting price selecting minimum $b$ cannot return it either. Any optimal table made only of supported words could be reduced to supported efficient rows, contradicting this check. Different physical encodings may have identical costs.

For a four-point example take $(0,8),(1,3),(2,2),(3,0)$. The unsupported third point gives expected excess two with row zero, versus $7/3$ for the extremes. A hard limit instead favors the second point with excess three. The [dual interval method](../fixed-menu/README.md) independently checks that two addresses suffice at each exact optimum on the trained tables and three are needed one $2^{-160}$ tick below. The direct scan checks 29,973 and 29,649 choices, with a separate comparison against every original point for the winning pair. The two-address counts apply to fixed stored configurations. Permitting two **new** entries for each incoming budget attains the full expected curve.

Storage without deduplication is 390,543,360 bytes separate and 382,267,392 bytes fused. Addressing assumes those entries are already at the receiver. Table optimization, stored costs, decoding and generating an exact random choice are extra. This is no claim about throughput, training loss, unseen batches or configuration compression.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/address-bit
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~

For any of these optima use the exact `minimax` fraction from the transcript as the allowance in the [fixed-menu query](../fixed-menu/query.py). That method may use a different cost-equivalent tag. It returns the actions and the mixing probabilities.
