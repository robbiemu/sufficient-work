# How the validation query changes the price of exact selection

**The cost of query and readout need not be dropped.** For the top 16 of 64 with a fixed query whose last block has positive energy, we give sharp deterministic and randomized factors including a common fixed charge. The sharp worst-case additive excess of an always-correct randomized reader is $544/81$ times the remaining price of one candidate after the mandatory prefix. It is 16 times that price for deterministic readers.

A separate formula gives the least sufficient evidence on *each* panel under any query, including one with no signal in the final blocks. A third way of stopping can be strictly cheaper than either directional certificate.

[Plan](../plans/query-price.md) · [Ordered model](../exact-set/README.md) · [Randomized selection](../exact-set-random/README.md) · [Exact controls](check.py)

## The pointwise answer for arbitrary query support

Keep the independent unrestricted real completions, positive readout lengths, nonzero full query, disjoint ordered blocks, continuation and priority by smaller ID. Block zero is the readout. The last candidate block is $L$. Each has positive dimension. Let $c_h$ be the cumulative price after $h$ purchases on one row, $0=c_0\le\cdots\le c_L$. Write $i$ and $j$ for the first and last blocks with positive **query** energy, possibly the same.

In the full order let $w$ be the last winner key, $o$ the best outsider. Finish all $k$ winners and pay on every outsider through its first upper key below $w$. Call this price $P_+$. Define $P_-$ by reversing the whole order and exchanging sides. When the remaining query has zero energy, the dot $a$ is fixed. At a proper prefix with visible length $d>0$, the attainable unnormalized scores are
$$
              (0,a/d]\quad(a>0),\qquad [a/d,0)\quad(a<0),\qquad
              \{0\}\quad(a=0).
$$
Use the [original tags](../exact-set/README.md#the-observation-model) for attained and open endpoints. In particular a zero dot here has attained endpoints on **both** sides. The sharp price, before any fixed charge, is
$$
 \boxed{\quad\min\{P_+,P_-,P_0\},\quad
 P_0=\begin{cases} n c_j & w_{\rm score}\ge0\ge o_{\rm score},\\
                       +\infty&\text{otherwise.}\end{cases}\quad}       \tag{1}
$$

Indeed if either side is fully bought the corresponding directional price is necessary and sufficient. Otherwise there is an unfinished row on each side. Every unfinished row has zero in the closure of its possible scores. If any row has not reached $j$, that row has both signs available. It can be inverted with an unfinished row on the opposite side. Thus all must reach $j$. If $o_{\rm score}>0$, an unfinished winner can go below it, and if $w_{\rm score}<0$, an unfinished outsider can go above it. This proves necessity. At the remaining cut the signs with zeros ordered by ID determine the membership, so the third receipt suffices. As usual the minimum is in hindsight. At a known sign boundary the reader can check the positive and nonnegative counts upon reaching $j$.

Example with query $(1,1,0)$ and rows $\pm(1,1,1)$, top one and prices $(0,1,4)$, the menu is $4,4,2$. With query $(1,0)$ this test can even stop at the readout. Sign alone fails if both rows are positive with the same visible part and hidden magnitudes zero and one. Exchanging the magnitudes changes the winner.

## A common charge with signal in the last block

Now fix $j=L$. Allow any fixed common charge $B\ge0$ on both the reader and its comparator. This could include computing the full query, all candidate forwards and readouts, measured in the same units. Prices must be known, and purchases reveal one block on one row. Queue work, exact arithmetic, random bits and storing the resumable states remain separate.

When $i>0$, every row must reach $i$. Earlier the visible dot is zero, both extremes $\pm\|q\|$ can be approached and no actual row can attain them because of its nonzero readout orthogonal to the query. An unfinished earlier row can therefore cross any opposing score. Pay $64c_i$ first, then call the whole prefix the head. If $c_i=c_L$ the price is fixed and there is no excess. Otherwise measure one remaining row in units $v=c_L-c_i$ and put
$$
                 \lambda=(B+64c_i)/v,\quad C_a=17/2,\quad C_b=32 .
$$
Over panels at this particular query and schedule, the sharp worst-case ratios to the least sufficient cost including $B$ are
$$
 \boxed{\quad \frac{64+\lambda}{48+\lambda}\quad\text{deterministic},
 \qquad 1+r,\quad r=\left(\frac{48+\lambda}{C_a}+\frac{16+\lambda}{C_b}\right)^{-1}
              \quad\text{in expectation}.\quad}                        \tag{2}
$$
In expectation the panel is fixed before the private coins. The output must always be correct. At zero fixed charge and $i=0$ these are $4/3,243/209$. With $q=(0,1,1)$, $c=(0,1,4)$ and no other charges the factors are $16/13,351/317$. With query $(0,1)$ all work is compulsory.

**Necessity at this very query.** On the base panel the first 16 rows are $q$, the other 48 are $-q$. If $i>0$, first add a sufficiently small nonzero readout to $q$ before making the two groups. The positive full score still exceeds the norm of the query tail after $i$. Consequently either whole group certifies the answer with no further work on the other. This follows from the signs of the two prefix dots and the upper and lower score formulas. For a defect in one row keep its prefix through $L-1$ and choose its last block as a multiple of $q_L$ giving total dot zero. The membership stays unchanged. Every opposite row must now finish since it can take either sign until then. These opposite completions also suffice since the defect has the old head.

The deterministic lower bound changes the last row of the first group completed on the base path, forcing all 64. Completing the small side by the upper-key search attains the guarantee, since if the other receipt is cheaper it costs at least 48. For a randomized reader let $p$ be its probability of first completing the small group on the base case. That panel forces expected excess at least $(1-p)32$. A uniform small-group defect on the paths completing that group first costs at least $p(16+1)/2$ extra on average. Indeed the order of last-block purchases on the base panel is unchanged through the defect, and those already completed count as extra even when intermediate blocks were free. Some fixed defect has at least this expectation. Divide by the respective optima $16+\lambda$ and $48+\lambda$, then balance the two terms. This gives (2). Without division one obtains the additive lower bound $1/(1/C_a+1/C_b)=544/81$.

## Attainment

Use the [two-switch policy](../exact-set-random/all-sizes.md) including the [label sampling rule](../exact-set-random/sampling.md). Use uniform thresholds on $[11/2,15/2]$ when starting on the small side and $[6,16]$ on the large side, as in the [16-of-64 calculation](../exact-set-random/README.md#a-single-switch). Retain the return rule at 32. Change only the probability of starting on the small side to
$$
                       p=r(48+\lambda)/C_a .
$$
For additive excess use $p=C_b/(C_a+C_b)$ instead. Exact categorical draws are assumed. With rational prices they can be made by grouping threshold values at all possible tests and using rejection on fair bits. This need not use a bounded number of bits. Equality at zero overhead forces a base-path probability $192/209$, impossible with a fixed finite number of fair bits.

Here is the additional calculation. Write $x,y$ for the optional masses on the small and large sides in remaining-row units. Put $O=64-\max(x,y)$, and let $e_a,e_b$ be expected excesses conditional on starting on the respective sides. The already proved zero-charge estimate is
$$
             48 e_a/C_a+16 e_b/C_b\le O.
$$
Including a return on a switch from the large side preserves the estimate. More explicitly, for $x>y$ the [starting-side bound](../exact-set-random/README.md#a-single-switch) gives $e_a\le C_a$, and $e_b\le x F_b(x)$ still holds, where $F_s$ is the threshold survival probability. For $y\ge x$ use $e_a\le y F_a(y)$ and $e_b\le C_b$, since a return is impossible at $y>C_b$ and otherwise even buying all costs at most $y$ extra.

We also have
$$
                       e_a/C_a+e_b/C_b\le1.                              \tag{3}
$$
If $x>y$ the [optional mass argument](../exact-set-random/all-sizes.md) gives $e_a\le C_a-(16-x)/4$ and $e_b\le(x+1)F_b(x)/2$. Those arguments use the same single-switch estimates and the support of the thresholds. The chosen widths 2 and 10 are covered by the respective lower sums $2,31/3$. Since $F_b(x)\le(16-x)/10$, the second contribution to (3) is at most $17(16-x)/640\le(16-x)/(4C_a)$. If $y\ge x$ and $y>15/2$, then $e_a=0$. Otherwise $e_a\le yF_a(y)\le11/2$ and $e_b\le y\le15/2$, enough for (3).

Multiply (3) by $\lambda$, add the zero-charge estimate and multiply by $r$. This gives expected excess at most $r(O+\lambda)$ as claimed. Using (3) alone gives the additive upper bound, which scales back to $544v/81$. This result concerns membership. The paid query and a uniform cost schedule do not establish runtime savings or preservation of the update direction. A sharp competitive factor with a zero final query block and a positive price after $j$ is left open here.

## Checks

[Implementation](quotient.py) and [tests](check.py) use exact rational comparisons. They enumerate every depth triple of the small examples and independently test against finite completions. This gives an independent lower bound, matching the menu in 9,072 query, panel, cut and price cases. The additional receipt strictly improved 2,684. These are constructed controls. From the root with Python 3.11 and assertions,

~~~sh
set -e -o pipefail
p=artifacts/tc-followup/query-price
python3.11 -B "$p/check.py" | cmp - "$p/check.txt"
shasum -a 256 -c "$p/inputs.sha256"
(cd "$p" && shasum -a 256 -c SHA256SUMS)
~~~
