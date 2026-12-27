# The winning mask alone can encode at least 9,068 bits

Use the [same public 76-tile BF16 bank](../../normal-bits/construction.md) and [choice-only contract](../README.md#contracts) as the [8,358-bit lower bound](../../reviews/window-check/review.md). Given a rational ceiling on the second loss, return infeasibility or **any one** first-loss minimizing mask. No price, no source access after construction, arbitrary tie choices. Charge fixed length or the worst-case length of a prefix-free packet, not the computation. The [existing upper bound](../README.md) is 15,717 bits. The exact count for the unrestricted bank remains open.

The extra information can be forced by comparing improvements. A set of expensive tiles supplies a large number of different prices for replacing one of them. The increment in first gain from one cheap tile to the next can be compared against each of these prices using only the identity of a winner.

[Plan](../../plans/price-gaps.md) · [Integer counts and exhaustive controls](check.py) · [Output](check.txt)

## The two choices at one budget

The [private interval](../../reviews/price/lower.md#private-gain-interval) supplies $M$ consecutive possible prices on each tile of task two and $M$ consecutive first gains on task one, independently and in units of $2^{-83}$. Tile-independent intercepts can be ignored when comparing masks of equal size. On task two reverse the order of the private words to price /7 over /8. Keep the common gain shift at zero. Shared columns can still move while preserving that shift. For each vector of second prices at least $A$ different second baselines are available by the [compensated columns](../../reviews/price/lower.md#two-common-drives-at-a-fixed-gain) at zero shift. Use the [511-entry correction](../../reviews/price-challenge/review.md) wherever relevant. The counts we use are
$$
 M=12{,}353{,}460{,}320{,}426{,}604{,}198{,}960{,}924{,}983{,}296,\qquad
 A=13{,}430{,}784{,}483{,}056{,}822{,}902{,}472{,}568{,}733{,}696 .
$$
All prices and gains including their intercepts strictly separate by cardinality, as in the [inversion proof](../../reviews/price-challenge/ties.md). Infeasibility determines the second baseline. At each first affordable count with distinct prices, the unique mask is its cheapest prefix. Subtracting successive budgets and masks therefore identifies **all labelled second prices**. This holds even without first-loss answers.

Write $n=76$, $m=34$, $k=n-m$. Work with private digits $0,\ldots,M-1$. Sort the prices as
$$
 p_1<\cdots<p_k<x_1<\cdots<x_m.
$$
Call the last $m$ tiles references. Let $T_q$ be the last $q$ references. The deficit of a $q$-set $B$ of references is
$$
 D(B)=x(T_q)-x(B), \qquad x(B)=\sum_{j\in B}x_j.
$$
Every deficit has the following form. Choose an even subset $I$ of the $m$ positions. Subtract its lower half from its upper half. Indeed cancel common positions of $B,T_q$. Conversely choose the cut between the two halves and exchange them. The empty pattern gives zero. There are $L=2^{m-1}$ patterns. In the $m-1$ positive price gaps $g_\ell=x_{\ell+1}-x_\ell$, the coefficient of a pattern is
$$
 d_\ell(I)=\min\big(|I\cap[1,\ell]|,|I\cap[\ell+1,m]|\big).
$$
It counts pairs crossing the cut. Distinct patterns have distinct coefficient vectors, since successive differences recover the signed positions. The maximum deficit at any one count is bounded by $S=\sum_\ell \min(\ell,m-\ell)g_\ell$.

Fix $U=4$, $b=U(2m+2)$ and $c=b+U$. Require distinct pattern deficits to differ by **more than $b$**. For each $i=2,\ldots,k$ independently choose one pattern $I_i$ and write $D_i$ for its deficit. Require
$$
                 p_i-p_{i-1}\ge D_i+c,\qquad x_1-p_k\ge S+1.             \tag{1}
$$
The first-gain digits on the references are $\lfloor M/2\rfloor+\lfloor x_j/U\rfloor$. Let $d(I)$ be the deficit in these gain digits on pattern $I$. Then $|U d(I)-D(I)|\le mU$. The assumed separation makes their order strict, with gaps exceeding one. In particular the best affordable $q$-set of references is the most expensive one. To see this for two different $q$-sets, their deficits use different patterns, since $T_q$ is fixed. Give the cheap tiles gains
$$
                        a_1=0,\qquad a_i-a_{i-1}=d(I_i)+1.               \tag{2}
$$
All fit the private interval. Indeed $U(a_i-a_{i-1})\le D_i+(m+1)U$, leaving at least $(m+2)U$ slack against the matching price gap. Hence $2a_k<\lfloor M/2\rfloor$, using $4\mid M$. The reference gains are also below $M$.

For a test pattern $J$ with $D(J)\le p_i-p_{i-1}-c$, realize it by $B$ at count $q$. Ask at the exact budget for cheap tile $i$ plus $B$, including the baseline and the price intercept for $q+1$ tiles. The optimum has size $q+1$. Exactly one cheap tile must be used.

* Any $q+1$ references cost at least $x_1-S$ more than $x(T_q)$, too much by (1).
* Tile $i-1$ with $T_q$ fits. Any choice with at least two cheap tiles loses to it, since two cheap gains together are smaller than one reference gain, and any additional cheap tiles can also be bounded by reference gains.
* Among earlier tiles $i-1$ is strictly best with $T_q$. With tile $i$ the unique best choice is $B$. A later tile $j>i$ requires a reference set of price at most $x(B)-(p_j-p_i)$. Relative to $B$ the loss in reference gain, multiplied by $U$, is at least $p_j-p_i-mU$. This exceeds $U(a_j-a_i)$ by the slack in (1) and (2).

The answer therefore uses tile $i$ exactly if $d(I_i)+1>d(J)$. These comparisons are strict. In particular two assignments with the same second table and different $I_i$ must differ on the test for the larger pattern at that index. Both obey its price gap, since the prices coincide. This separates the assignments for **every** legal choice of tied answers elsewhere. The tests can also be binary searched among admissible deficits after sorting them. Exhaustive construction is expensive.

## Counting the price freedom left by these comparisons

For a fixed sequence of patterns, use $n$ nonnegative integer variables. They are the first price $p_1$, the $k-1$ slacks of the first inequalities in (1), the slack of the last inequality, and the $m-1$ quantities $g_\ell-1$. In the final price $x_m$ the latter have coefficients
$$
       C_\ell=1+\min(\ell,m-\ell)+\sum_{i=2}^k d_\ell(I_i)\le C=1+k\lfloor m/2\rfloor .
$$
The other variables have coefficients one. Take the continuous nonnegative simplex on these variables with weighted sum at most
$$
                      N=M-2-(k-1)c-(m-1)C .
$$
Rounding every coordinate down gives allowable prices by direct addition of the constant terms. Its volume is $N^n/(n!\prod C_\ell)$. Each rounded word accounts for at most one unit of volume.

To remove collisions of two different deficits, fix all coordinates except a reference gap with distinct coefficients for those patterns. The set of remaining real values giving absolute rounded difference at most $b$ has length at most $2b+1$ by integral spacing. The projected simplex onto the other variables has volume $nC_\ell/N$ times the full volume. Thus at most a fraction
$$
                       \epsilon=\binom L2(2b+1)nC/N
$$
is lost over all pattern pairs. A sorted price list uniquely determines every rounded variable given the patterns. Assign the $n$ labels arbitrarily and include the $A$ baseline choices. The factorial cancels.

Finally average over the $L^{k-1}$ equally weighted sequences. By convexity of $1/\prod C_\ell$ on positive vectors, a lower count is
$$
 \boxed{\quad
  \frac{A N^n L^{k-1}(1-\epsilon)}
       {\prod_{\ell=1}^{m-1}\left[1+\min(\ell,m-\ell)+(k-1)E_\ell/L\right]},
 \qquad
 E_\ell=\sum_{\substack{a,b'\ge0\\a+b'\ \mathrm{even}}}
 \binom\ell a\binom{m-\ell}{b'}\min(a,b').\quad}                         \tag{3}
$$
Convexity follows by exponentiating the sum of the convex functions $-\log C_\ell$. Here $E_\ell$ sums the crossing count over one even subset. [Exact arithmetic](check.py) gives $\epsilon<1/10000$ and (3) strictly above $2^{9067}$. Any packet supporting all queries therefore needs at least **9,068 bits** in the worst case. The finite set of separating queries also allows one to fix the coins of a zero-error algorithm on this finite family.

## A small budget and a failure

Take two cheap tiles with private prices $0,100$ and two references at $300,340$. Give the references first gains $200,210$. Add $10{,}000$ to every price and gain to ensure count separation. At budget $20{,}400$ above baseline the contenders are $\{1,4\}$ and $\{2,3\}$. With cheap gains $0,1$ the first wins. With $0,11$ the second wins. The change is detected even though the entire order of individual gains is unchanged. With $0,10$ the two tie and the mask alone need not distinguish them. The extra tick and separation of the deficits in (2) prevent this ambiguity.

This result concerns a constructed public bank. It gives no information about how often trained models display these prices. It neither lowers the cost of computing the cells nor establishes a small practical representation of the optimum curve. How much of this storage is needed for a single winning mask when the ceilings are restricted to those a deployment will actually query?
## Replay

From the repository root with Python 3.11, standard library and assertions. The script checks (3), the coefficient identity and 1,600 forced choices by direct mask enumeration on a smaller bank with the same comparison structure. The physical private alphabet and baseline proof are imported as stated above.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/interfaces/thresholds
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/check.py" | cmp - "$d/check.txt"
~~~
