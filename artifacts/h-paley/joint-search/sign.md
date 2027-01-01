# One sign separates the remaining choices

Let $q\equiv3\bmod4$ be prime, $q\ge7$, and use [counts through four](width.md). For a set $A$ of already aligned anchors, two unused labels $z,w$ **tie** if their individual extensions of $A$ give the same statistics. This is equivalent to preserving those statistics under exchanging $z,w$ while fixing $A$. The fourth-order tests are essential to the evidence below.

For four anchors define a sign of each potential new label
$$
        b_A(z)=\prod_{a\in A}\chi(a-z).
$$
We ask whether every tied pair has **opposite signs**. The sign is a template quantity, not an extra observation. Normalizing the disputed unordered pair to $\{0,1\}$ by a square-affine map shows that the condition is exactly
$$
   \prod_{a\in A}\chi(a(a-1))=-1
   \quad\text{on every one of the } W_4 \text{ four-sets}.
   \tag{1}
$$

## A dimension-independent implication

If (1) holds, any four correct anchors leave at most two labels per extension vector. **Any five correct anchors distinguish all remaining labels.** Otherwise let $z,w$ tie on five anchors and put $c_a=\chi(a-z)\chi(a-w)$. Each of the five four-subsets must have product of the $c_a$ equal to $-1$. Their product would be $-1$, whereas each $c_a$ occurs four times. This argument also applies within a wrong prefix consisting of distinct template labels.

Consequently if $M_4$ is the width of one ordered input, every later width is at most $2M_4$. By [packed extension](packed.md) the whole search costs $\widetilde O(q)$ for polylogarithmic input length since $M_4\le2L^2=\widetilde O(q)$, regardless of $\rho$. This lists all matches through four. If they determine the labels, [completion and HS](width.md#a-joint-decoder-criterion) follow. If a final full histogram is needed, add $\widetilde O(2^k M_4)$ in the regime of [batch comparison](../batch.md). For example every $k=O(\log\log q)$ works given full identification. Even $k\le(\log_2 q)/12$ works using the sharper [four-row bound](arithmetic.md#two-pencils-of-lines). This implication does **not** prove identification. Competing assignments can disagree already on the first three positions.

The condition can also be checked on a given input without a global census. For each surviving four-prefix test the extension lists for the fifth position. For every surviving five-prefix, test every remaining position with each of the five four-subsets of that prefix. Check that each list contains at most one of each sign. The masks in [the packed search](packed.md) can be split by sign before summing. The factors $\chi(a-z)$ for $z\ne a$ come from translated sign masks, and four mask bits suffice to form both parity cases. Checking these counts and returning early on failure costs $\widetilde O(q)$ because the second pass has at most $2M_4$ prefixes. If the checks pass, the same product proof gives uniqueness **per five-prefix** at all remaining positions. One must still test every required statistic, the number of final matches and, in the absence of a global identification hypothesis, the completion condition. Failure of this sufficient check has no converse.

## Why use this sign?

A separator made by multiplying one fixed bit per ordered pair exists exactly when (1) holds. The separator itself need not be unique. Allow any function $e(a,z)\in\{\pm1\}$ on distinct labels, without assuming invariance. Suppose $\prod_{a\in A} e(a,z)e(a,w)=-1$ on **every** four-anchor tie in the template. Multiply the test over the entire square-affine group. This group preserves ties and has odd order $q(q-1)/2$. Hence
$$
          e_*(a,z)=\prod_g e(g(a),g(z))
$$
obeys the same rule. It is constant on each of the two ordered-pair orbits, distinguished by $\chi(a-z)$. If there is any tie, a constant bit cannot work. Thus $e_*$ equals $\chi(a-z)$ up to a common sign, which cancels from the product. Conversely (1) directly supplies such a function, also when there are no ties. An even-sign witness therefore rules out **every** separator of this product form.

## Allowing exceptions

Let $E$ be the number of normalized tied four-sets violating (1). For a fixed four-prefix history, an extension position $j$ and a particular prefix $P$, let $e_{Pj}$ be the number of unordered pairs of its allowed labels of the **same** sign. The [collision identity](width.md#the-same-count-measures-swaps-and-branching) gives $\sum_P e_{Pj}\le24E$, since sign equality is invariant. One can substitute the actual maximum sum for the observed positions for $24E$ here.

If the list length is $n\ge3$, then $n^2\le9 e_{Pj}$. Indeed the fewest collisions occur for balanced sign classes, giving one at $n=3$, and at least $n(n-2)/4$ for $n\ge4$. To bound $M_{4+r}$ for $r\ge2$, ignore all compatibility between the $r$ new labels. Hölder's inequality over the prefixes gives
$$
 M_{4+r}\le\prod_{j=1}^{r}
        \left(\sum_P n_P(j)^r\right)^{1/r}
       \le 2^r M_4+(216E)^{r/2}.
$$
For the last step use $\sum e_{Pj}^{r/2}\le(\sum e_{Pj})^{r/2}$. Also $M_5\le2M_4+24E$, by counting each sign class separately. In particular **at eight rows it suffices to bound the exceptional count by $\widetilde O(\sqrt q)$**, even if the total number of tied sets is larger than the [direct bound](width.md#count-only-ties-on-four-anchors) permits. A bound by any fixed power of $\log q$ suffices for $k=O(\log\log q)$, since the exceptional term is then $q^{o(1)}$ and $2^k$ is polylogarithmic. Identification is still a separate requirement.

## Examples and a failure

All 44 tied four-sets from the five Mersenne cores in the [census](ties.md) have opposite signs. This is evidence on those primes only. At $q=47$ the anchors $4,30,34,35$ leave labels $0,1$ tied even for full histograms, with both signs $+1$. Thus the test can reject a genuine input. A collision of two labels at four anchors is not an obstruction to recovering a longer panel.

The [input replay](certificate.py) uses one of the tied sets at each size and appends $0,1$, then 2 at the three largest sizes. It computes the observed counts after permuting columns. It uses simple lists, direct intersections and a packed-integer correlation for the lookup table. This checks decisions only. The signs themselves are computed on candidate labels. They are never supplied by the physical table.

| Core | Prefix widths from length 3 | Result |
|---:|---|---|
| 31 | 20, 14, 6, 2, 1, 1 | one match |
| 47 | 36, 50 | the four-anchor test rejects |
| 127 | 42, 24, 2, 2, 1, 1 | one match |
| 8191 | 414, 14, 2, 2, 1 | one match |
| 131071 | 1392, 8, 2, 2, 1 | one match |
| 524287 | 4428, 10, 2, 2, 1 | one match |

The last row certifies one seven-row input. The [exhaustion](seven.md) for all inputs stops at 131071. To repeat the examples run `python3 -B artifacts/h-paley/joint-search/certificate.py --large`.
