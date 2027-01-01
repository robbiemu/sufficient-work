# Local label ambiguity at order 8192

In the [marked, dephased Paley core](rigidity.md) of size $q=8191$, **any five correctly labeled anchors distinguish all remaining labels** by the [full extension profile](completion.md#how-many-correct-labels-suffice). Using only triple counts takes six. These thresholds concern adding one label. The search does not determine how many initially unlabeled rows identify themselves.

For an anchor set $A$, group unused labels $z$ by the vector of common-plus counts
$$
     (T(i,j,z))_{\{i,j\}\subseteq A,\ i\ne j}.
$$
Write $r_s$ for the largest group over all $|A|=s$. In the [decoder](decoder.md), $L=r_2$, $\rho=r_3$ and $t$ is the first $s$ with $r_s=1$. Each additional anchor can only remove candidates. The full profile records the plus counts of $z$ separately for every column pattern on $A$.

| Core $q$ | $r_2$ | $r_3$ | $r_4$ | $r_5$ | $r_6$ | Sharp $t$ | Sharp full threshold |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 13 | 5 | 3 | 1 | 1 | 5 | 5 |
| 127 | 30 | 5 | 2 | 2 | 1 | 6 | 4 |
| 8191 | 318 | 6 | 2 | 2 | 1 | 6 | 5 |

For example, at $8191$ there are 318 labels $z$ with $T(0,1,z)=1021$. Give the decoder a third label $277$. Exactly six of those labels also satisfy $T(0,277,z)=1024$ and $T(1,277,z)=1012$. They are $2147,2352,5922,6035,7081,7319$. **Any** fourth anchor reduces each possible extension list to at most two. The smaller core at $31$ shows a boundary case. The four anchors $0,1,2,17$ leave $13,21,30$ tied.

## Two sharp witnesses at 8191

* On the five anchors $(144,3381,6565,7145,7961)$, rows 0 and 1 agree on all ten triple tests. Their full profiles differ even in the all-plus block, with 135 and 127 pluses respectively.
* On $(355,1761,4007,4772)$, rows 0 and 1 agree in every one of the 16 blocks. In each block the counts of columns with signs $(+,-)$ and $(-,+)$ on the two rows must therefore agree. Swapping 0 and 1 preserves the **six-row** histogram. A square-affine change fixing the anchors would be the identity.

The same swap on the first example preserves all **seven-row triple counts**, since triples containing both swapped labels are unchanged. This gives a lower bound of eight on identification by triples. Other ambiguities can move multiple pairs of rows.

## Enumeration

The [C++17 replay](local_counts.cpp) forms row masks directly from the nonzero squares and tabulates $I(z)=T(0,1,z)$. For $T(i,j,z)$ put $u=(z-i)/(j-i)$ in the field. Use $I(u)$ if $j-i$ is square and $I(1-u)$ otherwise. Reversing the pair in the latter case makes the multiplier square. Thus every unordered pair has a unique allowed map onto $\{0,1\}$.

To compute $r_3$ it suffices to try $A=\{0,1,a\}$ for every $a\ne0,1$. Count the three-coordinate vectors by indexing a cube after subtracting the minimum of $I$. Among the 8189 choices of $a$, the local maximum is 3 for 2385 choices, 4 for 5417, 5 for 366 and 6 for 21.

Next fix the **confused labels** as 0 and 1. Join $i,j$ among the other labels when $T(0,i,j)=T(1,i,j)$. An anchor set keeps the two labels tied by triples exactly when it forms a clique. The search enumerates every clique once in increasing order with no size cutoff. For the full test split the two disagreement halves by all anchor signs and check equality of corresponding block sizes. A mismatch on a prefix rules out all its extensions for this test. The counts below start at zero anchors. All subsequent entries vanish.

| Core | Tied by triples | Tied by full profile |
| ---: | --- | --- |
| 31 | 1, 29, 138, 153, 35 | 1, 29, 138, 100, 6 |
| 127 | 1, 125, 1467, 2036, 327, 5 | 1, 125, 1467, 777 |
| 8191 | 1, 8189, 840873, 1447867, 47344, 34 | 1, 8189, 840873, 94433, 6 |

### Recovering the later list sizes

For each clique $A$ of size $s\ge2$, mark an unordered pair inside it. Let $f$ map the marked pair to $\{0,1\}$. Record $\{f(0),f(1)\}$ as a tied pair for the anchor set $B=f(A)$. This yields **every** pair tied under **every** $B$ containing $\{0,1\}$ exactly once. Indeed, the inverse operation normalizes the tied pair and marks the image of $\{0,1\}$. This argument works even when the anchor set has symmetries.

At sizes two and three the code checks that the number of tied pairs across the direct lists equals $\binom{s}{2}$ times the number of cliques. At larger sizes it groups the mapped pairs by $B$. A label appearing in $h$ pairs belongs to a list of size $h+1$, since equality of vectors is transitive. This gives the intermediate maxima in the first table.

| $q$ | $s$ | Sets $B$ with a tie | Most tied pairs in one $B$ |
| ---: | ---: | ---: | ---: |
| 31 | 4 | 136 | 6 |
| 127 | 4 | 1752 | 5 |
| 127 | 5 | 50 | 1 |
| 8191 | 4 | 282666 | 3 |
| 8191 | 5 | 340 | 1 |

At $8191$, the fraction of four-anchor sets with a tie is exactly $282666/\binom{8189}{2}$, about $0.84\%$. This fraction applies to all four-sets because every pair belongs to equally many ambiguous sets by symmetry. It gives no guarantee for an adversarial choice of four rows.

## Implication for decoder cost

For $k\ge t+1$, the number of surviving prefixes at any level is bounded by
$$
       2L\prod_{s=3}^{t-1}r_s.
$$
There are at most $2L$ initial triples. A prefix of length $s$ has at most $r_s$ valid children, including when that prefix uses incorrect template labels. The implementation still tries up to $\rho$ candidates per prefix. For polylogarithmic $k$ the resulting search bound is $\widetilde O(q+L\rho\prod_{s=3}^{t-1}r_s)$. At $8191$ the product is $6\cdot2\cdot2=24$ instead of the uniform estimate $6^3=216$. The maxima need not occur on the same path.

This is a finite measurement. The verification builds quadratic tables and enumerates cliques. It supplies no uniform complexity bound for that verification or for finding the first labels. A question for larger primes is whether four known anchors keep the triple lists uniformly bounded even if $\rho$ grows.

## Replay

From the checkout root, with no input files or random seed, run

~~~sh
out=$(mktemp -d)
c++ -O3 -std=c++17 -Wall -Wextra -pedantic artifacts/h-paley/local_counts.cpp -o "$out/counts"
"$out/counts"
~~~

The program checks all three tables, including the smaller regressions. To check the first lists by direct intersections and the two clique counts by [the Python search](profiles.py), run the following with Python 3.10 or later. Translation gives $T(1,a,z)=T(0,a-1,z-1)$, so two successive rows of counts suffice.

~~~sh
cd artifacts/h-paley
python3 -B - <<'PY'
from collections import Counter
from profiles import replay
from rigidity import paley_rows

for q in (31, 127, 8191):
    rows = paley_rows(q)
    def counts(a):
        pair = rows[0] & rows[a]
        return [(pair & r).bit_count() for r in rows]

    first = prev = counts(1)
    freq = Counter()
    for a in range(2, q):
        curr = counts(a)
        groups = Counter(zip(first[2:], curr[2:], prev[1:-1]))
        groups[first[a], curr[a], prev[a-1]] -= 1
        freq[max(groups.values())] += 1
        prev = curr
    print(q, max(Counter(first[2:]).values()), sorted(freq.items()))

replay(8191, [1,8189,840873,1447867,47344,34], [1,8189,840873,94433,6])
PY
~~~

An additional cross-check of the last table fixed the **anchor pair** $0,1$ throughout. For each $z<w$ with $T(0,1,z)=T(0,1,w)$, list all other $a$ passing both tests with $0$ and $1$. Try every pair and triple of such $a$'s, checking all remaining anchor pairs against $z,w$. Computing $T(i,j,z)$ by translation from direct intersections $T(0,i-z,j-z)$ gave the same counts and maxima.
