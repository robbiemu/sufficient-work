# A longer comparison for the choice-only lower bound

This separate derivation uses the [fixed bank and exact mask contract](../../interfaces/README.md). For each of the $N_2$ second tables with distinct prices, the mask oracle determines that table and, for strictly ordered first gains, the first preference order. Work in increasing first-gain order. The price ranks in this order range once over all $g!$ permutations.

For $4\le j\le g$, require $p_j>\max(p_{j-2},p_{j-1})$ and let $i$ be the **rightmost** earlier position cheaper than both $j-2,j-1$. Skip the test if none exists. Add all positions $H$ above $j$ to each of the pairs
$$
X=\{i,j\},\qquad Y=\{j-2,j-1\}
$$
and ask at the larger of the two resulting second losses. The strict separation by count excludes a larger set. At this count, omitting any member of $H$ loses to $H\cup Y$ since even adding $j$ fails to replace the omitted gain. With $H$ fixed, $Y$ strictly beats every other pair avoiding $j$. Any $k$ strictly between $i$ and $j$ costs at least $\min(p_{j-2},p_{j-1})>p_i$, so $k,j$ costs more than both pairs. Every earlier partner loses to $i$.

Write $d_k=a_{k+1}-a_k$ in private gain ticks. The test favors $X$ precisely when
$$
d_{j-1}>\sum_{k=i}^{j-3}d_k .
$$
Starting at private word zero, choose each gap in order. For a requested win by $X$, use $d_{j-1}=1+\sum_{k<j-1}d_k$. For a win by $Y$ or an untested gap use $d_k=g+1-k$. Each gap is at least $g+1-k$, so the smaller choice lies strictly below even $d_{j-3}$. The partial sum after $k$ gaps is at most $g(2^k-1)$ by induction. The [private alphabet](../price/lower.md) accommodates the final sum at $g=76$. All test outcomes are therefore simultaneously realizable, with unique winners. For example, ranks $(1,5,2,3,4)$ test $1,5$ against $3,4$ although the final four positions fail the consecutive rule.

## Counting the outcomes

Weight each permutation by $2^K$ for its number $K$ of tests. Use zero-based ranks and initialize the two permutations of length two at weight one. Let $F(b,c)$ sum the weights ending with ranks $b,c$. Insert final rank $d$ and increment every old rank at least $d$. The new test exists exactly when $0<\min(b,c)$ and $d>\max(b,c)$. The first condition supplies an earlier cheaper tile. Add $F(b,c)$ twice in this case, once otherwise, to the new entry $(c+[c\ge d],d)$. Removing the final rank inverts each insertion.

For the consecutive rule keep also $H(b,c)$, the weight whose preceding rank is less than both $b,c$, initially zero. The transfer is $F(b,c)+[d>\max(b,c)]H(b,c)$, which also goes to the new restricted entry when $b<\min(c,d)$. The [implementation](windows.py) sums over $b$ by prefix sums. Multiplying the two resulting weight sums separately by $N_2$ gives necessary lengths **8,342** for the original consecutive construction and **8,358** for the longer comparison. These bound the unrestricted contract from below. [Integer checks and seven-tile enumeration](windows.txt)
