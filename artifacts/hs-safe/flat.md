# A flat input after whole lines and one batch

Can a near-linear preparation by whole rows and columns leave only one cheap batch of scattered probes? The [two-cut obstruction](../h-geometry/lines.md) uses odd active counts. All the counts in those fibers are even for the exactly flat input. Here we use the [flat concentration lemma](../hs-transcripts/saturated.md#a-different-set-of-characters), a set of binary frequencies with short tests for nonmembership and freedom to complete many Walsh rows at once.

**Result.** A deterministic algorithm has one unit input $\mathbf1/\sqrt d$ at dyadic order $d$. It can first inspect up to $k$ whole lines, choosing each row or column adaptively. It then chooses one simultaneous batch of arbitrary scalar probes. Even allowing free computation and asking for just a mask at the [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), for every fixed polylogarithmic bound on $k$ the batch costs
$$
               \widetilde\Omega(d^{11/10}).
$$
The tilde hides powers of $\log d$. This includes $k=0$. The restriction on adaptivity matters. Once the addresses can respond to the batch, the row placement below may cease to work.

## A large set with cheap tests for exclusion

Write $n=2^l$. For large $l$ we construct $S\subseteq\mathbb F_2^l$ with

1. $|S|\ge n^{1/5}/l^{O(1)}$,
2. no sum of two, four or six distinct elements equal to zero,
3. its complement covered by at most $l^6$ affine subspaces disjoint from $S$.

The cover will let us move substantial energy with **one** Hadamard completion.

Take $s=\lceil\log_2 l\rceil$, $q=2^s$ and $m=\lfloor(l-s-20)/5\rfloor$. For $h=\lceil(4m+20)/s\rceil$, encode each binary column $x$ of length $m$ by
$$
             (x, ((p_i^\top x)(w_i^\top x))_{1\le i\le h},0,\ldots,0).
$$
The products are in $\mathbb F_q$ in a fixed binary basis, using independent uniform pairs $p_i,w_i\in\mathbb F_q^m$. There is room since $m+hs\le l$. For any choice, a bad padding bit gives one exclusion test. For gate $i$, fix the two linear forms to any two field values and require one specified output bit to be wrong for their product. These are affine binary conditions, and they cover every other failure with at most $hsq^2$ tests.

Consider distinct $x_1,\ldots,x_j$ with $j=2,4,6$ and $\sum x_a=0$. Then $j\ne2$. The matrix
$$
                 C=\sum_a x_a x_a^\top
$$
is binary symmetric with zero diagonal, of rank at most four. Indeed the coordinate columns across the $j$ labels lie in the even subspace of $\mathbb F_2^j$, where the dot product has rank $j-2$. Moreover $C$ cannot vanish. Otherwise adjoining the all-ones column would give a totally self-orthogonal column space of dimension at most $j/2$. In the corresponding row space at most $2^{j/2-1}<j$ distinct rows have constant coordinate one. This contradicts distinctness.

Thus the rank $r$ is two or four, unchanged over the extension field. There are at most $2^{4m+6}$ possible nonzero such matrices. Indeed choose a spanning four-column matrix $U$ for a four-space containing the column space, then express $C=U D U^\top$ for a binary alternating four-by-four form $D$. A left inverse of $U$ on both sides supplies $D$. For fixed $C$ one product check vanishes with probability
$$
          \Pr[p^\top Cw=0]=q^{-r}+(1-q^{-r})/q\le q^{-1}(1+1/q).
$$
Hence the union bound for a surviving relation is at most $2^{4m+6-hs}\exp(h/q)<1$ for large $l$. Fix a successful set. Only existence is needed for this adversary.

## What a few complete inner rows can leave open

Give the ordinary order-$n$ Walsh answers on all frequencies of $S$ and on any other list $E$ of at most $k$ frequencies. For **each** sign word $f$, some raw Hadamard completion $H$ satisfies
$$
                 \|Hf\|_\infty\ \ge\ \frac{n}{2^{15}(k+1)l^6}.       \tag{1}
$$
Use the uniform probability norm and normalized Walsh coefficients $\widehat f$. If any coefficient already attains the required fraction, keep Walsh. Otherwise the maximum coefficient on $S$ is below $1/2$. The [fourth and sixth moment estimate](../hs-transcripts/saturated.md#a-different-set-of-characters), equation (3) with $\delta=1/2$, puts squared mass at least $1/1024$ outside $S$. Indeed only paired multiplicities can survive in either moment by property 2. The extra $k$ coefficients cost at most $k/(2^{15}(k+1)l^6)^2$, leaving at least $1/2048$ outside the union.

Some exclusion flat contains mass at least $1/(2048l^6)$ outside $E$. Refine it to miss $E$ entirely. Use a uniformly random binary linear map with target size $b$ the least power of two at least $2(k+1)$. For each point outside $E$ the probability its image collides with some image from $E$ is at most $k/b$. Hence for some map the clean fibers retain at least half that mass. One fiber intersected with the flat is a nonempty affine space $C_0=v+V$ of mass at least $1/(4096 b l^6)$, disjoint from $S\cup E$.

The Walsh projection onto $C_0$ has form $\chi_v g$, where $g$ is the average of $\chi_v f$ over cosets of $V^\perp$. Thus $|g|\le1$ and $\mathbb E|g|\ge\mathbb E g^2$, the captured mass. Multiply **every** Walsh row indexed by $C_0$ pointwise by $\operatorname{sign}g$, choosing positive at zero. The multiplier has Fourier support in $V$, so every changed row remains in the original span of these rows. Mutual inner products are unchanged because the multiplier is a sign. This is a true Hadamard, preserves the issued answers, and row $v$ has correlation $\mathbb E|g|$ with $f$. Since $b<4(k+1)$ this proves (1).

## Arrange the physical probes

Let $T=\sqrt{2d\ln(4d)}$ be the raw peak bound on a sign word. Choose $n$ the least power of two at least
$$
                    2^{16}(k+1)(\log_2 d)^6 T .
$$
Put $P$ equal to the least power of two at least $2(k+1)$, $D=d/P$ and $B=D/n$. For fixed polylogarithmic overhead these are valid dyadic widths with $B\to\infty$.

Answer the entire adaptive line stage by ordinary Walsh. The batch addresses are now fixed. Split the physical row and column labels in ordinary Walsh order into parts of sizes $P,D$, so an entry has the form
$$
             W_P[z,t]\,K_t[w,c],
$$
initially with every $K_t=W_D$. These inner tables can be varied independently while preserving Hadamard orthogonality. At least half the $t$ have **no** whole column queried. Among those choose one with at most $2Q/P$ batch probes, where $Q$ is the total batch size. Split this $K_t$ into $B$ column blocks of size $n$ and choose a block $b_*$ with at most $2Q/(PB)$ probes.

In this $K_t$ use
$$
          K_t[w,(b,j)]=W_B[a,b]\,H_b[y,j],\qquad w\longmapsto(a,y)
$$
for a bijection to $[B]\times[n]$. This again gives a Hadamard for any independent inner Hadamards and any such bijection. Keep the ordinary split of $w$ for all the at most $k$ indices seen in whole rows. Their inner frequencies form $E$. Use ordinary Walsh as $H_b$ except in block $b_*$.

If
$$
                         Q\le PB^2|S|/4,                             \tag{2}
$$
at most $B|S|/2$ indices $w$ are touched in that block by the batch. Place all such indices whose split has not been fixed into distinct slots with $y\in S$. This is possible even after losing $k$ slots. Extend to a bijection arbitrarily. **Only now** answer the batch, taking $H_{b_*}$ also Walsh. This preserves all previous whole lines. All issued probes in the target block see only frequencies in $S\cup E$.

Let $f$ be the algorithm's final word restricted to those $n$ physical columns. Apply (1) to $H_{b_*}$. It provides a completion with $\|H_{b_*}f\|_\infty>T$. No other columns can cancel this on every row. For fixed $w$ average the full response over $z$ against $W_P[z,t]$ to recover the selected $K_t$ response. For fixed $y$ average that response over $a$ against $W_B[a,b_*]$ to recover $(H_{b_*}f)_y$. Each average is a contraction in maximum norm. The algorithm therefore fails.

Finally $PB^2|S|=d^2|S|/(Pn^2)$, $n=\widetilde\Theta(\sqrt d)$ and $|S|=\widetilde\Omega(d^{1/10})$. This gives the claimed bound. Constants are deliberately loose and the construction is asymptotic.

## Why changing a whole set of rows matters

At order eight let $S$ instead be the four frequencies whose last bit is zero. Take a word on the three input bits equal to the third character times an arbitrary sign function of the first two bits. All the measured correlations vanish. In the other four rows the procedure above multiplies by that sign function, producing a row exactly equal to the word. This example illustrates completion only. This particular $S$ contains four-term relations, so it would **not** force a hidden peak for every proposed word by the moment proof.

For the large construction the probe budget is a bound on distinct addresses as well as on queries with repeats. A near-linear selector cannot rely on a preliminary polylogarithmic number of full lines and then just one list of addresses, even on the flat input. It might choose a second list conditional on the first answers. No restriction on that second list follows here.
