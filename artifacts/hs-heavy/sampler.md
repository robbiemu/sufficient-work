# Sampling rows on previously separated column sets

The [class procedure](classes.md) gets an entire vector of counts through physical matrix products. Here is a way to avoid those products when the column patterns repeat and are well separated. It works on a **rectangular** part of any supplied table. No column names, representatives or good sampling sites are given.

## Statement

Let $A$ consist of $h\ge1$ specified rows of a raw sign Hadamard of order $n$ (or any $h$-by-$n$ sign matrix with $AA^\top=nI$). Read an anchor row and multiply columns by its signs. Suppose for known $P\ge1$ bounded by a polynomial in $\log(2n)$ that

* $h^2\le P n$,
* each distinct resulting column occurs at least $n/(Ph)$ times,
* distinct resulting columns differ in at least $h/P$ of the $h$ sites.

Then deterministic **scalar reads and charged work** of $\widetilde O(n)$ suffice to recover the whole rectangular panel in compressed form, and compile a linear circuit of near-linear size for it. All counts, reads and setup are included. No products through the unknown matrix are granted.

This treats the parallel-or-orthogonal case for one panel of orthogonal rows at a time, with $h^2\le n\,\operatorname{polylog}n$, including arbitrary signed permutations. In that case the normalized columns are identical or at distance $h/2$. The distinct patterns span the row-index space and are pairwise orthogonal, so there are $h$ and each multiplicity equals $n/h$ by $AA^\top=nI$. Consequently the [two-panel balancing procedure](classes.md#unrelated-groups-in-different-sets-of-rows) can run at **raw entry cost alone** there, with no assumption of matching groups between panels. Later column signs such as $D$ just change the recovered orientations.

The proof uses an existing explicit extractor on short strings and an elementary way of limiting how many output bits it must lose. All seeds are enumerated. Random variables describe fractions in known lists. The final algorithm uses no random choices.

## An estimate needed for the sampling lists

Use base-two logarithms. For $N\ge1$, $0\le k\le N$ integers, $s=N-k$ and dyadic $0<\epsilon<1/4$, there is a list of maps from $N$ bits to $m$ bits, indexed by $O(\log(2N/\epsilon))$ seed bits, where
$$
                    m\ge k-s/4-O(\log(2N/\epsilon)).                         \tag{1}
$$
For a uniform point on any set of at least $2^k$ inputs and a uniform independent seed, the output has total variation distance at most $\epsilon$ from uniform. A map can be evaluated in $\operatorname{poly}(N,1/\epsilon)$ operations after at most $2^N\operatorname{poly}(N,1/\epsilon)$ common setup.

Use [Guruswami, Umans and Vadhan, Theorem 1.5](https://salil.seas.harvard.edu/sites/g/files/omnuum4266/files/salil/files/acm2009.pdf#page=4), abbreviated GUV. For a string of $a$ bits with maximal point probability at most $2^{-k'}$, an independent uniform seed of length $O_\alpha(\log(2a/\eta))$ supplies at least $(1-\alpha)k'$ output bits within distance $\eta$ of uniform, for any fixed $\alpha>0$. Use its explicit construction. We need no guarantee conditional on the seed.

Write $e=\lceil\log(16/\epsilon)\rceil$, $w=s+10(e+\lceil\log(2N)\rceil)$. For $N\le64w$ use GUV directly with $\alpha=1/1024$ and error $2^{-e}$ (or output nothing at $k=0$). In what follows $N>64w$. Split the input into a prefix $X$ of length $u=N-32w$ and a suffix $Y$ of length $32w$.

**A nearly uniform auxiliary seed.** The marginal $X$ has maximum probability $2^{s-u}$ or less. Except on a set of prefixes of total probability at most $2^{-e}$, each suffix fiber has at least $2^{32w-s-e}$ points, by counting over at most $2^u$ prefixes. Apply GUV with $\alpha=1/4$ to $Y$ at this entropy bound with external seed $D_1$, error $2^{-e}$. The resulting bits, at least $3(32w-s-e)/4$, are within $2^{1-e}$ of uniform independent bits **jointly with $X$**. We use these bits internally, without requiring independence from $D_1$.

**Shortening the prefix.** Put $\ell=s+2e+4$, $m_0=u-\ell$, $a=\ell+2\lceil\log(2N)\rceil$. For now take $2a$ independent uniform bits, available in the preceding length. Form an $m_0$ by $\ell$ binary matrix $M$ whose successive entries are the low bits of
$$
                  v,\ v z,\ v z^2,\ \ldots
$$
in a polynomial basis of the binary field of size $2^a$, with $v,z$ the two independent field elements. A nonempty parity of the entries has absolute sign expectation at most $N^2/2^a\le 2^{-\ell}$. Indeed for each $z$ outside the roots of the corresponding nonzero polynomial, multiplication by its value permutes the uniform $v$. The degree is less than $N^2$. A field can be made by trying monic binary polynomials of degree $a$ and testing division by smaller monic factors. The elementary existence of a finite field of each prime power order suffices. Even $2^{2a}\operatorname{poly}(a)$ setup fits the bound since $a\le2w$.

Split $X=(X_0,X_1)$ at $m_0$ bits. Take $Z=X_0+M X_1$ over the binary field of two elements. For any nonzero $b$ of length $m_0$, Fourier expansion of a point indicator gives $\Pr[M^\top b=c]\le 2^{1-\ell}$ for every $c$, by the parity estimate. With $\widehat p(b,c)=\mathbb E(-1)^{b\cdot X_0+c\cdot X_1}$, Parseval gives
$$
 \mathbb E_M \sum_{b\ne0}|\widehat p(b,M^\top b)|^2
          \le 2^{1-\ell}\sum_{b,c}|\widehat p(b,c)|^2
          \le 2^{1-\ell+s}.
$$
Half the square root bounds the mean variation distance of $Z$ from uniform, by Cauchy–Schwarz and Parseval. This is at most $2^{-e}$. Now substitute the actual auxiliary seed. The marginal distance for $Z$ is at most $3\cdot 2^{-e}$.

**Recovering the entropy in the short remainder.** It matters here that the first output uses the identity on $X_0$. The map
$$
                (X,Y,D_1)\longmapsto (Z,X_1,Y,D_1)
$$
is bijective on the ambient strings. The first seed is retained in the remainder, even though it was not required to be independent of $Z$. Except on $Z$ values of total probability at most $2^{-e}$, $\Pr[Z=z]\ge 2^{-m_0-e}$. Hence on such an ordinary fiber any point of the remainder has conditional probability at most $2^{-(k-m_0-e)}$, even dropping the extra entropy from $D_1$. Apply GUV to the remainder with fresh external seed $D_2$, error $2^{-e}$ and $\alpha=1/1024$ at entropy $k-m_0-e=32w+\ell-s-e>0$. Concatenate this output with $Z$. Its distance from uniform is at most $5\cdot2^{-e}$. The total length is at least
$$
            k-e-(32w+\ell-s-e)/1024\ge k-e-w/16 .
$$
Thus (1) holds, with both external seeds of the stated total size. This avoids paying the loss of a fixed fraction of $k$ when $k$ is close to the input length.

## Find a useful row without scanning the bucket

A bucket $J$ of $M$ physical columns always consists of **whole** equal-pattern classes. Start with all columns, then split only by reading one common row in a bucket. For the anchor-normalized table define
$$
          f_i=1-\left|\frac1M\sum_{j\in J} A_{ij}\right|,
          \qquad c=\frac1{1024P^2}.
$$
Using $A$ here for the normalized table preserves row orthogonality.

* If $M\ge256n/h$, take any $q$ rows, where $q$ is the least power of two at least $64n/M$. Then $q\le h$. The sum of squared row averages over **all** rows is at most $n/M$ by the operator norm. The chosen list has average $f_i$ at least $7/8$ by Cauchy–Schwarz.
* Otherwise take the list of all $h$ rows and repeat the initial rows as necessary to reach the next power of two $q<2h$. If two or more patterns occur, the probability that two independent uniform sites of $J$ have different patterns is at least $1/(256P)$, since no type occupies more than $1-1/(256P)$ of the bucket. They then disagree on at least $1/P$ of the rows, or $1/(2P)$ of the padded list. The fraction of disagreeing ordered pairs at a row is $2p_i(1-p_i)\le f_i$, with $p_i$ the fraction positive. Thus average $f_i$ is at least $2c$. For a single pattern all $f_i$ are zero.

For any dyadic sublist of this list, estimate its **average** $f_i$ to additive error $2\epsilon$ in $\widetilde O(M)$ operations and reads, where $\epsilon$ is dyadic of order $c/(32\lceil\log(4n)\rceil)$ rounded down. Here is the estimate.

Index the bucket by $N=\max(1,\lceil\log M\rceil)$ bits and put $k=\max(0,\lfloor\log(n/(Ph))\rfloor)$. If necessary reduce $k$ to $N$, since we need only a lower bound for log class size. For each pattern occurring, the uniform bucket index conditional on that pattern has at least $k$ bits of min-entropy. We can produce a list of sublist positions from the index using (1). Indeed the two cases give $q\le512n/M$. Hence
$$
    \log q\le \log n-N+10\le k-(N-k)+O(\log\log(4n)),
$$
since $2k\ge\log n-O(\log\log(4n))$ by $h^2\le Pn$. If necessary use $O(\log\log(4n))$ more independent seed bits as extra output bits, then truncate to the required length. This keeps the seed lists per column polylogarithmic and complete enumeration costs $\widetilde O(M)$, including the field setup.

On each actual column, for every seed read that column at the returned row. Count sublist positions with multiplicity. The joint distribution of (true pattern, returned position) over these probes differs by at most $\epsilon$ in variation distance from the product of the pattern frequencies and uniform positions, by conditioning on each pattern. Do **not** normalize counts separately at each sampled row. Instead subtract from one the sum of the absolute signed totals at each position divided by the total number of probes. For the product distribution this is the desired average $f_i$. The $\ell_1$ distance between the joint laws is at most $2\epsilon$, which bounds the error after applying the pattern signs, summing and taking absolute values. Accumulating the counts takes the same time, since $q\le 2h\le2P^2M$.

To find the splitting row, bisect the row list repeatedly, keeping the half with larger estimated average. The true average in the retained half is at worst $4\epsilon$ below that in the parent. On reaching a singleton the total loss is below $c$. Read its whole bucket. If the bucket has multiple types, the smaller side has at least $cM/2$ members. Otherwise the returned row is constant. This certifies that the bucket is a single class under the promises.

## Cost and limits

The recursion has depth $O(c^{-1}\log(2n))$, the buckets of a depth are disjoint, and the charged cost including the scalar reads is $\widetilde O(n)$. A final representative per class uses $h\cdot Ph$ reads at most. The circuit sums sites in each class with their anchor signs and multiplies the totals by this representative matrix. On an arbitrary input without the promises one can stop an unbalanced split or an oversized run. Constancy of one selected row alone is then **insufficient** to certify the type.

These hypotheses permit nonorthogonal patterns. For example, among four Walsh rows on two bits retain the constant and both coordinate characters, and repeat the columns via a tensor factor with its constant row. There are four patterns at minimum distance one on three rows. At the other extreme, if a selected panel has no repeated column and $h\ll n$, the entropy bound on a type is unavailable. The general two-set question and unrestricted HS do not follow.

The extractor is used to construct a deterministic table of probes. One must evaluate every sampled address. A random pilot, a nonconstructive union bound for a good sampling array, or a sampler charging only the first batch would not establish the stated work result.
