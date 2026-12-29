# Returning to a supplied sign table with a hidden cyclic core

The [orthogonal phase construction](phase.md) changes the transform. Here is a different use of cyclic convolution that keeps the supplied matrix **exactly**. It does not assume the ultraflat premise. It starts from signs in the table, recovers a proxy from a few lines, and spends the slack in the [selector](selector.md) on uncertainty about the remaining entries.

## Promise and result

Let $A$ be the supplied raw sign table of order $d$, with scalar entry probes. Use either the entire table ($N=d$), or a known $N=d-1$ core with one remaining row and column. In known cyclic row and column orders suppose that, in each core row $p$, at most $t$ entries differ from
$$
 r_p c_j f(j-p),\qquad p,j\in\mathbb Z/N .
$$
The signs $r,c,f$ and exceptional positions are unknown. The nonnegative integer upper bound $t$ is supplied. Assume $t$ is at most a fixed polynomial in $\log(2d)$. Errors need no column bound. The border can be arbitrary.

For **every** such table and $m\ge1$ arbitrary real inputs, deterministic $\widetilde O(md)$ exact-real work, including all probes and setup, gives one mask $s$ with
$$
 \|A D_s x_i\|_\infty \le \lambda\|x_i\|_2,\qquad
 \lambda=\sqrt{2\ln(4md)} .
$$
For a sign Hadamard this is precisely the [HS peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) after dividing by $\sqrt d$. No signs in $A$ are changed by the algorithm. Only the mask is promised. The proof need not compute the actual transformed vectors or verify the structural promise. The argument works without orthogonality.

The class contains actual dyadic Hadamards of unbounded order. For $d=2^n$, index the nonzero elements of the field of size $d$ by powers of a primitive element $g$. Use an arbitrary nonzero binary linear functional $\ell$ on the field. The raw table indexed by field elements $x,y$ has entries $(-1)^{\ell(xy)}$. It is Hadamard because multiplying by a nonzero difference permutes the field, on which the two values of $\ell$ occur equally. In the core take $x=g^{-p}, y=g^j$. The zero indices supply the border. Arbitrary row and column signs are free. Permuting any $t$ core columns among themselves preserves orthogonality and changes at most $t$ cells per row. The field representation and these permutations need not be given.

## Recover cyclic differences

Handle $N\le1$ by reading the whole table. Otherwise put $L=\lceil\log_2 N\rceil$, $K=8tL+1$, $E=32tL$ and $R=2t+6E$. If $N\le \max(2R+1, 8tL+8t+1)$, direct dense circuits cost $\widetilde O(md)$ since $d=O(1+tL)$. In the remaining case read core rows $0$ and $h=1,2,\ldots,2^{L-1}$ **using only powers of two**, and the border. Form the observed differences
$$
 y_h(j)=A_{0,j+h}A_{h,j+h}.
$$
For each $h$ this differs from $r_0r_h f(j) f(j+h)$ at at most $2t$ positions. The column signs cancel.

For every $h\ge2$ in the list choose the global orientation of $y_h$ matching the majority of $y_{h/2}(j)y_{h/2}(j+h/2)$. The two factors on the right have the same unknown global sign. Their product has the desired orientation except at at most $4t$ positions. Since $6t<N/2$, the resulting $y_h$ agrees with $f(j)f(j+h)$ up to $2t$ errors.

If $N$ is even, either orientation of $y_1$ works. Negating it corresponds to replacing $f(j)$ by $(-1)^j f(j)$ and absorbing $(-1)^p,(-1)^j$ into the row and column signs. All other listed steps are even. If $N$ is odd, write $N$ as a sum of distinct powers of two. Starting at each $j$, multiply the observed differences along these steps in increasing order. The path closes. Its clean product is the remaining global sign on $y_1$ because this step occurs once. Each step encounters at most $2t$ erroneous starts among all $N$ paths, since its prefix is a translation. As $2tL<N/2$, majority gives the needed orientation. Henceforth every oriented difference is correct except on at most $2t$ starts per step.

## Recover a word with few errors

Let $q=\lfloor N/K\rfloor$. For $K$ different starting indices $b=0,q,2q,\ldots,(K-1)q$, construct a sign vector $z_b$. Put $z_b(b)=1$. In order of increasing dyadic steps $h$, for $0\le i<h$ with $h+i<N$ put
$$
 z_b(b+h+i)=z_b(b+i)y_h(b+i)
$$
with indices taken modulo $N$. Each target is reached by the steps in its binary offset in increasing order. A clean path gives $f(b)f$ at that target. Each vector costs $O(N)$ operations.

For $h\le q$ the starts used by distinct vectors lie in disjoint intervals $[b,b+q)$. Drop from the analysis any vector hitting an erroneous start at any such step. Fewer than $K/4$ vectors are dropped, since at most $2tL$ errors exist across those steps.

For $h>q$, a single erroneous start can be used by at most $\lceil h/q\rceil$ vectors. Indeed the cyclic spacings between successive starting indices are at least $q$. For any such vector, a path using this erroneous edge has its offset fixed modulo $2h$ by the starting point and the lower bits. So at most $\lceil N/(2h)\rceil$ targets can be affected in that vector. The total number of affected vector-target pairs per error is at most
$$
 \lceil h/q\rceil\lceil N/(2h)\rceil
 \le (2h/q)(N/h)\le4K .
$$
Here $q\ge N/(2K)$ and for $h>N/2$ the second ceiling is one. Thus there are at most $8tLK$ affected pairs for the large steps. At most $K/4$ vectors have more than $E$ such targets, with none when $t=0$.

Consequently **more than half** the vectors are within Hamming distance $E$ of $f$ up to a global sign. Use distance modulo sign, the smaller of the two Hamming distances to a vector and its negation. This is a metric on sign classes by composing the minimizing signs. Pick the first vector $z$ with more than half the vectors at distance at most $2E$ from it, including itself. A good vector qualifies. The chosen neighborhood contains a good vector, so $z$ is within $3E$ of $f$ modulo sign. The comparisons cost $O(N K^2)$ without further probes.

Now set $\widehat c_j=A_{0,j}z(j)$ and predict core row $p$ by $\widehat c_j z(j-p)$ up to one sign. The global error in orienting $z$ cancels. At most $2t+6E=R$ errors arise in this row, from the two exceptional sets of the actual rows and the two translates of the errors in $z$. Probe the same $2R+1$ core columns in all rows to infer every row orientation by strict majority. The resulting sign proxy $S$, with the exact border restored, has a linear circuit of size $\widetilde O(d)$ by one cyclic convolution, diagonal signs and the border. This argument allows all errors to land in a few columns.

## Use the actual heavy columns

For each input $x_i$ take its $h_*=\min(d,\lceil(8R\lambda)^2\rceil)$ largest coordinates in absolute value, breaking ties by index. Probe those columns completely and replace the corresponding columns **of the proxy** with the true ones for that input. Call the resulting sign matrix $S_i$. The circuit adds at most $O(d h_*)$ operations per input since the proxy entries are available in constant time. When $h_*<d$, for any signs $s$ and every row,
$$
 |((A-S_i)D_s x_i)_p|\le
 2R\|x_i\|_2/\sqrt{h_*+1}
 \le \|x_i\|_2/(4\lambda).
$$
For $R=0$ the error is zero, and if all columns are probed the proxy is exact.

It remains to justify simultaneous selection for these different sign circuits. Use [the product proof](selector.md#the-product-bound) with raw scale $\|x_i\|_2$ and $y_{rj}=\pm\lambda (S_i)_{pj}x_{ij}/\|x_i\|_2$ for the two orientations, zero on zero inputs. Each row norm is at most $\lambda$. The generator bound there is one. The sign part needs no rounding. In [the polynomial direction circuit](selector.md#generate-a-direction-circuit-without-expanding-the-rows), each entrywise power of $S_i$ is either $S_i$ itself or the all-ones matrix, including power zero. For every monomial the other factors are column scalings. Thus each orientation and input costs a polylogarithmic number of calls to its own circuit. The same grid and denominator bounds apply. The [common walk](selector.md#complete-the-walk) returns **one** sign vector with
$$
 \|S_i D_s x_i\|_\infty\le
 (\lambda-1/(4\lambda))\|x_i\|_2
$$
for every $i$. Adding the error bound proves the claim. The dense fallback uses this same selector on the true sign table.

The number of scalar probes outside the dense fallback is at most $N(L+1)+2d+d(2R+1)+md h_*$. Hamming comparisons, majorities, sorting inputs, compiling the sign circuits and running the walk all fit $\widetilde O(md)$ for the promised $t$. The unresolved step in unrestricted HS is finding any comparably cheap approximation to a general table. Even an arbitrary reordering of the core can destroy the observed derivative identities.
