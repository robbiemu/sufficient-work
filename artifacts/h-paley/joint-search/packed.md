# Listing surviving labels in a batch

Consider the [Paley decoder](../decoder.md) for prime $q\equiv3\bmod4$, $q\ge7$, after making the marked border positive. Both core orders are hidden. Let $T$ be the common-plus count on three rows, and $G$ the sum of the products of the four signs on four rows. For an observed ordered panel of $k$ distinct core rows, use all its $T$ values and, optionally, all its $G$ values. Together these are equivalent to knowing the histograms of all subpanels of size at most four. Indeed the one- and two-row counts are constant. Inclusion-exclusion recovers the eight triple cells from $T$, and the coefficient of the four-way plus count in $G$ is 16.

**Claim.** Given $M$ distinct injective candidate prefixes of length $s\ge2$, generate their $N$ extensions that pass every chosen test involving the next row, with no repeated label within a prefix. The cost is
$$
                   \widetilde O(q+M+N).
$$
We use $k=\operatorname{polylog}q$ and $M,N$ at most polynomial in $q$. The prefixes need not all be correct. Preparation, access and decoding are included. As in the [sign circuit](../../../drafts/shared-signs-from-a-table-or-circuit-v3.tex), this counts exact-real operations. The algorithm can keep many large integers simultaneously. It makes no near-linear bit cost or practical speed claim.

For example at $q=23$, observe $(0,1,2,4)$ in some unknown column order. The first triple count is 2, with 24 possible normalized ordered triples. The next three counts in position-pair order are $(1,2,2)$. Among the 24 parents, $(0,1,2)$ admits both 4 and 6, and $(0,1,3)$ admits neither. In total there are 24 children. We pay for 24 parents and 24 results, without examining a separate set of 23 labels for every parent.

## One integer for each prospective label

Use one prime power $m_i>q$ per prefix with distinct underlying primes. Sieve the first $M$ primes as in the [batch comparison](../batch.md), and square each as needed. Each modulus has $O(\log(q+M))$ bits. Form $P=\prod_i m_i$ and compute
$$
       E_i=(P/m_i)\big((P/m_i)^{-1}\bmod m_i\big).
$$
To avoid $M$ expensive reductions of different large integers, first compute all $P\bmod m_i^2$ by one remainder tree. Dividing each result by $m_i$ gives the needed small remainder of $P/m_i$. The inverses use ordinary integer Euclidean divisions on small inputs. Every reduction here and below can use doubling and comparisons, with the cost charged as in the batch proof. Each $E_i$ is 1 in slot $i$ and 0 in the others. A selector for an arbitrary subset of slots is the sum of the corresponding $E_i$.

An array $U$ indexed by the projective line $\mathbb F_q\cup\{\infty\}$ carries one value per slot at each point. Multiplication and addition work separately modulo every $m_i$. We will build masks with values 0 and 1 in every slot. The index of the array is always an ordinary small integer.

### Moving different slots by different maps

To **push** a mask by $f_i$ means that in slot $i$ the value at $z$ moves to $f_i(z)$. A simultaneous translation $U(c_i):z\mapsto z+c_i$ is easy. For each binary digit with value $b=1,2,4,\ldots<q$, form the selector $e$ of slots whose offset contains that bit. In a fresh array put
$$
           U'_z= U_z+e(U_{z-b}-U_z),\qquad z\in\mathbb F_q.
$$
Leave infinity fixed. This takes $O((q+M)\log q)$ operations for all offsets. The same inversion $J:z\mapsto-1/z$ in every slot just permutes entries, exchanging zero and infinity.

To dilate by a square $t^2$, use the projective identity
$$
        U(t)\,J\,U(t^{-1})\,J\,U(t)\,J : z\longmapsto t^2z
$$
with the rightmost factor first. The matrix on the left is diagonal with entries $-t,-1/t$. For any nonzero scale $a$, take $t=(\chi(a)a)^{(q+1)/4}$. Then $t^2=\chi(a)a$. Apply $z\mapsto-z$ using a selector for nonsquare scales. This implements every required affine change in $\widetilde O(q+M)$ operations, including arithmetic on $O(\log q)$-bit integers for its parameters. The common reciprocal $z\mapsto1/z$ is equally available.

### Testing a triple

Use the [table](../decoder.md#a-table-with-only-two-rows-of-counts) $I(t)=T(0,1,t)$ and quadratic character $\chi$, with $\chi(0)=0$. They cost $\widetilde O(q)$ to prepare. In each prefix order a pair $a,b$ so that $b-a$ is square. For the observed count $v$ on this pair of positions and the next row, start with the common mask
$$
           [t\notin\{0,1,\infty\}]\,[I(t)=v].
$$
Push it by $t\mapsto a+(b-a)t$ separately in each slot. At $z$ the result tests $T(a,b,z)=v$ and excludes both endpoints. Multiplying over all old pairs therefore also excludes every repetition.

### Testing a quartic

Write $g(j)=\chi(j)-[j=0]$ and
$$
 S(t)=\sum_j\chi(j(j-1)(j-t)).
$$
It costs $\widetilde O(q)$ to tabulate $S$ by one cyclic correlation. For distinct $a,b,d,z$ put $R=\{a,b,d,z\}$, $A=1/(a-d)$, $B=1/(b-d)$ and $Z=1/(z-d)$. Then
$$
 G(R)=\sum_j\prod_{r\in R}g(j-r)
 =-1+\chi((a-b)(d-z))S\!\left(\frac{Z-A}{B-A}\right)
       -\sum_{r\in R}\chi\!\left(\prod_{v\in R\setminus\{r\}}(r-v)\right).
$$
First replace $g$ by $\chi$, accounting for the four diagonal terms in the last sum. Put $u=1/(j-d)$ away from $d$. The fourth power of the denominator disappears. The product becomes $(1+(d-a)u)(1+(d-b)u)(1+(d-z)u)$, inside $\chi$. Subtract the extra value 1 at $u=0$. Substituting $u=A+(B-A)t$ gives the displayed coefficient since $(d-a)(d-b)(B-A)=a-b$.

Split into the 64 possibilities for the six pair signs on $R$. The three old signs select a subset of slots. The other three are masks at $z$ obtained by translations of the character sign table. Within each case the diagonal correction and multiplier are fixed. Thus the measured $G$ requires one value of $S$. Push the corresponding common level set successively by
$$
          t\mapsto A+(B-A)t,\qquad u\mapsto 1/u,\qquad v\mapsto d+v .
$$
Multiply by the case indicators and sum over cases. We use this mask only on labels already distinct from all old rows, so a diagonal cannot pass via a sign complement. Repeat for every old triple of positions.

## Count once, then find every child by rank

Let $V_z$ be the product of all test masks. Reduce the single integer $\sum_{z=0}^{q-1}V_z$ down the remainder tree. In slot $i$ it is the number $n_i$ of admissible labels for prefix $i$, exactly, since $0\le n_i\le q<m_i$. Stop if $N=\sum_i n_i$ is zero.

Rebuild with $N$ slots, one for every job $(i,t)$ with $1\le t\le n_i$. A job seeks the $t$-th admissible label in numerical order. Binary searches run together. For current midpoints $h_\ell$ form
$$
       H_z=\sum_{\ell:h_\ell\ge z}E_\ell
$$
in $O(q+N)$ operations by bucketing the $E_\ell$ at their midpoints and taking suffix sums. Decode $\sum_z V_zH_z$. Each slot gives the exact number through its own midpoint. Narrow its interval according to whether this number reaches its requested rank. After $O(\log q)$ rounds every label is known, once per valid extension. An empty input requires no arithmetic.

For $R_0$ slots, selectors have $\widetilde O(R_0)$ bits. A translation multiplies by one fresh selector per bit, so its growth in bit length is additive over its $O(\log q)$ stages. Each test uses a constant number of such maps on a fresh common table. In a product of $O(k^3)$ test masks the bit lengths again add. A final sum over $q$ labels adds at most $O(\log q)$ bits to the largest term, using absolute values to bound signed intermediate results. Hence the **single** number decoded in each round has $\widetilde O(R_0)$ bits. Use the product tree on its absolute value, restoring the sign of the remainders. There is no reduction for each of the $q$ individual array entries. This proves the claim, first with $R_0=M$ and again with $R_0=N$.

## Replay

Run `python3 -B artifacts/h-paley/joint-search/packed.py` from the checkout root. The [finite implementation](packed.py) tests every affine map at five small primes, all quartic targets attained on normalized ordered quadruples, binary searches for both test types, an empty result and a fifth row. It uses direct sums to prepare the two tables and Python integer remainders at the external packing and decoding steps. The timing of this implementation does not represent the arithmetic bound.
