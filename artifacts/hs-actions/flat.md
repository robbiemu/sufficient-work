# One bit on a flat input can force exact row sums

How expensive is checking an answer to the [HS question](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)? In deterministic scalar probes with unrestricted intervening computation, the following problems have equivalent near-linear bounds across dyadic orders.

* **Sums** $P(n)$. Compute $A\mathbf1$ for a supplied raw sign Hadamard.
* **Check** $V(N)$. Decide if the all-positive mask passes on **one flat input**, meaning that the largest absolute row sum is at most $U=\sqrt{2N\ln(4N)}$.
* **Choice** $C(N)$. Return a passing member of two supplied masks on the same flat input, promised at least one passes.

The letters denote optimal worst-case depth, charging every scalar table read including setup. The two masks are public parameters and the chooser returns an index. Reading the masks explicitly would add at most $2N$ to the upper bound. For sufficiently large powers of four $n$, $k=\log_2 n$, let $Q$ be the least power of two at least $1024k$ and $N=n^2Q$. Then
$$
             \frac{nk}{4}P(n)\ \le\ C(N)\ \le\ V(N)\ \le\ P(N).
             \tag{1}
$$
Absorb the first mask into column signs for the second inequality. The third uses the sums directly. For other dyadic source orders double using $A\otimes W_2$ if necessary, with $W$ raw Walsh throughout. The first output in each pair is twice the desired sum.

[Earlier choice](../hs-transcripts/choice.md) used a nearly flat input with individually adjustable entries and two masks differing in one place. Here **every input entry is one**. A Walsh transform on a second block index controls the effective size of a private contribution. Two fixed masks differ at $8nk$ positions. A **third** mask works on the entire construction without a probe. Finding a freely chosen mask on arbitrary tables remains open. The probe simulation need not decode the answers efficiently.

## Two outer indices

Write $q=\sqrt n$. Use binary indices $i,b,y,x<n$ and $a,j<Q$. Let $A_{ij}$ be arbitrary order-$n$ sign Hadamards. Fix signs $\sigma_j(b)$ and put
$$
 M[(i,a,y),(j,b,x)]=W_Q[a,j]W_n[i,b]\sigma_j(b) A_{ij}[y,x].
 \tag{2}
$$
In a row inner product the $b$-sum kills different $i$. At equal $i$ the $x$-sum kills different $y$ and the $j$-sum handles $a$. Thus $M$ is an order-$N$ sign Hadamard. Each read takes at most one private sign. A mask constant in $x$ multiplies $\sigma_j$ pointwise by the corresponding signs. With these effective signs the raw response on the flat input is
$$
       \sum_j W_Q[a,j] w_{ij} A_{ij}\mathbf1,
             \qquad w_{ij}=(W_n\sigma_j)_i.                         \tag{3}
$$

The active indices are $i\equiv2\bmod4$. Let $g(b)$ be $(-1)^{\sum_r b_{2r}b_{2r+1}}$, starting at the lowest bits. Its Walsh transform has constant magnitude $q$ by multiplying the order-four answer $(2,2,2,-2)$. Let $g_0$ omit the first pair.

|Pattern|Signs|Weight on an active index|
|---|---|---|
|Off|$g_0$|$0$|
|Small|$g_0$ with entry 0 negated|$-2$|
|Full|$g$|$\pm q$|
|Signal|$g_0$ with entries 0 and 1 negated|$-4$|

Indeed $W_ng_0$ is supported on multiples of four with magnitude $2q$. At active indices both characters of 0 and 1 are positive. Group $j=2l+c$ in pairs, writing $a=2f+d$ with $c,d$ bits. A pair contributes its weighted sum at $d=0$ and difference at $d=1$, times $W_{Q/2}[f,l]$.

## Private pairs

Use disjoint lists $L_0,L_1$ of $k$ pairs each, the first $2k$ values of $l$. They have high bit zero. Both blocks start off. For each active $i$ and each such $l$, take private tables $A_{i,2l},A_{i,2l+1}$. Mask $s_r$ negates positions $b=0,1$ at the two blocks of every $l\in L_r$ for all $x$. This switches just those pairs to signal. The all-positive mask leaves both lists off.

At active $i$ the selected list contributes at most $8nk$ at $d=0$. At $d=1$ it contributes zero if the two tables have the same row sums in every pair there. If just one pair differs in row sums, it contributes
$$
          -4W_{Q/2}[f,l] (A_{i,2l}-A_{i,2l+1})\mathbf 1.             \tag{4}
$$
Some coordinate has magnitude at least eight, with the same sign at $f=0$ and $f=Q/4$ since $l$ has high bit zero.

## Public pairs

Target $T=4\lfloor(U-1)/4\rfloor$, so $1\le U-T<5$. Use pairs with high bit of $l$ one. For $0\le h\le k/2$, negate $g$ on the subspace with just the low $2h$ bits free to get $g'$. Take the two tables $W_n\operatorname{diag}g$ and $W_n\operatorname{diag}g'$. The absolute difference between their row sums is $2^{h+1}$ at every position, because the restriction of $g$ to this subspace is a paired-bit sign. More precisely,
$$
                   |W_n(g-g')|=2^{h+1}\mathbf1 .
$$
Choose the same pattern in both blocks. On each active $i$ give both tables a common diagonal row signing to make the weighted difference positive everywhere. Its value is $|w_{ij}|2^{h+1}$. For $h=k/2$ the sum vanishes since $g'=-g$.

Use $\lfloor T/(2n)\rfloor$ full pairs with $h=k/2$, then at most $k$ pairs for the binary digits of the remainder. Small pairs give all powers of two from $4$ to $2q$ using $h=0,\ldots,k/2-1$. Full pairs give those from $4q$ to $n$ using $h=1,\ldots,k/2-1$. There are enough slots. Indeed $U/n=\sqrt{2Q\ln(4N)}$, $\ln(4N)=(2\ln2+o(1))k$ and $1024k\le Q<2048k$. Thus eventually
$$
             50nk < U < 100nk,\qquad
             T/(2n)+k<Q/4 .
$$
Use off patterns and public Walsh tables everywhere still unspecified on active indices.

At $d=1$ the absolute public response is at most $T$. It equals $+T$ at $f=0$ and $-T$ at $f=Q/4$. Thus (4) forces a violation at one of these two tests, exceeding the limit by more than three. At $d=0$ the remainder pairs contribute at most $4nk$ since $\|W_n(g+g')\|_\infty\le 2q+2^{h+1}$. Even with the private contribution this is at most $12nk$.

For each **inactive** $i$ use public signed Walsh tables in all blocks. Orient the rows of $W_n\operatorname{diag}g$ so their sums are all $\epsilon_{ij}q$ in block $j$. There is a common choice of signs for all three masks at this $i$ giving every absolute response at most
$$
                     3n\sqrt{2Q\ln(12Q)}=o(U).
$$
Indeed each coefficient in a sum of independent signs is at most $q(2q+4)\le3n$ for large $n$. The sign tail bound and a union bound over $3Q$ tests suffice. The $y$ coordinate does not affect these sums. Fix the signs before seeing the private tables. Conditional expectations with the two exponential tails per test also find them in $O(Q^2)$ exact-real work per $i$.

## What a diagonal run determines

For every active $i$ and each of the $k$ positions within a list, put a separate unknown sign Hadamard of order $n$ into **both** blocks of the corresponding pair in **both** lists. Both masks pass with slack at least one. Answer the chooser's probes from these $nk/4$ independent sources. It must fix **all** their row sums. Otherwise take an alternative for one source agreeing with every simulated read but with different sums. In the actual large table replace just the first block of its pair in the **returned** list. This preserves every physical reply, defeats that list by (4) and preserves the other mask. The construction allows independent blocks in this alternative. Equality across the copies was used only to run the algorithm.

Answer each read in its source so as to reduce optimal remaining depth for row sums by at most one, possible by the decision-tree recurrence. The sum of these depths starts at $(nk/4)P(n)$ and ends at zero, proving (1). The same diagonal argument applies to checking the first mask by absorbing it into the columns. We only need a checker correct under the promise of additive raw margin at least one, and only on a class where a public fallback always passes.

There is also a fixed-center version. If the minimum number of cells forcing the row sums at a given $A$ is $p$, use that $A$ in every source at the center. Any certificate forcing the first mask to pass must specify at least $(nk/4)p$ cells by the one-block change. Conversely a certificate for the sums at any center certifies its peak test. The ratio of dimensions $N/n=nQ$ is within a constant factor of $nk/4$. Both worst-case depth and maximum certificate cost therefore transfer with constant loss **per coordinate** at these enlarged orders.

The [prescribed-half lower bound](../hs-transcripts/path-spread.md) now gives
$$
                       \Omega(N\log^2 N/\log\log N)
$$
for checking and choice along these orders. Indeed at the source orders $n=2^{2D}$ of that result, returning **any** signing of a specified half $S$ and its exact product has that lower bound in units of $n$. Two row-sum calls suffice by taking the positive signing and using $2A1_S=A\mathbf1+A(2\,1_S-\mathbf1)$. Column signing simulates the second call. Now apply (1) and $\log N=\Theta(\log n)$. This bound still permits near-linear probes.

## A concrete separation

Take $n=4$, $Q=2048$, $N=32768$. Here $878<U<879$ and $T=876=109\cdot8+4$. Use 109 full pairs and one small pair with $h=0$ starting at $l=512$. Use Walsh as every private source. For inactive indices orient the row sums to $q$ times the paired-bit signs on $j$ times the sign of the baseline weight (use $+1$ at zero and omit the unpaired high bit in the paired-bit signs). All three peaks are 876. Negating the first column in the first private block of list zero changes its row sums by $-2$ everywhere. The corresponding mask now reaches 884. The second mask and the public fallback still give 876. The gap comes from two tests with opposite offsets. Looking at just one of the two could miss a change in the other direction.

## A smaller change of mask

Fix any positive integer $p$. Keep the private sources at order $n$, but let $i,b$ have range $B=n^p$, with $K=\log_2 B$. Use $W_B$ for the $i,b$ factor of (2), $K$ pairs per private list and the least dyadic $Q\ge1024K$. Now $N=BnQ$ and
$$
          (BK/4)P(n)\le C(N),\qquad
          \operatorname{dist}(s_0,s_1)=8nK .
$$
For every fixed $\epsilon>0$ choosing $1/(p+1)<\epsilon$ gives distance $o(N^\epsilon)$ while retaining $\Omega_\epsilon(N\log^2 N/\log\log N)$ probes. The dimension expansion is polynomial for each fixed $p$. This does not reach distance one.

Here are the changes. Put $D=\sqrt{Bn}$. The outer signs use $K$ bits. The off and signal patterns work as before, and the full pattern now has weight magnitude $\sqrt B$. For the public pairs, also use $g_0$ negated on the points $b=4z$ with $0\le z<4^t$, $0\le t<K/2$. At active $i$ the resulting weight magnitude is $2^{t+1}$ because the restricted word on those $2t$ bits is again a paired-bit sign. Inactive weight magnitudes are at most $3\sqrt B$ for large $B$.

Use $\lfloor T/(2D)\rfloor$ full pairs with $h=k/2$. The other patterns just described give powers $2^{2+t+h}$ from four through $2D$ using $0\le h\le k/2$, enough to supply the remainder in at most $K$ pairs. Since $\ln(4N)=((1+1/p)\ln 2+o(1))K$, eventually $37KD<U<100KD$. Thus the required pairs fit, the active sum mode costs at most $8nK+4DK\le12DK$, and the inactive bound becomes $3D\sqrt{2Q\ln(12Q)}=o(U)$. The two opposite tests still detect a difference of magnitude eight. There are $BK/4$ independent sources on the diagonal. This proves the displayed transfer.
