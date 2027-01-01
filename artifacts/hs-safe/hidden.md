# A common first step without recovering the partition

**Hiding the columns alone does not block the copied-row strategy.** The [first flat block](first.md) with free choice of positions takes $O(d)$ deterministic work including setup and all probes, even with independent unknown inner Hadamards and one common hidden permutation of the columns. The selector finds enough whole blocks. As $t\to\infty$ it can leave almost all private row sums variable. Full recovery of the partition costs $\Theta(d\log B)$ probes for $t\ge2$.

## The promise

Take powers of two $d=Bt$, labelled rows $(a,y)$ with $0\le a<B$ and $0\le y<t$, a physical anchor column $j_*$ and an unknown bijection $j\mapsto (b,h)$ from physical columns to $[0,B)\times[0,t)$. Observe individual entries of
$$
            M[(a,y),j]=\sigma_{a,y}W_B[a,b] A_b[y,h].
$$
Here $W_B[a,b]=(-1)^{a\cdot b}$ uses the binary dot product. Each $A_b$ is an arbitrary private raw sign Hadamard of order $t$. Private column signs, inner column permutations and row permutations within each inner factor are allowed. The optional row signs $\sigma_{a,y}$ include signs used to normalize the anchor column. The outer Walsh addresses and the alignment of the $y$ positions across them are public. There is no supplied circuit for $A_b$.

Use one unit flat input. Put
$$
 L=\lceil\ln(128d^2)\rceil,\quad
 \lambda=\sqrt{2\ln(4d)},\quad c=\lambda/\sqrt d,\quad
 k=\left\lfloor d/(8L^5)\right\rfloor .
$$
Assume sufficiently large $d$ and $t^2\le k$, as in the [visible layout](avoid.md). Pay $d$ reads for the anchor. Choose $k$ other sites $S$ and one sign on each, zero elsewhere in the vector $z$. Write $P_{\rm raw}=\|Mz\|_\infty$. By the [pass and fail criteria](first.md#pass-and-fail-criteria),
$$
 c(P_{\rm raw}+1)\le1/16
 \quad\Longrightarrow\quad\text{the rounded first packet passes}
 \quad\Longrightarrow\quad P_{\rm raw}\le\lambda\sqrt d+1.             \tag{1}
$$
The $1$ allows either committed anchor sign. We use the left side for the algorithm and the right side for [lower bounds](hidden-cost.md). Every guarantee concerns all compatible tables **in the promise**. A common step on these tables need not certify arbitrary sign Hadamard completions of the same transcript.

## Read a bit only while it matters

Let $b_*$ be the unknown outer label of the anchor. For every other column learn bits of $u=b\mathbin{\mathrm{XOR}}b_*$ using
$$
 M[(e_i,0),j] M[(0,0),j] M[(e_i,0),j_*] M[(0,0),j_*]=(-1)^{u_i}.   \tag{2}
$$
The two private entries in a column cancel, as do the row signs. Each $u$ occurs exactly $t$ times.

Write $k=Nt+s$, $0\le s<t$, and let $P=2^q$ be the least power of two at least $\lceil k/t\rceil$. We have $P\le B/2$ and $Pt<2k$ since $k\ge t$. Keep the dyadic interval
$$
                        B/2\le u<B/2+P.
$$
It excludes the entire anchor block. Inspect the high bits from most significant down, keeping only columns matching the prefix of $B/2$. After $i\ge1$ bits exactly $d/2^i$ columns survive. Read the $q$ low bits together only on the final $Pt$ survivors. The new index $r=u-B/2$ is now known there. Each $r$ names one complete block, without identifying the order of its $t$ columns. Choose the first $N$ blocks and, for $s>0$, any $s$ sites of block $N$.

## Spread the copied rows

In whole block $r$ take $y_r=r\bmod t$ and $i=\lfloor r/t\rfloor$. At each of its columns use
$$
             z_j=M[(0,y_r),j]\,f(i),\qquad
             f(i)=(-1)^{\sum_{\ell\ge0} i_{2\ell}i_{2\ell+1}},
$$
where $i_j$ denotes a binary digit. Give the last $s$ sites arbitrary signs.

By orthogonality, the whole block contributes zero in every inner row except $y_r$, and contributes $\sigma_{a,y_r}\sigma_{0,y_r}tW_B[a,b]f(i)$ there. For fixed $y$ the contributing blocks have $r=it+y$ in an initial interval $0\le i<h_y$, $h_y\le\lceil N/t\rceil$. In binary,
$$
             b=b_*\mathbin{\mathrm{XOR}}(B/2)
                 \mathbin{\mathrm{XOR}}(it)\mathbin{\mathrm{XOR}}y.
$$
All factors except a Walsh character of $i$ and $f(i)$ are common at that output, including both row signs.

Use the [paired-bit prefix estimate](rechoose.md#a-public-schedule-on-the-tail) with an explicit constant. In the binary decomposition of a prefix of length $h$, each set bit $j$ contributes an aligned interval of length $2^j$. The low bits vary freely. Summing each disjoint pair against any linear character gives magnitude two, and a possible single bit costs at most two. The high bits are fixed. The total modulus is at most
$$
                D(h)=\sum_{j:h_j=1}2^{\lceil j/2\rceil}\le3\sqrt h.
$$
Indeed $D$ reads the base-four digits with place values $2^i$. For $h=u4^n+v$ with $1\le u\le3$ and $0\le v<4^n$, use induction from $D(0)=0$ and $(u2^n+3\sqrt v)^2\le9h$ since $u+6\le9$.

Thus
$$
            P_{\rm raw}\le3t\sqrt{\lceil N/t\rceil}+s
                         \le (3\sqrt2+1)\sqrt k.
$$
The last step uses $t^2\lceil N/t\rceil\le k+t^2$ and $s<t$. Since $c\sqrt k=O(L^{-2})$, (1) applies. The proof uses only measured signs, labels common to all survivors up to translation, and the promised orthogonality.

## Price of the search

Write $p=\log_2 B-q\ge1$. Count the baseline row $(0,0)$ once at each ordinary column, and cache it. Copying costs $C=t(N-\lceil N/t\rceil)$ new entries since the blocks assigned to $y=0$ are already covered. The exact count beyond the paid anchor is
$$
 Q=2(d-1)+\sum_{i=1}^{p-1}d/2^i+qPt+C
   =3d-2+(q-2)Pt+C.                                                  \tag{3}
$$
Of these, $Q-(1+\log_2 B)k-C$ are outside $S$. Since $qPt=O(k\log d)=o(d)$ the full price including the anchor is $(4+o(1))d$. There are at most $p+2=O(\log\log d)$ batches after the anchor. The first two entries per ordinary site can be requested together.

For the same linear work in the [charged model](../kh-sprint-2026-12-19/h1/scan.md#statement), compact the survivor list each pass, accumulate the low bits by doubling, and append each survivor to the array for its $r$. Form $y_r$ by cycling a counter. The base-four phase takes $O(\log d)$ work even if recomputed at every selected site. All indexing uses ordinary word addresses. No hashing, sorting, dense output verification or circuit setup is required. The bound includes writing the mask and sites. It concerns the first decision, with the standard balanced size and constants of the walk, not forming all later packets.

For comparison, the unlabelled partition itself is determined by (2). For $t\ge2$ there are at least
$$
                  d!/\big((t!)^B B!\big)
$$
possible partitions even with a fixed all-ones anchor. Assign its block to zero and use unsigned Walsh inner tables with the anchor as column zero. The log count is at least $(d-B)\log_2 B-O(d)$ using $d!\ge(d/e)^d$. Hence recovering the partition costs $\Theta(d\log B)$ probes, with the upper bound from reading all the bits. Here $B\ge\sqrt d$ and $t=1$ is excluded since the singleton partition is public.

## What remains unknown

Only inner row zero and at most one further inner row are touched in any nonanchor block. For $t\ge4$, take each nonanchor $A_b$ to be $W_t$ with one negated column. The row sums are $t-2$ or $\pm2$, all nonzero. Flip the signs of **any** untouched inner rows independently. These flips preserve the entire transcript, the sites and the returned word. They give at least
$$
                     2^{(B-1)(t-1)-N}
$$
different full row-sum vectors. Indeed the public outer Walsh mixing of the private sums and the fixed row signs are invertible. Normalizing by the anchor leaves the same distinction. As $t\to\infty$ the exponent is $(1-o(1))d$.

Moreover, for $t\ge4$ and **any fixed nonzero** private vector, one can arrange that its product stays variable in every nonanchor block at one common transcript. Fix the layout, assign an unqueried inner row in each such block, and sign columns so that this row gives the absolute sum of the vector. Flipping it is invisible. The set of queried inner rows is independent of these column signs by (2). This refutes extraction of that fixed product from this one action by a direct width argument. It does not rule out reductions using further calls.

**Why the schedule matters.** If all $N$ whole blocks copied just inner row zero, any overall signs of the copied blocks would give a peak at least $t\sqrt N$ before the partial block. This follows by Parseval on the outer Walsh transform. Even after losing $s$ this can violate the necessary side of (1), for example at $d=2^{4m}$, $t=2^m$ for large $m$. Spreading over inner rows converts that factor of $\sqrt t$ into a constant.

## Reproduce the calculation

Run `python3 -B artifacts/hs-safe/hidden.py` from the repository root. The [replay](hidden.py) checks 1,048,576 Walsh prefixes and 159 small proxy widths. It compares every whole-block subtotal against the predicted signed prefix in absolute value. Full reads for this verification are separate from the selector. The demonstration uses a dictionary for the observed cells, without relying on its timing.

At $B=64$, $t=4$, proxy $k=53$, we have $N=13$, $s=1$, $P=16$. The first two bits keep relative labels 32 through 47. The first 13 whole blocks are assigned cyclically to the four rows. For instance blocks 32, 36, 40 and 44 use row zero with phases $+,+,+,-$. Their peak together is eight. The stages read 256 anchor cells and then 510, 128, 256 and 36 more. The 930 extra probes include 523 outside the selected sites. The full raw peak on the fixture is 13. Varying row one in two discarded and two selected blocks gives 16 distinct normalized all-ones products on exactly the same transcript. At row $(0,1)$ alone the five possible totals in the test are $-32,-24,-16,-8,0$.

The proxy widths test structure and accounting. At actual balanced widths $d=2^e$ for $e=128,256,512,1024$, the script checks the sufficient inequality with rational bounds for $\ln 2$ at $t=2$ and the largest allowed dyadic $t$. It does not materialize these large tables. No performance claim or unrestricted [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) conclusion follows from the replay.
