# Learning both hidden repetitions of a sign Hadamard

Let $N=rn$ with $r\ge n$ and $r,n$ powers of two. Start with an **unknown** order-$n$ sign Hadamard, repeat every row and column $r$ times, and apply arbitrary signed permutations on both physical axes. Only $r,n$ and scalar sign access to this $N$ by $N$ table are supplied.

**Claim.** A deterministic algorithm recovers both partitions into the $n$ types on each axis, the two physical sign vectors and an order-$n$ sign table giving the observed matrix, using $\widetilde O(N)$ probes and charged work. For different uniform multiplicities $r_R,r_C$ the bound becomes $\widetilde O(nr_R+nr_C+n^2)$ as detailed below. The signs and table are one choice up to the obvious relabeling and sign freedoms. This assumes the promise and gives no test of the promise.

Write $M$ for the observed table. Read the first row and first column, and use
$$
 B_{ij}=M_{ij}M_{i1}M_{1j}M_{11}.
$$
This costs $O(N)$ plus constant work per later probe. All copies of each type now agree, and the two sets of $n$ distinct patterns are still orthogonal, both on the full opposite axis and on a transversal of that axis. At the end, use row signs $M_{i1}$ and column signs $M_{1j}M_{11}$. We work with $B$ throughout.

## A partition from any list of distinct witnesses

Suppose we know $m\ge1$ physical rows of distinct types. We can partition all columns into bins of whole types in $\widetilde O(N)$ work. Every terminal bin of $k$ types, hence $kr$ physical columns, satisfies
$$
 k\le\frac98\,\frac{n}{m}.
 \tag{1}
$$
Moreover, if $b_i$ is the mean of the signs in that bin on witness row $i$, then
$$
 \frac1m\sum_{i=1}^m |b_i|>\frac{31}{32}.
 \tag{2}
$$
The same procedure works in the other orientation.

At a node of $k\ge2$ types the number $k$ is known from its physical size. The $k$ columns on a full row transversal are orthogonal, so $\sum_{i=1}^m b_i^2\le n/k$. Take the first
$$
 s=\min\{m,2^{\lceil\log_2(4n/k)\rceil}\}
$$
witnesses. Pad this list to the next power of two $t$ with dummy witnesses always returning $+1$. Thus $s\le t\le8n/k$.

Use the halving schedule of [the repeated-string sampler](../h-geometry/sampler.md) to return an entry whose absolute mean exceeds the padded list average of absolute means by at most $1/128$. For clarity, with $L=\lceil\log_2(2N)\rceil$ take accuracy $\epsilon=1/(512L)$ and failure $\delta=\epsilon/(2k)$, rounding down dyadically. On the current list of $u$ positions use the Xun–Zuckerman sampler with parameter $1/2$ as in that note. Its seed count is $O(u\delta^{-3/2})$. Pad the $kr$ physical column indices in binary. Use initial bits when the seed is shorter and every suffix when it is longer. Each hidden type occupies at least $1/(2k)$ of the padded cube. For each subset of list positions at most an $\epsilon$ fraction of the strings of this type violate the sampler tolerance. Thus the pooled distribution for each type is within $2\epsilon$ of uniform in total variation. This applies to each subset separately, which suffices. In particular the absolute errors of the signed frequencies, measured against $b_i/u$ and summed over list positions, total at most $4\epsilon$. Keep the half with smaller sum of absolute estimated frequencies, with fixed ties. The true average absolute mean rises by at most $4\epsilon$, since its change is the difference of the two halves' absolute masses before rescaling. Repeat with a fresh schedule until one witness remains. The calculation needs no distinctness of the patterns restricted to the list.

Read that witness over the whole node, or take its known value for a dummy. If the absolute mean is at most $127/128$, split on its sign. Both children contain at least $k/256$ types. Otherwise stop. In this latter case the padded average exceeds $63/64$. A proper prefix $s<m$ would have no padding and average at most $\sqrt{n/(ks)}\le1/2$, so we used all $m$ witnesses. Removing the padding at most doubles the deficit from one, proving (2). Cauchy–Schwarz and $\sum_i b_i^2\le n/k$ give $k<(32/31)^2 n/m$, which implies (1). At $k=1$ stop immediately, as both conclusions hold.

Each node costs
$$
 \widetilde O(kr+t k^{3/2})
   =\widetilde O(kr+n\sqrt{k})=\widetilde O(kr)
$$
including indexing and all sampler work, since $r\ge n$. The recursion has logarithmic depth. This proves the partition claim.

## Finding two distinct columns in one bin

Here we allow any specified list consisting of $a\ge2$ whole column types. One application costs $\widetilde O(N)$ work, regardless of $a$. Choose its first column as a reference. Take the first
$$
 v=\min\{N,2^{\lceil\log_2(8N/a)\rceil}\}
$$
physical rows, and read the reference on these rows.

Use the [one-sided schedule](grid.md#a-one-sided-schedule) based on the Ta-Shma–Umans–Zuckerman disperser, with $N$ left labels, threshold $r$, and $v$ right labels. We need only $3/4$ coverage. To make the size accounting explicit, start with the note's dyadic right side of size $v_0\ge r/\operatorname{polylog}(N)$. Truncate labels if $v\le v_0$ and use all extensions otherwise. This preserves $3/4$ coverage and gives degree $\widetilde O(1+v/r)$, with the same bound for enumerating a neighborhood. Use the physical indices of just the listed columns as left labels. Probe each column on its indicated rows and return it with the reference at the first mismatch. These are of different types. The total cost is
$$
 \widetilde O\big(v+ar(1+v/r)\big)=\widetilde O(N)
$$
because $v\le16N/a$.

If there were no mismatch, every type's $r$ copies together would show agreement with the reference on at least $3v/4$ rows. This is impossible for any different type when $v=N$. Otherwise let $b$ be the mean of the $a$ column patterns on all $N$ physical rows. Its inner product on the prefix with the reference would be at least $v/2$, so $\sum_{i\le v} b_i^2\ge v/4$. But $\sum_{i\le N}b_i^2=N/a\le v/8$ by orthogonality. This proves success.

## Growing the witness list

Start with one column witness. In each round let $\ell$ be the number of distinct column witnesses, exchanging the axes if necessary. The goal is to finish or obtain at least $9\ell/8$ distinct witnesses on one axis.

1. Apply the partition construction to the rows using these $\ell$ columns. Take one physical row per bin as a pivot, giving $q$ distinct row witnesses. By (1), $q\ge8\ell/9$. If $q=n$ finish. If $q\ge9\ell/8$ restart with these witnesses on the exchanged axes.
2. Otherwise apply the construction to the columns using these $q$ pivots. Again finish if there are $n$ bins and restart with one witness per bin if there are at least $9\ell/8$ bins.
3. Otherwise take any terminal column bin containing $k\ge2$ types. Read its entire restriction to all $q$ pivots. This costs $qkr\le9N/8$ by (1). Form the coordinatewise majority string there, using fixed ties. The mean fractional distance of the columns to this string is $(1-q^{-1}\sum_i|b_i|)/2<1/64$ by (2). Retain those within fractional distance $1/16$. More than $3/4$ of the types remain, including at least two, and this is still a list of whole types. Find two distinct columns $x,x'$ in it by the preceding procedure. They disagree on at most $q/8$ pivots.
4. Read $x,x'$ on all physical rows and refine the original row bins by the two signs. The row bins whose pivots disagree on the two columns contain in total at most
$$
 \frac{q}{8}\cdot\frac{9n}{8\ell}\le\frac{81n}{512}
$$
true row types. But $x,x'$ disagree on exactly $n/2$ row types. Thus over $n/3$ row types see disagreement **inside bins whose pivots see agreement**. Each such bin must split, even if just one type separates. By (1) on the original row bins, the refined count is at least
$$
 q+\frac{n/3}{9n/(8\ell)}
 \ \ge\ \left(\frac89+\frac8{27}\right)\ell
 \ >\ \frac98\ell .
$$
Take one witness per refined bin and exchange the axes.

All counts refer to unions of full types. Two positions in separate bins of the same partition cannot be copies, even when different nodes use different splitting coordinates. Each new round may discard all earlier partitions. There are $O(1+\log n)$ rounds. As soon as one axis has $n$ bins, its witnesses force singleton type bins on the other axis by (1). Reading one entry per pair of final witnesses costs $n^2\le N$. This completes the charged bound, with no search over latent labelings or large-register packing.

## Different uniform repetitions on the two axes

The same argument works for any positive dyadic repetition counts $r_R,r_C$, with $N_R=nr_R$ rows and $N_C=nr_C$ columns. It costs $\widetilde O(N_R+N_C+n^2)$ and therefore remains near-linear in the two physical lengths together when $\max(r_R,r_C)\ge n$.

* A node partitioning columns costs $\widetilde O(kr_C+n\sqrt k)\le\widetilde O(k(r_C+n))$. Summing at each depth gives $\widetilde O(N_C+n^2)$, and likewise $\widetilde O(N_R+n^2)$ for rows.
* To get two distinct columns, take the prefix with $N_R$ in place of $N$ in the formula for $v$ and in the orthogonality argument. Use $N_C$ left labels and threshold $r_C$ in the disperser. Its degree with extensions is $\widetilde O(1+v/r_C)$ even if $v>N_C$. The total is $\widetilde O(v+ar_C+av)=\widetilde O(N_R+N_C)$.
* Reading the chosen column bin on all pivots costs at most $9N_C/8$, and the two final column scans cost $2N_R$. Interchange the repetition counts along with the axes when restarting. The growth calculation counts true types and is unchanged.

## A small example and boundary

Take the order-eight Walsh table with rows and columns labeled by three bits and signs $(-1)^{i\cdot j}$, with each type repeated eight times. Suppose the two column witnesses are $000,100$. The two row bins are labeled by the first bit. Choose pivots $000,100$. On these pivots the columns $000,010$ coincide. On the full table they disagree whenever the second row bit is one. Refining by these columns therefore splits both row bins. The proof allows uneven splits and some disagreement already on the pivots.

The distinctness step is essential. Taking two arbitrary physical columns with identical pivot signatures can give two copies of $000$, producing no split at all. The proof also uses $r\ge n$ in charging every partition node and in reading the final order-$n$ table. The result concerns a repeated restriction. It does not locate such a restriction inside an arbitrary supplied Hadamard, nor does it settle HS.

Run `python3 -B artifacts/hs-pair/twosided.py` with assertions enabled for the [finite proxy](twosided.py). Seed 160173 uses orders $1,2,4,8,16,32$, with repetition pairs $(n,n),(n,2n),(2n,n),(n,1)$. The 192 trials check both partitions and exact reconstruction, with sign changes, permutations and switched Walsh examples. There were 55 direct row gains, 5 direct column gains and 320 gains by close pairs, including 96 with a proper prefix. The proxy uses exact means for halving and compares directly over the prefix. It tests the growth and reconstruction arguments, leaving the sampler, disperser and asymptotic cost to the proof.
