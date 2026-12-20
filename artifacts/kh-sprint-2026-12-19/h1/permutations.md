# Almost all column-label bits are needed even to return one mask

**Claim.** Let $d=2^K$ and identify $G=\mathbb F_2^K$ with the integers $0,\dots,d-1$ in binary. Fix one positive bank row
$$
 x_i=1+i/d.
$$
Give the algorithm the row labels, this bank, and adaptive scalar sign access to
$$
 A[t,i]=(-1)^{t\cdot\pi(i)}
$$
for an unknown permutation $\pi$ of $G$ fixing zero. Require the [H1 peak](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for every such permutation. Every deterministic selector uses at least
$$
 dK-O(d)
$$
probes with probability $1-O(d^{-2})$ under a uniform such permutation, including preprocessing. Computation and the number of rounds may be unrestricted. Reading $K$ basis rows determines every label and then [Walsh selection](../../../records/73193263-8646-4757-b4e3-57aab9e79b51.md) suffices. Thus the leading probe constant for this class is one. This result complements [the direct rank bound](adaptive.md), which applies even on the specific identity transcript. We do not prove the leading constant on that transcript. Neither lower bound rules out $\widetilde O(d)$ time.

The proof uses three facts. A transcript defines a separate affine set for each physical column. All perfect matchings of the allowed column-label pairs must succeed with the same mask. Finally, a typical hidden permutation sends every short interval into a set meeting every large affine set sparsely. The first two facts impose a constraint on short walks in the graph of matchings. The third makes that constraint expensive in bits.

## 1. A simultaneous dispersion property

For each physical column $i$ take $I_i$ to be all physical indices within ordinary integer distance $4K^2d^{3/4}$ of $i$. With probability $1-O(d^{-2})$ a uniform permutation $\pi$ fixing zero satisfies for all $i$ and all nonempty affine sets $C\subseteq G$ of size $n=2^r$
$$
 |C\cap \pi(I_i)| \ \le\ 1+\lceil64(r+1)+n d^{-1/8}\rceil. \tag{1}
$$
Indeed $|I_i|\le d^{4/5}$ for large $K$. Remove the fixed zero at a cost of one. For $t=\lceil64(r+1)+n d^{-1/8}\rceil\le n$ the probability of at least $t$ remaining hits is at most
$$
 \binom nt (|I_i|/(d-1))^t \le (2e\,d^{-3/40})^t.
$$
For specified distinct nonzero labels their preimages are sampled without replacement, giving the first inequality by a union bound. Larger $t$ is immediate. For large $K$ the bound is at most $d^{-t/16}$. There are at most $d^{r+1}$ flats at dimension $r$, by choosing an offset and $r$ generators. Including the $d$ intervals, summing $d^{r+2-4(r+1)}$ over $r$ gives $O(d^{-2})$. In particular (1) holds irrespective of how the probes will be chosen.

## 2. The common mask gives potentials on allowed edges

Fix any terminating transcript reached by at least one permutation satisfying (1). Use one such permutation $\pi$ as reference in the rest of this transcript. Write $C_i$ for all labels satisfying the probes in column $i$, with $C_0=\{0\}$. These are nonempty affine sets, of sizes $n_i$. Every perfect matching $\sigma$ with $\sigma(i)\in C_i$ gives exactly the same answers and hence exactly the same transcript and mask $s$, by determinism. This includes matchings failing (1). Put $a_i=s_i x_i$, $\chi_t(y)=(-1)^{t\cdot y}$ and $\lambda=\sqrt{2\ln(4d)}$. Therefore
$$
 -T\le\sum_i a_i\chi_t(\sigma(i))\le T,\qquad T=2\lambda\sqrt d
$$
for every such matching and every row $t$.

For each fixed $t$, write $c_{iy}=a_i\chi_t(y)$ on allowed edges and take a maximum-weight matching $\mu$ among the perfect matchings. There exist potentials $u_i(t),v_y(t)$ with
$$
 u_i(t)+v_y(t)\ge c_{iy},\qquad
 u_i(t)+v_{\mu(i)}(t)=c_{i,\mu(i)}.
$$
This is assignment duality. To see it directly, put an arc $i\to j$ of weight $c_{i,\mu(j)}-c_{i,\mu(i)}$ whenever $\mu(j)\in C_i$. A positive cycle would improve the matching. Let $v_{\mu(j)}(t)$ be the maximum weight of a walk ending at $j$, allowing any start and the empty walk. Removing cycles shows this is finite and attained. Extending a walk gives the inequalities with $u_i(t)=c_{i,\mu(i)}-v_{\mu(i)}(t)$.

Average the nonnegative edge slack over all $t$ to get $e_{iy}$. On *each* perfect matching $\sigma$, $\sum_i e_{i,\sigma(i)}\le 2T$ by subtraction of its score from the optimal score at each $t$. Take the Walsh coefficients of $u_i,v_y$ as functions of $t$, with uniform averaging, obtaining vectors $U_i,V_y$ indexed by labels. Every coefficient of the slack has absolute value at most its mean, so
$$
 \|U_i+V_y-a_i\mathbf e_y\|_\infty\le e_{iy}
$$
where $\mathbf e_y$ is the coordinate vector at $y$. All witnesses and tie choices can be fixed once for the transcript. This is a counting proof, with no demand for an efficient decoder of these potentials.

## 3. Endpoints restrict the next labels

Route a matching $\sigma$ as the permutation of physical sites $i\to j=\pi^{-1}(\sigma(i))$. Put $\tau=d^{-1/4}$. Call a transition good if both $e_{i,\pi(j)}$ and $e_{j,\pi(j)}$ are at most $\tau$. Each routing contains at most $4T/\tau$ bad transitions, since it uses every target once and the reference is also a matching. On every good transition,
$$
 \|U_i-U_j-(a_i-a_j)\mathbf e_{\pi(j)}\|_\infty\le2\tau. \tag{2}
$$

Consider a walk of at most $K$ good transitions from $p$ to $q$, and write $D=U_p-U_q$. Call $i\to j$ far if $j\notin I_i$. Then $|a_i-a_j|\ge |i-j|/d>4K^2\tau$ even for opposite signs. Every far target lies in the following endpoint set of size at most $K$
$$
 \{j: |D_{\pi(j)}|>2K\tau\}. \tag{3}
$$
Indeed summing (2) telescopes. Outside the visited targets, the error in each coordinate is at most $2K\tau$. For a return to any target $j$, sum (2) just from the preceding visit to $j$ through this return. The net difference is zero, and in coordinate $\pi(j)$ the sole main term is from the last transition. Hence **each return** has $|a_i-a_j|\le2K\tau$. A far transition must be a first visit. In that coordinate its contribution dominates all later return terms and the total telescoping error, since $(K-1)2K\tau+2K\tau=2K^2\tau$. This proves (3), also for walks with repetitions.

**The next far target is unique if it exists.** Consider all good continuations from the current site $i$ to the specified endpoint $q$ with the given remaining length. Suppose two could start with far transitions to different $j,k$. The continuation via $j$ forces $|(U_i-U_q)_{\pi(j)}|>2K\tau$. Consequently the continuation via $k$ must also visit $j$, since an unvisited target has coefficient at most $2K\tau$. Stop that walk at its first visit to $j$. This shorter walk starts with a far transition to $k$, so $|(U_i-U_j)_{\pi(k)}|>2K\tau$. But the single good edge $i\to j$ bounds that coefficient by $2\tau$ by (2), a contradiction.

The decoder can enumerate good continuations, retaining at most one possible far next site. The near targets number at most $|\pi(I_i)\cap C_i|$. Thus the union of the two lists has size at most
$$
 b_i=2+\lceil64(r_i+1)+n_i d^{-1/8}\rceil
     \le132\,n_i^{7/8},\qquad r_i=\log_2 n_i .
$$
Use $n_i\le d$ and $r_i+1\le2\cdot2^{7r_i/8}$. This step and the dimension-dependent union bound in (1) avoid paying $\log K$ bits at every site.

## 4. Count whole layers of walks

Let $N$ be the number of perfect matchings at this transcript. Take **any ordered sequence of $K$ such matchings**. Route one after another, starting a walker at each physical site. At each step every site is occupied exactly once because the layer is a permutation. At most $4KT/\tau$ walkers ever see a bad transition.

Encode the sequence by first giving the endpoint of each walker and one bit per walker indicating whether its whole walk was good. This costs $d(K+1)$ bits. Next encode all successive layers in fixed walker order. For a good walker at $i$, give the index of its next site in the union of the two next-site lists above, using at most $\lceil\log_2 b_i\rceil$ bits. For each other walker give the site directly in $K$ bits. Decoding keeps track of the current sites, so the lengths are determined. This is injective and prefix-free, or one can pad to the common upper bound. Thus
$$
 K\log_2 N\le d(K+1)+K\sum_i\lceil\log_2 b_i\rceil+
                  K^2(4KT/\tau).
$$
The last term divided by $K$ is $O(K^2\lambda d^{3/4})=o(d)$. It follows that with $S=\sum_i\log_2 n_i$,
$$
 \log_2 N\le (7/8) S + 12d\quad\text{for all sufficiently large }d. \tag{4}
$$

## 5. Return to the decision tree

For a fixed bank, the Cartesian products $\prod_i C_i$ of different terminating transcripts are disjoint even among non-injective label assignments. Two transcripts first diverge on a single answer, and the same physical labeling cannot give both values. Thus $\sum_{\rm transcripts}2^S\le d^d$. Each probe is one binary linear equation in the label of one column, so a transcript with $q$ probes has $S\ge(d-1)K-q$, allowing the implicit zero column.

Among transcripts containing a reference satisfying (1) with $S\ge256d$, (4) gives $N\le2^{S-S/16}$. Together they account for at most $d^d 2^{-16d}$ permutations. This is an exponentially small fraction of $(d-1)!$ since $d!\ge(d/e)^d$. Transcripts without such a reference cover only atypical permutations. Thus except with probability $O(d^{-2})$ we have $S<256d$ and $q>(d-1)K-256d$. This proves the claim.

## The linear gap cannot be dropped

For this class even exact permutation recovery can save a linear number of reads. Read the $K$ basis bits in order. At level $j=1,\ldots,K$ group columns by their $j-1$ known bits. In each of the $2^{j-1}$ groups exactly half the next bits are one. Infer the last bit by counting after inspecting the others. In the all-zero prefix group, also omit column zero, whose value is known, and infer a different member. Each group has at least two members. This takes at most $d-2^{j-1}-1$ probes at level $j$. The total is $dK-d+1-K$, with $O(dK)$ work using lists of columns. In particular a lower bound of $dK-o(d)$ would fail.

## What the argument needs

For a supplied permutation, the access problem is absent. For arbitrary queries mixing columns the separate affine sets need not exist. For an algorithm allowed to fail on some permutations, an individual transcript can contain wrong matchings, breaking the score bound used for duality. No claim about outputting the hidden labels follows from the lower bound on reads. For example the direct sign choice can remain valid after interchanging close amplitudes.

Run `python3 -B permutations_check.py` here for exact small checks of duality, walk decoding, the first-visit argument, dispersion counts, the partition into transcripts and the prefix algorithm. At order eight all 5,040 permutations pass even with one common mask with only its first sign negative. This checks the small instances without claiming that the large-order obstruction is already visible there. The separate eight-site synthetic test exercises far transitions and returns.
