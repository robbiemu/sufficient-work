# Randomized learning for a growing area budget

Let $B$ be a sign Hadamard on $d=2^k$ rows within $Kd$ changes of some signed and permuted Walsh table. This time $1\le K\le d$ can grow. Take the ceiling if needed. Each probe is one sign. For $0<\delta\le1/2$ one can recover $B$ as a signed and permuted Walsh table plus a list of changed positions with probability at least $1-\delta$, at total cost
$$
 O\big(d(K+1)^3\,\mathrm{poly}(k+1)\log(1/\delta)\big).
$$
We cap the cost even on a failing run. On success the list has length $O(Kd(k+1)^2)$. The center returned may differ from the original witness. This gives efficient exact application on success for polylogarithmic $K$. It concerns learning a reusable transform. Random signs for one bank would already give a probabilistic peak guarantee. [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) requires deterministic selection on each input. See [the deterministic result](area.md) for a different tradeoff.

## First find coordinates

Here and in the rest of the proof a single trial should succeed with probability at least $3/4$. Put $h=k+12$. If $d<1000K h^2$, scan in full and use the ordinary Walsh table plus the observed list of differences. This fits the work and size budget $O(dK h^2)$ and avoids all small-order exceptions.

Otherwise sample $h$ rows and $h$ columns uniformly, independently with replacement. Read them in full. With probability at least $1-2d\,2^{1-h}$ both sets of hidden labels affinely span the binary space. Indeed conditioning on the first label, a nonzero linear form is constant on all $h$ samples with probability $2^{1-h}$. The chance of even one changed intersection is at most $h^2K/d$. The expected number of changed entries in the full sampled lines, counting repeats, is at most $2Kh$. With failure probability at most $1/100$ there are at most $200Kh$ of them by Markov.

Write the observed signs in bits. Dephase using the first sampled row and column. On the three good events the sampled intersection is exactly a product of the differences of true labels from their anchors, of binary rank $k$. Choose $k$ independent rows and columns there and denote the resulting nonsingular minor by $P$. As in [pivot reconstruction](probes.md), predict dephased bits by the two strips and $P^{-1}$, then undo the dephasing. For the clean center these factors give permutations of the two label spaces and one bit sign on either axis. On physical rows free of changes in the sampled columns the observed row labels and signs are exactly those ideal ones, including the anchor correction. Likewise on physical columns free of changes in the sampled rows. Replace duplicate labels by missing ones on each axis, keeping the signs. Since only the incorrect positions can cause duplicates, at most the same number of additional labels are replaced. Thus the predicted signed Walsh table is within $K'd$ of $B$ for $K'=(1+400h)K$. Abort a trial if the intersection after dephasing has rank different from $k$. The small-order full scan can return immediately, bypassing amplification. Label elimination and completion take $d\,\mathrm{poly}(k+1)$ operations.

Use these coordinates and signs to reduce to comparison with the ordinary $W$. Below, write $K$ for the known bound in these coordinates, increasing it to the above $K'$ when starting without a center. All further random choices are fresh.

## Estimate which rows changed and by how much

Put $D=(W-B)/2$, $t_i=|\operatorname{supp} D_{i,*}|$ and
$$
 c_i(p)=\langle W_{i,*},D_{p,*}\rangle
       =-\langle D_{i,*},B_{p,*}\rangle .
$$
The second formula follows from orthogonality. Thus $|c_i(p)|\le\min(t_i,t_p)$ and $\sum_p c_i(p)^2=d t_i$. For each $t_i>0$ the contribution to this sum from $|c_i(p)|<t_i/(2K)$ is at most $(t_i/(2K))\sum_p t_p\le dt_i/2$. Since $c_i(p)^2\le t_i t_p$, the remaining $p$ together hold at least $d/2$ changed cells. This is the step that gives even a one-cell row a substantial chance of being detected.

Use $N=2d(k+7)\ge 2d\ln(100d)$ independent uniform cell probes. Whenever one hits a change, read its full row $p$ and update $u_i=\max|c_i(p)|$ over the hits for all $i$ by one fast Walsh transform. Start at zero. A union bound gives
$$
 u_i\le t_i\le2K u_i\quad\text{for every }i
$$
except with probability $1/100$. The number of hits has expectation at most $NK/d$. Abort above $100NK/d$, costing another failure probability at most $1/100$. This uses $O(dK(k+1)^2)$ operations including the full-line transforms.

## Learn small rows before larger ones

Assume these estimates are valid. Declare all $u_i=0$ rows recovered as zero. Group the others by $w$, the least power of two at least $u_i$. Process increasing $w$. A group has at most $2Kd/w$ rows and each row in it has at most $s=2Kw$ nonzeros. At its start at most $2Kd/w$ rows are still unrecovered. We need measurements of the form
$$
 m_i(p)=\sum_j D_{ij}W_{pj}=-\sum_j B_{ij}D_{pj}.                           \tag{1}
$$
For a required $p$, use the stored list if row $p$ was already recovered, otherwise read it fully to get the list. Keep these sources for the whole group. For every target row $i$ use scalar probes of $B_{ij}$ on the support of that list to obtain (1). The cost of these probes must be counted even for a previously recovered source.

Let $q=2^b$ be the least power of two at least $4s$. If $q\ge d$ take every $p$ and invert the full Walsh transform for each target. Otherwise a repetition uses a random $b\times k$ binary matrix $H$ and a uniform $k$-bit offset $a$, all bits independent. Use
$$
 p=a+H^\top v+z,\qquad v\in\mathbb F_2^b,\quad z\in\{0,e_1,\ldots,e_k\}.
$$
A Walsh transform in $v$, divided by $q$, gives for each bucket $y$
$$
 b_{i,z}(y)=\sum_{j:Hj=y} D_{ij}(-1)^{(a+z)\cdot j}.
$$
No rank test on $H$ is needed. Where $|b_{i,0}|=1$, try to decode an index $j$ by the $k$ ratios $b_{i,e_\ell}/b_{i,0}=(-1)^{j_\ell}$. Discard invalid ratios or an index with $Hj\ne y$. Otherwise vote for $(j,b_{i,0}(-1)^{a\cdot j})$.

For a fixed target row and **any** index $j$, the probability another support index is in its bucket is at most $s/q\le1/4$, since the hash of a nonzero difference is uniform. If no other index is there, a true entry gets exactly its correct vote and an absent one gets none. Only the bucket of $j$ can vote for it, once per repetition. With $R=8(2k+7)\ge 8\ln(100d^2)$ independent repetitions the probability of at least half contaminated is at most $\exp(-R/8)$ by the bounded Bernoulli tail bound. Retain signed entries with more than $R/2$ votes. A union bound over $d^2$ indices gives failure at most $1/100$. This union can be taken on **ideal** measurements with true previous rows. By induction on groups the actual process agrees whenever all ideal majorities work. The algorithm stores only the votes received, without looping over absent indices.

### Work including the frequency panels

Condition on the valid estimates and analyze the ideal paths, without conditioning on isolation. Each frequency slot is marginally uniform because of $a$. Dependence within a repetition is harmless. Per slot, the expected cost of reading an unrecovered source is at most $2Kd/w$ scalar probes. The expected source length is at most $K$, so the expected cost of evaluating all products is at most $2K^2d/w$ probes. The number of slots in a group is $O(Kw(k+1)^2)$. The full-transform branch has $d\le q<8s$ slots, with the same averages exactly over all frequencies.

Frequency generation, cached source lists, scalar products, transforms, voting and sorted dictionaries add at most polynomial factors in $k+1$. In particular the number of slots times the number of target rows is $O(dK^2(k+1)^2)$ per group. There are at most $k+1$ groups. The expectation of the ideal work is $O(d(K+1)^3\mathrm{poly}(k+1))$. Cap each trial at 100 times a deterministic upper bound on this expectation, obtained by summing the displayed slot and target counts and allowing the full costs of the short-word loops. Equivalently cap the two variable probe totals at 100 times their respective upper expectations and bound the other loops by their fixed counts. Abort for a group larger than $2Kd/w$, malformed recovered entries or output lists with more than $Kd$ changes in the current coordinates. By Markov and the other failure bounds the remaining success probability exceeds $3/4$. Incorrect earlier groups can change later work but cannot invalidate a successful uncapped ideal path within these limits.

## Amplification without reading a dense table

Repeat independent trials $O(\log(1/\delta))$ times to get a strict majority of correct tables except with probability at most $\delta$, taking $8\lceil\log_2(1/\delta)\rceil+1$ trials. Compute the ceiling by doubling. Treat aborts as failures. Keep one candidate and a balance, replacing it at zero balance with the next outcome at balance one. On each further outcome increase the balance on agreement and decrease on disagreement. Cancelling pairs of unequal outcomes preserves any strict majority. Only linearly many comparisons in the number of trials are needed, with exact counters as in the [arithmetic model](scan.md#statement). They can be made deterministically even if the recovered permutations differ.

In bits the sum of the two signed Walsh predictions has the form $XY^\top$ with width at most $2k+4$, including sign columns. Compare it with the sparse binary table $S$ given by the symmetric difference of the two correction lists. Sort rows by increasing size of $S_{i,*}$. Greedily take independent rows of $X$ in that order. For each such row compute the entire predicted row directly and check it against its sparse list. Each remaining row is a combination of earlier basis rows, whose lists are **no longer** than the current list. Form their binary sum by merging sorted lists, and compare. The cost is $O((d+|\operatorname{supp}S|)\mathrm{poly}(k+1))$. The length cap handles incorrect candidates. Hence repetition increases total cost by only the stated factor.

On success there is an explicit circuit with Walsh butterflies and sparse corrections, so the [deterministic selector conditional on that circuit](circuit.md) applies. The learning stage is randomized. Even a failure probability as small as $d^{-100}$ would not remove that distinction.

## Finite tests

Run `python3 -B sparse_trade.py`. The [seeded replay](sparse_trade.py) starts with the known center. It uses seed 20261219, up to $4K^2 k$ sample hits or $8dK^2 k$ draws, and eleven hashes per sparse group. These are finite test settings. The script checks true row degrees and all recovered entries in a separate dense harness.

| Case | Area | Calls | Distinct addresses | Nonisolated element trials |
| --- | ---: | ---: | ---: | ---: |
| Order 1,024 with one balanced switch | 1,024 | 146,457 | 70,693 | 0 of 11,264 |
| Order 1,024 with two nested row sets | 2,048 | 1,102,904 | 326,009 | 768 of 8,448 in the first group |
| Order 256 with one switch and a negated row | 496 | 74,775 | 21,752 | 248 of 2,728 |

In the second case, previously recovered rows provided 12,288 nonzero products to the next group. In the third, 31 such products enter direct inversion. The nested case used more calls than a dense scan. These checks establish agreement for the fixed draws, without running the general probability schedule, hidden-center initialization or amplification.
