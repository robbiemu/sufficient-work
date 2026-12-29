# Exact reconstruction at the probe cost of the mask

The [half-support lower bound](half.md) is sharp on its own family. In particular, a prescribed mask task on a family that admits a near-linear reconstruction and signing algorithm can require $\Theta(d(\log d)^{3/2})$ scalar probes. We give the upper bound on a larger class. It needs the digit layout, but none of the local matrices, their phases or their row permutations. This distinguishes the cost of *learning* the transform from that of executing its circuit.

## A local rule for many stages

Use raw signs and a given ordering of the digits of the row and column indices, with the same sizes $m_1,\ldots,m_s\ge2$ on both axes and product $d$. At stage $i$ apply an order-$m_i$ local sign Hadamard to digit $i$ independently on every line with other digits fixed. Local matrices on different lines can be completely different. The single path from column $x$ to row $y$ uses the matrix indexed by the spectator values $y_{<i},x_{>i}$. Write its entry as $L_i(y_{\le i},x_{\ge i})$. Thus the physical table $A$ has entries
$$
 A[y,x]=\prod_{i=1}^s L_i(y_{\le i},x_{\ge i}).
$$
The product of the normalized stages is orthogonal, so $A$ is a sign Hadamard. Full-axis signs can be absorbed into the first and last stages.

For each line sample the local matrix through the physical callback
$$
 F_i(y_{\le i},x_{\ge i})
 =A[(y_{\le i},0_{>i}),(0_{<i},x_{\ge i})] .
$$
It equals $L_i$ times a column sign from the preceding stages and a row sign from the later ones. Define the intermediate sign
$$
 E_i(y_{\le i},x_{>i})
 =A[(y_{\le i},0_{>i}),(0_{\le i},x_{>i})] .
$$
Then
$$
 A[y,x]=\left(\prod_{i=1}^s F_i(y_{\le i},x_{\ge i})\right)
         \left(\prod_{i=1}^{s-1} E_i(y_{\le i},x_{>i})\right).         \tag{1}
$$
Indeed in $F_i$ the local entry has a prefix multiplier from the earlier stages evaluated with zero earlier input and a suffix multiplier from later stages evaluated with zero later output. The latter suffix multiplier and the prefix multiplier of $F_{i+1}$ multiply to $E_i$. Both remaining end multipliers are one. All signs square to one. The $E_i$ are just entries of the $F_i$ at input digit zero.

Suppose arbitrary signed versions of the local matrices at stage $i$ admit exact recovery in $q_i$ probes per line, producing circuits of size $s_i$ per line. Equation (1) gives a circuit of size $O(\sum_i(d/m_i)(s_i+m_i))$ including wire signs, with at most $\sum_i(d/m_i)(q_i+m_i)$ probes including the intermediate signs. For a digit already supplied with a fast circuit one can obtain its extra signs from one row and one column of the callback and the corresponding entries of the known matrix. In the applications below the entries of known Walsh factors are cheap. Address generation costs at most a polynomial in $\log d$ per query. All local learning and circuit assembly count toward setup.

## Two local decoders

**A four-way tree of width $m=4^k$.** Use the [regular construction](rank-tail.md#a-tree-with-a-linear-statistic-bound) with arbitrary row permutations and row and column signs. Adapt the [binary tree fingerprint](../kh-sprint-2026-12-19/h1/tree.md) to four children. In each interval normalize a row by its first sign. Read the first columns of all four children, then continue only in the leftmost child. The normalized fingerprint distinguishes all local rows. Inductively, its part in the first child determines the matched tuple. Within a tuple the four patterns on the child anchors are the four rows of $J_4-2I_4$ up to common column signs and individual row signs. They are pairwise orthogonal and hence distinct after normalization.

Group the physical representatives by their first-child fingerprints. Within each group keep one representative and record the relative signs to it on the four child anchors for every other row. On the entire corresponding child interval the relative sign is constant because the child row is the same up to sign. The chosen list restricted to each child gives its rows up to signs and permutation. Recurse on all four children. At a leaf record its one entry. This costs $O(m(1+k)^2)$ reads and word operations using bit tries for grouping, since widths sum to $m$ per level and each fingerprint has length $O(1+k)$. The bottom-up circuit uses four signed child values per parent output and costs $O(m(1+k))$. The physical row order need not reveal any tuple.

**A grid of width $m=pq$ for powers of two $p,q$.** Let $(a_i,y_i)$ be unknown labels forming a permutation of the row pairs. Allow arbitrary signs in
$$
 D[i,(b,v)]=r_i c_{b,v}\eta_{b,y_i}\,W_p[a_i,b]\,W_q[y_i,v].
$$
Normalize by $R_i=D[i,(0,0)]$. At $b=0$ compare the normalized signs at each unit $v$ with those on row zero. This gives $z_i=y_i\oplus y_0$. Pick one representative $j(z)$ per recovered $z$. Within a class compare the normalized signs at unit $b$ and $v=0$ with those on its representative. This gives $u_i=a_i\oplus a_{j(z_i)}$. Read
$$
 K[z,b]=R_{j(z)}D[j(z),(b,0)],\qquad
 S[b,v]=D[0,(b,v)] D[0,(b,0)].
$$
Direct multiplication gives
$$
 D[i,(b,v)]=R_i K[z_i,b] W_p[u_i,b] W_q[z_i,v] S[b,v].
$$
The extra signs and two ordinary Walsh stages now suffice. Recovery, preparation and circuit size are $O(m(1+\log m))$ with short labels. Either radix can be one, permitting ordinary Walsh stages.

## Matching the lower bound

Use the precise sizes of [the signed construction](signed-lower.md#the-two-parties) and [the half support](half.md#padding-the-support-and-returning-only-a-mask). In order, the active block has a grid digit of width $W$, then $2r$ tree digits of width $n$, then a Walsh padding digit if necessary. In the inactive block take the public Walsh in this same layout, then mix on the doubling digit. Finally mix the independent blocks on the outer digit $B$. The inactive factors are known Walsh tables up to the callback signs. The active grids may even have unknown row permutations and unknown $\eta$. A public permutation of the columns just changes addresses.

Each large Walsh or grid digit costs $O(d(1+\log d))$ probes, and there are only constantly many. The tree digits together cost $O(dr(1+\log n)^2)=O(d(\log d)^{3/2})$. The same reasoning handles the positive integer variant without the first grid and doubling. The layout, labels of the digit positions and specified local types are furnished. No alphabet enumeration or recovery of the original private inputs is needed. The reconstructed circuit has size $O(d(1+\log d))$. The [charged circuit selector](../kh-sprint-2026-12-19/h1/circuit.md) therefore attains the HS peak in $\widetilde O(md)$ exact-real time including setup for any bank of size $m\ge1$, with no further raw table access. For the lower-bound bank this matches the probe order even though the algorithm learns the entire table. It does not give this probe or time upper bound for arbitrary Hadamards.

## Small checks

Run `python3 -B artifacts/h-geometry/routes.py`. The test constructs the original tables independently of the probe procedure, caches actual physical entries, then validates all $256^2$ entries per case without further probes. It tests the reconstruction identity and local decoders. The implementation returns entry evaluators for comparison.

| Local types in order | Distinct probes | Errors in (1) | Errors omitting intermediate signs |
| --- | ---: | ---: | ---: |
| Tree 256 | 6,784 | 0 | 0 |
| Grid $16\times16$ | 2,716 | 0 | 0 |
| Tree 16, tree 16 | 4,480 | 0 | 33,792 |
| Grid $4\times4$, tree 4, Walsh 4 | 2,848 | 0 | 30,592 |

For a minimal warning, use two Walsh digits of size two and negate the entire first stage. Both physical callbacks acquire a minus sign, so multiplying them alone cancels it. The intermediate sign puts it back. The [hidden affine case](flags.md) asks what can be recovered when even the binary coordinate system is missing.
