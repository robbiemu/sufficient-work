# Spending the reads on a shared partition

In the [exact sampling algorithm](sampler.md) a different split can be selected for every bucket. Here we use the **same** physical row on every bucket in a round. A few exceptional sites can spoil every answer on their own columns. We need only a partition on which the sign totals can be balanced. We never learn the representatives of the true classes.

## Noisy panels and a direct two-set conclusion

Let $n=r^2$ be dyadic, $r$ large. Each of two known panels is a set of $r$ distinct rows of a raw order-$n$ sign Hadamard, with any prescribed column signs per panel. They may be the two panels from [the heavy test](../../docs/hs-pair.md#next-investigation). Allow different hidden classes and defects in the two panels. In a panel prescribe one anchor row. Assume there are signs $\alpha_j$, latent sign patterns $u_g$ of length $r$ positive at the anchor, and classes $g(j)$, such that the ideal column is $\alpha_j u_{g(j)}$. For known integer $P\ge1$ bounded by a power of $\log n$, put $m=r/P$.

* Every class has size at least $m$. The patterns are pairwise at Hamming distance at least $r/P$.
* Up to $w$ columns may be arbitrary. In the remaining columns the actual signs differ from the ideal in at most $P$ places per column and $w$ places per row.

Use the explicit allowance
$$
   L=\lceil\log_2(4n)\rceil,\quad c=(4096P^2)^{-1},\quad
   R=\lceil 128 L^2/c\rceil .
$$
Take $\epsilon$ the greatest power of two at most $c/(1000L)$, and require $(R+3)w\le\epsilon^2m$. Thus $w$ can be $r$ divided by a fixed log power. Orthogonality concerns the **actual** rows.

In deterministic $\widetilde O(n)$ work including scalar reads, with no products granted, one can produce a full sign $z$ with, for each raw panel $A$,
$$
  \frac{\|A z\|}{\sqrt n}
          \le 2\sqrt2 P+\frac{2(R+2)w+4w}{\sqrt r}=o(\sqrt r).              \tag{1}
$$
This suffices for the two-set test. The same bound times $3/2$ holds for $\|A(x\odot z)\|/\sqrt n$ with one arbitrary real modulation $|x_j|\le1$ per panel, chosen before the mask. This is an absolute guarantee. A sparse modulation may have a much smaller uniform-sign mean.

## Keeping a class together through all steps

Work with one panel at a time. Normalize by **actual** anchor signs $\widehat\alpha_j$. Bucket the columns by observed normalized bits on the common splitting rows so far. The sampling probes by themselves do not split buckets. Call a column dirty if it is arbitrary or has an error on the anchor or any splitting row to date. For up to $R$ splits, the number $D_0$ of dirty columns is at most $(R+2)w\le\epsilon^2 m$. This is an analysis label only.

All clean members of a class are in one bucket, with at least $m-D_0\ge m/2$ such members. Ignore buckets smaller than $m/2$. Each other bucket contains at least one clean class, and at least $(1-2\epsilon^2)M$ of its $M$ columns are clean. For candidate row $i$ define
$$
             f_i(J)=1-\left|\frac{1}{M'}\sum_{j\in J\ {\rm clean}}u_{g(j),i}\right|,
$$
where $M'$ is its clean count. We use a list of rows of power-of-two size $q$.

* For $M<256r$, take all $q=r$ rows. If there are two or more clean classes the average $f_i$ is at least $1/(512P^2)=8c$, by the disagreeing-pair calculation in [the exact algorithm](sampler.md#find-a-useful-row-without-scanning-the-bucket). With one class it is zero.
* Group the larger buckets by dyadic size $U\le M<2U$, starting at $U=256r$. Within one such scale take the same first $q$ rows, rounding $64n/U$ up to a power of two. These exist and $q\le 256n/M$. On all actual normalized columns in the bucket the average imbalance is at most $1/8$ by orthogonality. Deleting dirty columns and correcting at most $w$ cells per row changes the mean by at most $2D_0/M+2w/M$. Thus the average $f_i$ is again at least $8c$, and there must be multiple clean classes.

### Estimate the mean before choosing the row

On any dyadic sublist of the chosen list we can estimate the average of $f_i(J)$ within $6\epsilon$ using $\widetilde O(M)$ work and reads.

Apply the [sampling lists](sampler.md#an-estimate-needed-for-the-sampling-lists) on bucket indices with min-entropy $\lfloor\log_2(m/2)\rfloor$ and error $\epsilon$. The length inequality there applies because $q\le512n/M$ and our min-entropy is at least $\frac12\log_2 n-O(\log\log n)$. If the sublist has at least $B=\lceil P/\epsilon\rceil$ positions, take every sampler address and also use its translates by $1,\ldots,B-1$ cyclically in the sublist. Conditional on each clean pattern and averaged over its clean columns and seeds, the positions are still within $\epsilon$ of uniform. **For every individual clean column and seed** at most $P$ of the $B$ readings can differ from the ideal, since the positions are distinct. Use the unnormalized signed totals of the exact sampling algorithm on all columns. The error is bounded by $2\epsilon$ from sampling the clean patterns, $2P/B$ from their flipped signs and $2D_0/M$ from adding back the dirty sites. For a shorter sublist just read its entire restriction, using $2D_0/M+2w/M$ as above.

Use the full selected list first. Declare buckets with estimated score at least $4c$ active. Thus the active buckets are exactly those with at least two clean classes. The same holds in later rounds with the corresponding clean sets. Ignore the small all-dirty buckets.

### Share the splitter

Count the small-size regime as one scale. Of at most $L$ scales, choose one maximizing $W=\sum_J M^2$ over its active buckets. Bisect its common list, retaining the half with larger estimated weighted average of $f_i(J)$, with weights $M^2/W$. The true weighted average loses at most $12\epsilon$ per bisection. The selected row then has weighted score at least $c$. Read it in full and update all buckets.

Consider the number of unordered pairs of currently clean columns of distinct types that share a bucket. At the start of the split it is at most $LW$. In each selected bucket the ideal row separates at least $(M')^2 f_i(J)/4\ge M^2 f_i(J)/16$ such pairs. Every one is separated by the observed row or loses a clean member. Either way it disappears from the potential. Thus the potential contracts by a factor at most $1-c/(16L)$. Since it starts below $n^2$, it reaches zero by $R$ splits. The use of the dirty-site budget up to this time is justified. When no active bucket remains, all clean classes correspond bijectively to buckets of size at least $m/2$. The work per round is $\widetilde O(n)$, since each column belongs to one bucket and the number of sublist estimates per bucket is at most $2L+1$. Sorting and exact count comparisons are included.

## Balancing without the patterns

Apply the [two-panel signed graph construction](classes.md#unrelated-groups-in-different-sets-of-rows) to the recovered buckets with weights $\widehat\alpha_j$ from each panel. Include small discarded sites using a dummy vertex on each side. Every significant bucket has signed subtotal of magnitude at most two, even though we do not know its clean sites. For real modulations replace the incidences by $\widehat\alpha_j x_j$. Pair them in order of nonincreasing absolute value at each vertex. Use the signs of the incidences for propagation, with a fixed choice at zero. Oppositely oriented pairs leave at most the absolute differences in magnitudes. Together with the possible last unpaired incidence these losses sum to at most one by the alternating series bound. For a frustrated cycle the last pair can first be treated as oppositely oriented and then corrected by an extra contribution of magnitude at most two. Choose each cycle reversal to balance just these extra contributions at the designated vertices, leaving at most two there. The other losses still sum to at most one per vertex. This yields magnitude at most three.

For either panel write $S_g$ for the entire weighted subtotal of the recovered bucket containing the clean members $C_g$ of type $g$, and write $b=2$ or $3$ for the corresponding bound. For analysis only form $v_j=\alpha_j S_g/|C_g|$ on $C_g$, zero elsewhere. Then
$$
        \|v\|^2\le b^2 \sum_g |C_g|^{-1}\le 2 b^2 P^2,
        \qquad \|v\|_\infty\le1
$$
for large $n$, using at most $n/m$ classes. In every actual row both $A v$ and $A(x\odot z)$ can be compared to $\sum_g u_g S_g$, taking $x=\mathbf1$ in the first version. The former loses at most $2w$ to flipped cells. The latter loses $2w$ on clean sites, at most $D_0$ on actual dirty entries and at most another $D_0$ in the sums $S_g$ for dirty sites. Thus
$$
      \frac{\|A(x\odot z)\|}{\sqrt n}\le
              \sqrt2 bP+\frac{2D_0+4w}{\sqrt r},
$$
by orthogonality applied to $v$. This proves the claim.

The correction term is necessary in the analysis. A single corrupted representative, duplicated as the prediction for its whole class, could bias many cells in one row. The proof uses only counts on clean members. It gives no method to reconstruct the exceptional cells or return exact products on the entire supplied table. All guarantees here concern the two sets of selected rows.
