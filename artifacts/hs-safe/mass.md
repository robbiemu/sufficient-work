# Charge the total absolute mass across scales

For a fixed nonzero real input $x$ and a raw sign Hadamard $A$ of dyadic order $d$, write $Q_x(d)$ for the worst-case deterministic scalar depth of producing a sign mask $z$ with $\|A(x\odot z)\|_\infty\le\Lambda$. Take depth $+\infty$ if no correct selector exists at the chosen allowance. Normalize $\|x\|_2=1$ and allow any $\Lambda\ge1$. Let $F(v)=\log_2^2 v/\log_2\log_2 v$ at large $v$.

**Result for support at most half.** Put $G=\|x\|_1/\Lambda$.

* $G\le1$ needs no reads. If $G>1$, at least $(1-1/G)d/4$ reads are necessary.
* If $G\to\infty$, the lower bound is $\Omega(dF(G))$. The entries need not be comparable, or even repeat.
* More quantitatively, let $P(t,t,M)$ denote the worst deterministic depth of an exact product with integer coefficients bounded by $M\ge1$ on arbitrary order-$t$ sign Hadamards. For $t\ge2$ dyadic, $J=1+\log_2 t$ and $\ell=\lceil\log_2(2tM+1)\rceil$,
$$
 G\ge 2^{16}t J\ell
 \quad\Longrightarrow\quad
 Q_x(d)\ge \frac{d}{1024t J\ell}\,P(t,t,M).                            \tag{1}
$$

All read counts include setup. Computation between probes is free. This combines Pro's idea of spreading one active column through many private slices with [repeated alignment](align.md). Equal packet widths favor a single magnitude band. Here larger magnitudes use proportionally larger packets. The [quantile bound](../hs-transcripts/levels.md) and Pro's small-energy argument start from one level.

At the HS peak and on any such inputs with $G\ge d^\gamma$ for fixed $\gamma>0$, cheap signing at every large dyadic order would give near-linear probes for exact polynomially bounded integer products at every dyadic order. For each desired $t$ take $d$ polynomially larger to meet (1). A hypothesis only on a subsequence only gives the bounds for corresponding smaller orders with $\log d=O(\log t)$ satisfying (1), e.g. dyadic floors of $d^{\gamma/2}$.

## Unequal dyadic blocks

A dyadic block of $Wt$ inputs uses $t$ packets of length $W$. Apply raw Walsh to each packet, then for each Walsh output index $w$ apply a private arbitrary order-$t$ Hadamard $A_w$ across the $t$ packets. Each physical entry of the block is one sign of $A_w$ times a public sign. The result is a raw Hadamard by scaled orthogonality. Its rows are indexed by $w$ and a row position $y$ in $[t]$.

Use any dyadic block sizes summing to at most $d$, all multiples of $t$. Pad to $d$ with public blocks of size $t$. Merge equal sizes from smallest upwards by
$$
                       (C,D)\longmapsto\begin{pmatrix} C&D\\ C&-D\end{pmatrix},
$$
matching row positions $y$. This is always possible since at size less than $d$ the number of smallest remaining blocks is even. The result is a raw Hadamard. In each final row every original block supplies exactly one of its output rows with a known sign. A particular output of a block of size $Wt$ participates in exactly $d/(Wt)$ final rows, all at the same $y$.

Each scalar read touches at most one private table. At a fixed history the surviving choices factor by private table. For every returned mask, in each final row the widths of the possible contributions **add** even with the public signs. Their sum is at most $2\Lambda$. Summing over the $d/t$ rows at position $y$ gives
$$
          \sum_{\text{blocks }l,\,w}\frac{d}{W_l t}\,
                 \operatorname{width}_{lw}(y)\ \le\ 2\Lambda d/t.       \tag{2}
$$
Here the width belongs to the true input after the mask and packet transforms. All signs of the original input can be absorbed into the mask throughout.

## The first nonzero cost

Put $A_*=\|x\|_1$ and $t=1$. For each nonzero magnitude $a$ use one packet starting with that entry and otherwise zero, of width
$$
                 W=\max(1,\operatorname{pow2floor}(d a/(2A_*))),
$$
where the dyadic floor is the greatest power of two at most its argument. These packets fit since the active count is at most $d/2$. Give every Walsh output its own independent private sign. Before any probes the sum of half-widths in (2), divided by $d$, is $A_*$. A read removes at most $a/W\le 4A_*/d$, proving the claimed cost above the threshold.

Even with **arbitrary support**, let $\xi=1-1/G>0$. If $\xi d\ge4$, reserve the smallest $m=\lfloor \xi d/2\rfloor$ values as fillers and give every other entry a packet of width $\max(1,\operatorname{pow2floor}(m a/A_*))$, using width one at zero. These widths fit. With any signs the average absolute Walsh output in a packet is at least $a$ by its first coordinate. Thus initial half-widths for the eventual mask sum, after division by $d$, to at least $(1-m/d)A_*$. Each queried output removes at most $a/W$ plus the largest filler magnitude, at most $2A_*/m+2A_*/d\le 10A_*/(\xi d)$. The filler bound follows since at least $d-m$ magnitudes are as large. This gives at least $\xi^2 d/20$ probes. For $\xi d<4$ at least one probe is needed, since column signs can align an entire row with any public mask when $G>1$.

## A packing that tolerates nonzero fillers

More generally take a collection of at most $d/2$ highs with total absolute mass $A_*$ and minimum magnitude at least $b_0\ge A_*/d$. A disjoint pool of $d/2$ fillers has squared mass $\tau^2$. First we prove the following version with **all selected highs at least $b_0$**. In the half-support application we will discard entries below $A_*/d$ before packing, keeping $A_*$ as the original mass.

Assume $A_*\ge 2^{12}t\Lambda$. Keep the largest at most $d/16$ eligible highs. Even if up to half the original mass was discarded before this step, the retained mass is at least $A_*/16$, by averaging. Divide the descending list into consecutive groups of $t$ and discard the incomplete group. For a complete group of minimum $a$ and range $l$, discard it if $tl>a/8$. The loss, including the incomplete group, is at most $12t$.

Indeed, groups above or crossing $1/t$ have at most $t^2+t$ entries altogether by $\|x\|_2=1$, so their total mass is at most $2t$. For discarded groups entirely below $1/t$, each mass is at most $t(a+l)\le 9t^2 l$, and the ranges are disjoint up to endpoints, summing to at most $1/t$. An incomplete group below that cutoff costs at most one. Thus at least $A_*/32$ mass survives and $\sum_l t a_l\ge A_*/64$.

For group $l$ use
$$
 W_l=\max(1,\operatorname{pow2floor}(d a_l/(4A_*))),\qquad
             d a_l/(8A_*)\le W_l\le d a_l/A_* .
$$
The total volume $\sum_l tW_l$ lies between $d/512$ and $5d/16$, using the number of selected highs for the rounding up to one. There are $N=\sum_l W_l\ge d/(512t)$ independent private slices.

For any prescribed $S\subseteq[t]$, in each block put one group entry at position zero in every packet indexed by $S$. Fill all remaining seats in these blocks from the filler pool. This fits even if $S$ is empty. Put all unused values in public blocks and permute columns back to the original physical input. At each slice of block $l$, the input after the public Walsh transform is
$$
                   a_l u_l+e_{lw}+f_{lw},
$$
where $u_l$ is supported exactly on $S$ with entries there equal to signs. It is the **same for all $w$**. The high-level error has $\|e_{lw}\|_1\le a_l/8$. If $\tau_l^2$ denotes the squared filler mass used in the block, Parseval and Cauchy–Schwarz give $\sum_w\|f_{lw}\|_1^2\le tW_l\tau_l^2$. At most $16td\tau^2/(A_* b_0)$ slices have $\|f_{lw}\|_1>a_l/4$, since $W_l/a_l^2\le d/(A_* b_0)$.

At any other slice a varying row of the exact signed product $A_{lw}u_l$ has integer range at least two. Its true width is at least $2a_l-2(a_l/8+a_l/4)>a_l$. By (2) and $d a_l/W_l\ge A_*$, at most $2\Lambda d/A_*$ such slices vary **at any one $y$**.

Thus if $A_*\ge 2^{12}t^2\Lambda$ and $2^{18}t^2\tau^2\le A_* b_0$, at least $d/(1024t)$ slices have the entire signed product fixed. Use the [remaining-depth adversary](align.md#what-one-call-already-implies) for the signed product on $S$ in each slice. Each fixed product has paid its full price. Taking a half and invoking the [spine bound](../hs-transcripts/spine.md) gives $\Omega(dF(t))$. For half-supported $x$ take the largest dyadic $t\le\sqrt{G/2^{12}}$ when $G\to\infty$. This proves the absolute-mass estimate.

## Keeping the stronger transfer

Require $A_*/\Lambda\ge2^{16}tJ\ell$ in terms of the selected high mass, which equals $\|x\|_1$ in (1). Use the same packed volumes at every call. Independently permute the row positions of each private slice before the merges. In a pass of $\ell$ calls keep those permutations fixed. In each block start with the same fixed integer input $v$ for $P(t,t,M)$, activate its odd entries and perform the [signed-digit recurrence](align.md#one-pass) from each returned word. The active set may change from block to block. This is feasible since all slices *of a given block* use the same word and hence have the same next set. Unneeded group entries occupy public seats.

First suppose $\tau=0$. At a fixed $y$, at most $2\ell\Lambda d/A_*$ slices still vary on the target product after a pass. At the start of each pass place the unresolved rows of each retained slice in a common prefix of length $k$, starting with $k=t$. Lose at most $4\ell\Lambda d/A_*$ slices per pass by discarding those still having more than $k/2$ unresolved rows, and halve $k$. The $J$ passes lose at most $d/(16384t)$ slices at the threshold in (1). Even with nonzero fillers one can discard all slices exceeding the filler allowance in any call. This costs at most another $d/(16384t)$ slices if
$$
                    2^{18}J\ell t^2\tau^2\le A_* b_0 .
$$
Discarded slices can still contribute to future masks. Each surviving slice is fully solved on the original fixed target. The [direct sum adversary](align.md#repeat-on-the-unresolved-rows) for that target thus proves (1), since at least $d/(1024t)$ slices remain. All the public rearrangements can depend on earlier transcripts without joining private families.

## A slowly decaying input and a dense bank

Take $x_j=c/j$ on $1\le j\le d/2$, zero elsewhere, with $c$ making the norm one. At the one-input threshold $\Lambda=\sqrt{2\ln(4d)}$, every $s x_s/\Lambda\le c/\Lambda$ tends to zero. Yet $G=\Theta(\sqrt{\ln d})$. Hence signing this particular input costs $\Omega(d(\log\log d)^2/\log\log\log d)$ probes. The bound applies even though no single dyadic magnitude band alone exhausts the peak allowance.

For a bank of normalized inputs $u_i$ any nonzero $x=\sum c_i u_i$ inherits allowance $\Lambda\sum_i |c_i|$ before unit normalization. Thus in the half-supported result one may use $G=\|x\|_1/(\Lambda\sum_i |c_i|)$. For example add and subtract the same half-supported unit harmonic vector from a unit vector on the complementary half with no zeros there. After division by $\sqrt2$ the two inputs are dense and normalized, and their difference recovers the harmonic vector at allowance $\sqrt2\Lambda$. For two flat vectors differing in sign on $k\le d/2$ sites the ratio is $k/(\Lambda\sqrt d)$ instead. At $k\asymp d^{3/4}$ this also pays $\Omega(dF(d))$, with no lower bound claimed for either member alone.

The result above does not yield a super-near-linear lower bound. At the opposite extreme the first part of the proof does not distinguish $G=1+o(1)$ sharply, and the integral-product implication uses free computation to recognize surviving row values.
