# From hidden row swaps to hidden signs on one output

The [fixed-batch example](shuffle.md#a-fixed-set-of-probes-can-miss-the-only-direction) changes just two rows of Walsh. Can the learner find a usable shift if it first reads the unit rows or even chooses a short sequence of rows adaptively? The answer can still require nearly quadratic work. A separate [mask lower bound](lines.md) also allows preliminary columns. This note gives the discovery argument and the small cases that separate the mechanisms.

## Hiding two possible shifts after row reads

Take the [binary class](shuffle.md) with at most two cuts, $d=2^n$, and $L$ at most polynomial in $n$. Give a deterministic algorithm zero anchors, all **row** units equal to the corresponding rows of Walsh, $L$ further adaptive whole rows and one final simultaneous batch. Producing any nonzero physical direction $v$ with $D_v=0$ requires
$$
 \Omega(d^2/(L+n+1)^2)
$$
last-batch probes for all sufficiently large $d$. Computation is free. The row-unit promise does not extend here to column units. Seeing all columns at unit indices could reveal a row transposition.

Answer the initial rows with ordinary Walsh. Use the notation and coordinate choices of [the line argument](lines.md#the-construction) up to the choice of $D,W$, retaining only the requirement that $D$ be injective on the observed rows $A$, including zero and the units. Write $K=L+n+1$, $P=2^p$ the first power at least $64K^2$, $N=d/P$. Thus $Y=(Dy,Wy)$ and physical columns are $x=D^\top a+W^\top l$, with $N$ possibilities for $l$. Let $v,w$ map to two distinct unit directions in the last block of $Y$.

Suppose the final batch has size $|Q|\le dN/64$. Choose $u$ with $u,u+v,u+w$ outside $A$ and with at most $N/8$ queries on the three rows in total. For uniform $u$ the first failure costs at most $3K/d$ and the expected number of queries is at most $3N/64$. There is a permutation $\pi$ of the $N$ labels, fixing zero, that sends all labels $l$ queried on those three rows to labels with both designated bits zero. There are $N/4$ such destinations. Choose $h$ with $h(Dy)=Wy$ on $A$. Start with
$$
 M(y,x)=y\cdot x+(Wy+h(Dy))\cdot(l+\pi(l)).
$$
The hidden column label is $(a,\pi(l))$, with one cut at $p$. Transpose either $u,u+v$ or $u,u+w$. At every queried position the two results coincide, since differences in those directions in $M$ are the corresponding bits of $\pi(l)$. The zero anchors persist. In the $v$ case the change adds
$$
 1_{\{u,u+v\}}(y)\,(Wv\cdot\pi(l)).
$$
Order the last coordinates so $v$ is the very last direction, reordering the dual labels in parallel. This is a legal second cut at $n-1$. The direction $v$ still works.

No other nonzero direction works. Take a column with $Wv\cdot\pi(l)=1$. The difference of the pair indicator under any shift outside $\{0,v\}$ has support four. It is nonconstant on at least one $D$-fiber, each of size $N>4$. The difference of $M$ there depends only on $Dy$, so it cannot remove this variation. The other completion has exactly $w$ by the same argument. This proves the bound, including for exact reconstruction. Both completions have the same peak for every mask.

## Three small cases

**A visible basis can still hide a swap.** Run `python3 -B artifacts/h-geometry/adapt.py`. At width 512 the physical unit rows are ordinary Walsh. The example uses a permutation that translates two suffix bits by a function of the middle label. It maps one tested column per middle label to the zero suffix. Swapping rows $(9,14)$ or $(9,49)$ leaves all eight tested columns unchanged throughout the table. The sole nonzero shifts are 7 and 56 respectively. Adding column 260 reveals the first swap. The script checks both Gram matrices and enumerates every shift. It illustrates one probe pattern.

**Independent changes can hurt the same mask.** Run `python3 -B artifacts/h-geometry/adapt_mask.py`. Use the same translation idea with one bit. Mix $B=512$ inner blocks of order 64 by an outer Walsh factor as in [the direct sum](amplification.md#the-direct-sum). The active set consists of positions 0 through 7 in each block. In every block the swap of inner rows 9 and 14 is invisible on the four indicated columns and the unit rows. The two inner rows differ on an odd number of active positions. All 256 signings in each block type therefore give a difference of magnitude at least two. At the physical row with outer index zero the sum ranges over an interval of width at least 1,024 between its extrema. The raw target is about 310.6935 on either side of zero. Thus for **every** global signing some completion fails. One explicit signing reaches peak 256 before the swaps, and the two extremal completions give $-512$ and $512$ at that row. The calculation uses factorization, with no dense global table.

**Independent target groups within a row.** Run `python3 -B artifacts/h-geometry/suffix.py`. This checks the mechanism of [equation (2)](lines.md#hiding-the-output-groups) with $d=512$, $P=4$, $R=32$. The permutation in this fixture preserves the two middle bits, and uses odd counts instead of requiring exactly one odd source label per target. Only the specified preliminary lines in the fixture are tested, with smaller parameters than in the proof. The 16 completions are Hadamard. They agree on the preliminary rows and columns and on all 128 further probes. Some of the latter answers differ from ordinary Walsh. The four group counts change from $(4,0,0,0)$ to $(3,1,1,1)$ for the sparse support. They are $(7,9,9,9)$ for the half. Enumerating the $2^{16}$ signs within each group gives minimum magnitude one on both indicators and $1/4$ for the perturbation with $q=4$. These counts verify the parity mechanism. The size does not force a peak violation.

The last replay includes a check from an alternative proof that kept the middle bits fixed. For a set $T$ and a list of independent uniform binary vectors let $N_j(x)$ count subset sums of the first $j$ vectors hitting $T$ after translation by $x$, with repetitions. For $\Phi_j$ the mean of $2^{N_j(x)}$ over $x$, the conditional expectation of $\Phi_{j+1}$ is $\Phi_j^2$ since $x$ and $x+g$ are independent when $x$ and the new vector $g$ are uniform. See [Jaber, Kumar and Zuckerman](https://arxiv.org/abs/2505.14061) and [Kumar](https://arxiv.org/abs/2610.34750) for linear occupancy estimates. The check covers all 256 subsets of a three-bit space and every pair of generators. Permuting the entire suffix in the written proof removes the need for a maximum-load estimate.
