# Finding large affine regions with holes

The [earlier cover](../hs-pair/cover.md) uses affine flats **contained** in a supplied set of points. Here the target is an ambient affine space on which many points are present. Missing points can be arbitrary subject to a Fourier condition. In particular, a point of interest could be alone in one slice of this space. The proof will keep a dense slice available even when covering that point.

## Statement

Let $I$ be a list of $n$ distinct binary vectors of length $z$ polynomial in $\log(2n)$. Let $P\ge2$ be a given integer of that order of growth. Call $W$ a target if it is an affine space of size at most $Pn$, and within $W$ there is a set $C\subseteq I\cap W$ of size at least $n/P$ with
$$
                   \|1_C\|_{\mathcal A}\le P.
$$
This is the sum of absolute normalized Walsh coefficients. An injective affine change on the space, followed by zero extension, preserves this norm. Restriction to a smaller affine space cannot increase it. The two assertions follow respectively by counting extensions of each frequency and pulling characters back.

Suppose at most $P$ targets cover $I$, with no hint as to their locations. In deterministic charged $\widetilde O(n)$ operations one can find a cover of $I$ by polylogarithmically many affine spaces $W'$ with
$$
                  |W'|\le n\,\mathrm{polylog}(2n),
          \qquad |I\cap W'|\ge n/\mathrm{polylog}(2n).
$$
They can overlap and need not be targets. The construction can also report failure if used without the promise. No enumeration of the entire ambient space is needed.

Pad with zeros and extend the target spaces in the ambient space to a common size $h$, the first power of two at least $Pn$. In the end intersect the answer with the original ambient space. We keep $C$ unchanged. Padding takes at most $\log_2 h$ extra bits.

## Two smaller restrictions

Use target size $h=2^d$ locally at a node. The given points there number at most $Ah$ and $C$ contains at least $\delta h$ of them on the target $W=w+U$. Here $C$ is a subset of the listed points with the above norm bound. Use $A=1,\delta=1/(2P^2)$ at the root. A nonroot node will return at most $c=16A/\delta^2$ directions, each of size at most $ch$, such that for every target there is a returned $V$ with
$$
                       [U:U\cap V]\le c .                           \tag{1}
$$
Use ceilings in list and size caps. At $d\le1$ return the zero space.

For $d\ge2$, take $l=\lfloor d/2\rfloor$. Use the [rank disperser](../../drafts/rank-dispersers-and-hadamard-signing-v2.tex) to list maps to $2l$ bits in the ambient coordinates, splitting each as two maps $H_1,H_2$ of $l$ bits each. Some map has full rank on $U$, by using any $2l$-space in $U$. For that map the two spaces $U_j=U\cap\ker H_j$ have sum $U$ and each has size $h/2^l$. Consider either map $H_j$.

There are $2^l$ possible fibers. Disallow any with more than $(16A/\delta)h/2^l$ listed points. The disallowed fraction is at most $\delta/16$. From the remaining labels take a multiset whose averages on all characters differ by at most $\delta/(4P)$ from those on the uniform **allowed** labels. Apply the [simultaneous sampler](moving.md#simultaneous-sampling-at-many-base-points) on the $l$-bit cube, with unit weights on these labels, one base point and all signs positive. For a very small cube use the entire allowed set when shorter. The number of samples is polynomial in $d,P,1/\delta$.

For the good map, the density of $C$ on the fibers within $W$ is a function on the $l$-bit cube bounded by one, of mean at least $\delta$ and norm at most $P$. Indeed averaging on the fibers keeps just the characters constant along $U_j$. Its allowed average is at least $15\delta/16$ and its sampled average is at least $\delta/2$. Thus one fiber has density at least $\delta/2$. Recurse on all sampled fibers with
$$
               h'=h/2^l,\qquad A'=16A/\delta,\qquad
               \delta'=\delta/2 .
$$
The target within a good fiber meets these requirements by affine restriction. Take all sums of one returned direction for each of $H_1,H_2$ of the same original map, trying all pairs of sampled fibers. For $c'=16A'/(\delta')^2$, put $D=(c')^2$. Every resulting $V$ has size at most $2Dh$, since $(h')^2\le 2h$. For some $V$,
$$
                    [U:U\cap V]\le D .                              \tag{2}
$$
This follows by mapping $U_1\oplus U_2$ onto $U$ by addition, using (1) on the two summands.

## Preventing the losses from multiplying

At every **nonroot** node with $d\ge2$, turn (2) back into (1). We need a list of small affine spaces such that, for each target, some space contains at least $\delta h/2$ of its points in $C$.

Partition the listed points by cosets of each $V$. Take a representative of each coset with at least $\delta h/(2D)$ points. There are at most $2AD/\delta$ such cosets. For the good choice (2), at most $D$ cosets meet $W$. Those retained contain at least $\delta h/2$ points of $C$ between them. In the quotient the retained cosets meeting $C$ lie in an affine space of size at most $D$.

Try all affine spans generated by up to $1+\lfloor\log_2 D\rfloor$ retained representatives modulo $V$. Take their inverse images. One resulting affine space $Q$ contains at least $\delta h/2$ target points of $C$. Its size $w$ is at most $2D^2 h$.

Inside each $Q$, let $f$ indicate the node's listed points there. If $Q$ has this guarantee, then $T=W\cap Q$ has size between $\delta h/2$ and $h$, with mean of $f$ at least $\delta/2$ on $T$. The sum of absolute normalized Fourier coefficients of $f$ on the annihilator of the direction of $T$ is thus at least $\delta/2$. Each coefficient is at most $Ah/w$ in magnitude. Discard magnitudes below $\delta^2h/(8w)$. At most $2w/(\delta h)$ terms in the annihilator are affected, with total loss at most $\delta/4$. At least $\delta w/(4Ah)$ frequencies in that annihilator remain. On the entire cube of $Q$ there are at most $64Aw/(\delta^4 h)$ retained by Parseval.

Try all independent tuples of retained frequencies of length
$$
                \max(0,\lceil\log_2(\delta w/(4Ah))\rceil).
$$
One such tuple annihilates the direction of $T$, by the cardinality bound on the span. List all cosets within $Q$ of each resulting common kernel. Each has size at most $4Ah/\delta$. One contains all of $T$, as desired.

Greedily take listed spaces adding at least $\delta h/4$ new node points, in list order. This selects at most $4A/\delta$ spaces. At least $\delta h/4$ of the points from the promised candidate's intersection with $C$ are covered at the end. One selected space meets $C$ in at least $\delta^2h/(16A)$ points. Its direction therefore satisfies (1). Output the selected directions.

## At the root keep the small slices too

Stop at (2) at the root. For each resulting $V$ retain **all** nonempty cosets on the data, provided at least one has at least $\delta h/D$ data points. Mark one such dense coset for this $V$. A good $V$ for each target qualifies by averaging. Each target's listed points are covered by at most $D$ of the available cosets, including those carrying very few of its points.

Repeatedly take the coset covering the most still uncovered data points. At most $PD$ cosets would suffice, so each step covers at least a $1/(PD)$ fraction of what is left. Stop at coverage, or fail if there is no progress or the number of steps would exceed $\lceil PD\ln(2n)\rceil+1$. **Enlarge** each selected coset by taking the affine span with the marked coset for its direction. This at most doubles the size, to at most $4Dh$, and guarantees at least $\delta h/D$ data points. For a root of dimension at most one use the entire padded space if it is that small, or singletons. The bounded parameters in this case suffice.

This last step matters. For example a projected target can meet a particular coset just once. At dimension three put $V=\langle e_1,e_2\rangle$, and take the points of $V$ together with $e_3$. The two cosets are needed in a cover using this direction. Taking their common span makes the lone point part of a region with five data points. This procedure needs no promise that the isolated point itself lies on a large contained flat.

## Cost

There are $O(1+\log\log(2n))$ levels. The inverse density grows by at most $O(\log(2n))$ times its initial value. Every branching factor is polylogarithmic by the disperser and sampler bounds. The one-base-point sampler can evaluate all comparisons directly on the $2^l$ characters and $2^l$ positions at cost $O(2^{2l})$ times a polylogarithmic factor. This fits even for parameters stated relative to the original $n$, since $2^{2l}\le h$ locally.

At all nodes $A,c,D\le \exp(O((1+\log\log(2n))^2))$ by multiplying the bounds $16/\delta$ along a branch. Tuple enumerations at nonroot nodes use at most $\exp(O((1+\log\log(2n))^4))=n^{o(1)}$ trials per node. Each such node has $h\le\sqrt{2h_{\rm root}}$. Sorting into cosets, binary elimination, enumerating the small spaces, Walsh transforms and all data scans cost $n^{1/2+o(1)}$ in total over the nonroot nodes.

At the root both $c'$ and $D$ are polylogarithmic. There are only polylogarithmically many candidate directions before the coset enumeration. Scanning the input and sorting by coset for each direction suffice in each greedy round. All setup and work at the root are charged, with total $\widetilde O(n)$.

The output need not identify any hidden target. The lower density in every returned region will permit the use of physical columns in the subsequent sampling procedure. The existence of a few targets remains a hypothesis.
