# How much of the counts must a pruning proof use?

There is an obstruction even over **primes** if the exact counts are coarsened. It applies to arbitrary colorings of individual moments, including residues. It concerns a proposed *upper-bound method*. It is not a lower bound on the time of every decoder.

## A quantitative obstruction

Start from the [five-part graphs](border.md#statement) for $q\equiv3\bmod4$ prime, with the full five signs. Keep at most $B$ colors of each of the five integer moments, with arbitrary functions of the moment, its position, signs and field size. We may also distinguish zero from nonzero at constant cost. A history means the signs and these colors, so two edges in one history need not have equal exact counts.

For $h=3,4$ use the separated $h$-star and [simultaneous cycle tests](rooted.md#the-strengthened-residual) through level $N<q$, with $t=8192b^3$, $b=\max(1,\lceil\log(2q)\rceil)$ and any earlier-set budget $M\ge5$. In each history iterate to stability. Write $\Psi=\sum_{m\le N}\psi(m)$ as in the [pole estimate](../joint-search/residual.md#keep-only-separated-configurations-in-one-sign-class). If
$$
                 B^4 t^2(M+t)^7\Psi=o(q),                         \tag{1}
$$
then all but $o(q^2)$ of the normalized edges across all histories survive. Moreover, with zero flags, among histories certifiably **nonuniform**, the maximum number of separated stars in one part of one surviving family satisfies
$$
          P_h\gg_h q^{h+1}/B^{4h+1}.                              \tag{2}
$$
The corresponding maximum number of unordered pairs in such stars is $\gg_h q^3/B^9$. These conclusions hold without any identification hypothesis.

Take a polylogarithmic $M$, even large enough to join all ten cycles. At level one and $B\le q^{h/(4h+1)-\epsilon}$ for fixed $\epsilon>0$, (2) is polynomially superlinear. At the full cutoff $N=\lfloor q^{1/(4h)}\rfloor$ this still holds throughout $B\le q^{(2h-1)/(8h)-\epsilon}$. For eight rows the respective exponents before subtracting $\epsilon$ are $4/17$ and $7/32$. The pair bound raised to the decoder exponent $1+(h-2)\theta$ also exceeds $q$ by a power in these ranges. Indeed even at the larger exponents the pair bounds have powers $12/13,15/17$ for $h=3,4$, respectively. Replacing exact moments by such colors cannot give a near-linear bound on either of the charged quantities, even after the stronger pruning.

### Why the exponent has a four

There are $O(B^5)$ histories, but **only $O(qB^4)$ vertex occurrences** across them. Indeed for each part there are fewer than $q$ possible ordered deletion coordinates before specifying the history. Given one and the five signs, the exact moment at this projection is determined. The unique map between assignments of the retained four positions with that coordinate has square determinant by their common orientation. With the same skew signs on the retained marks the switch signs are all equal. Their fourfold product is one by [the transport law](border.md#changing-which-row-plays-infinity). Thus only four colors remain free. This argument allows different colorings for different sign classes.

Every normalized pair $(c,z)$ with $c,z\notin\{0,1\}$ and $c\ne z$ occurs exactly once. In one history a pair of parts still forms a simple bipartite graph. The rooted test's [logarithmic length estimate](rooted.md#logarithmic-lengths) bounds the degeneracy of each group removed for a failed cycle by $O(t^2(M+t)^7\Psi)$. This estimate uses at most $2q$ vertices and no exact trace bound. An edge removed for a failed star is charged to the indicated part with total load $O_h(\Psi)$ at each vertex by the [first-deleted-edge argument](walks.md#why-existence-is-enough-for-the-algorithm). There are only fifteen tests. Summing over the vertex occurrences proves the first assertion by (1).

### Ensuring a nonuniform history

Refine the colors by the zero flags if necessary. This changes the bounds only by constants. For the first triple $0,1,c$, exactly $(q+1)/4$ labels have $\chi(c)=\chi(1-c)=-1$ by the two-character sum. These labels are closed under $c\mapsto1-c$. Their restored cubic moments satisfy
$$
                   W(0,1,c)+W(0,1,1-c)=8.
$$
Both diagonal corrections including the border are four, and $x\mapsto1-x$ negates the ordinary sum. At least half of these labels have nonzero moment, including any fixed point of this involution. Each offers $q-3$ choices of $z$. Consequently $\gg q^2$ edges after pruning have a nonzero first triple.

On the surviving histories with this flag, further peel vertices of degree below $d_0=c_0q/B^4$ in any part. For a sufficiently small absolute $c_0>0$ this removes less than half of these edges, by the same vertex occurrence count. Some history therefore has $\gg q^2/B^5$ edges left with all occupied degrees at least $d_0$. These edges belong to the original stable family. Their cycle witnesses need only lie in that stable family.

In any part at a vertex of remaining degree $s$, the greedy pole bound gives at least $(s-O_h(\Psi))^h/h!$ separated stars using only the remaining edges. The first two choices give $\gg_h s^2$ pairs extendable to stars. Here $d_0/\Psi\to\infty$ by (1). Sum $s^h\ge s d_0^{h-1}$ and $s^2\ge s d_0$ over vertices in that part. This proves both lower bounds, in fact at **the same history in all five parts**.

If using the original, unrefined colors, the stable families can only get larger upon taking unions. In this case the history is guaranteed to contain nonuniform edges. Adding the zero flags ensures that all of its edges are nonuniform.

For $B$ a power of two one may retain the four triple intersections modulo $2B$ and the four-way intersection modulo $B$. By the [Walsh expansion](arithmetic.md#keeping-the-diagonal-and-border) this is exactly the information of all five moments modulo $16B$, with at most $2B$ colors per moment at a fixed $q$. The parity calculation is therefore included. This equivalence for residues does not apply to arbitrary separate colorings of the five intersection counts. The argument says nothing against using an exact count even after inspecting low bits first.

## Prescribe the residue history in advance

There is a complementary result for **every** feasible low-bit history. Let $m\ge2$, $r\ge1$ be fixed. Over every sufficiently large prime field $q\equiv3\bmod4$, prescribe the five signs, the four triple counts modulo $2^{m+1}$ and the four-row count modulo $2^m$, subject only to [parity](arithmetic.md#five-curves-and-four-rows).

There exist five disjoint classes of $r$ projective labels each, such that **all $r^5$ transversals** give this same prescription after normalizing the first three positions to $\infty,0,1$. The normalizing determinants are square. Moreover the entire set of $5r$ points can be required to be separated through level $N=\lfloor c_{m,r}\sqrt q\rfloor$ for a positive constant $c_{m,r}$. Thus the normalized edges are all different, the $r^4$ occupied vertices in each part are different, and every occupied degree is $r$. Indeed equality of deletion coordinates forces equality of the corresponding four-point invariants, which recovers the four chosen marks in this set. Two projections recover the edge.

### From one label to dense five-tuples

For anchors $0,1$, the number of $c$ with the two required signs and one triple residue is
$$
                  (1+o(1))(q+1)2^{-(m+3)}.
$$
To see this, add an arbitrary third anchor and use the [fixed-anchor realization theorem](freedom.md#results) with $c$ as extension. Of the $4m+5$ freely prescribable bits, only $m+3$ have been specified. Sum the uniform counts over all completions and add back at most the one excluded anchor. For every such $c$ the same theorem with $0,1,c$ gives $(1+o(1))(q+1)2^{-(4m+5)}$ choices of $z$. The estimates are uniform, including when $m\le (1/24-\epsilon)\log_2 q$.

Each normalized edge gives $q(q^2-1)/2$ ordered projective five-tuples by applying all square-determinant projectivities. Indeed any three distinct ordered images specify a projectivity uniquely, and exactly half the choices have square determinant by interchanging two positions. These sets are disjoint between normalized edges. In the set of all ordered five-tuples, repeats allowed, the target density is therefore
$$
                  \delta=(1+o(1))\,2^{-(5m+9)}.
$$

### From density to all transversals

Sample $r$ marks independently and uniformly in each of the five positions, with replacement. The probability of success on all transversals is at least $\delta^{r^5}$. Starting with one mark per position, duplicate a position to $r$ copies. Conditional on the other positions, the old success probability $p$ becomes $p^r$, so Jensen bounds the new probability below by the $r$th power of the previous one. Repeat five times.

The probability of a repetition or a modular failure on the entire sample is $O((5r)^8\Psi/q)$. For distinct four-subsets of positions choose a position belonging to only one, expose all others, and use the pole count for the varying invariant against the fixed one. Coincidences cost $O((5r)^2/q)$ separately. This error is less than $\delta^{r^5}$ for $N=\lfloor c_{m,r}\sqrt q\rfloor$ with small enough $c_{m,r}$. The same proof permits varying $r,m,N$ in the uniform range above whenever
$$
              (5r)^8 N^2\, 2^{(5m+10)r^5}=o(q).
$$

For a concrete prescription take $32\mid q+1$, $m=2$, all five signs positive and all four triples congruent to one modulo eight. The tournament is transitive. The two odd coefficients on the triples cancel, so a four-way count zero modulo four is allowed. Every triple moment is eight modulo 64 when $64\mid q+1$, and is $-24$ otherwise. This gives nonuniform histories even with all five deletions and separation on their whole product. The argument provides no equality for the higher bits.

At fixed $m,r$ this construction can even start from the stable edges at any cutoff obeying (1). Each prescribed history has positive limiting density, so removing $o(q^2)$ edges across all histories leaves its density unchanged up to $o(1)$. Apply the sampling proof to those edges. The sampled product may be separated to the higher cutoff above, while its rooted witnesses in the ambient graph need only pass the original pruning cutoff.
