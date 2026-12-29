# Products of larger Hadamards built one row at a time

The [necessary product condition](../h-geometry/amplification.md) concerns raw sign Hadamards. A tempting way to handle the [first quadratic comparison](estimator.md#which-quadratic-is-reached) is to build a larger sign Hadamard whose entries can inspect pairs of signs in the corresponding physical row. One bounded integer product might then report all the missing row statistics. There is a restriction on this proposal that survives adaptive choices of the construction.

## Simulation in both orientations

Let $A$ be an unknown raw order-$d$ sign Hadamard, $d\ge12$. For each physical row $p$ prescribe $r_p\ge0$ output rows, $D=\sum_p r_p$, $r=\max_p r_p$. Write $M_p(x)$ for the $r_p\times D$ array of signs produced from $x\in\{\pm1\}^d$. Within this array every entry can use a different deterministic procedure, reading at most $b\ge1$ signs of $x$ adaptively. Stack $M_p(A[p,:])$ in a known order. Assume this gives an order-$D$ sign Hadamard $M(A)$ for **every** raw sign Hadamard $A$ of order $d$.

**Result.** In the scalar probe model with unrestricted computation, a bounded integer product by $M(A)$ or its transpose takes at most
$$
                   O(db r^3)\text{ scalar probes and }
                   \lfloor D/d\rfloor\text{ bounded products by }A
                   \text{ or its transpose}.                              \tag{1}
$$
The product orientation is preserved. If $D=\widetilde O(d)$ and $b,r$ are polylogarithmic, the overhead is near-linear in probes under the product hypothesis. Even at larger multiplicity the new integer magnitudes are polynomial in $D$ and the old magnitude bound. This proves an equivalence of access up to polylogarithms in the small multiplicity regime, since the identity construction is allowed.

A sequence of requests may choose each new construction and vector using all earlier replies. For each fixed choice the universal Hadamard assumption must still hold. A construction valid only on the surviving completions is a different model, as shown [below](#what-can-change-after-a-short-transcript). There is no independence or locality requirement across different entries of $M_p$. The proof allows arbitrary computation of the construction's values on hypothetical inputs, including exponential enumeration. It gives no corresponding time bound.

We first prove the structural statement behind (1). On either parity class $\prod_i x_i=\epsilon$, there are fixed matrices $B_p$ of size $D\times t_p$ and $U_i$ of size $D\times h$ for $1\le i\le d$, with **all their columns together an orthonormal basis** of $\mathbb R^D$. Here $r_p=t_p+h$. For suitable matrices $S_p(x),T_p(x)$ with $[S_p(x)\ T_p(x)]/\sqrt D$ orthogonal,
$$
 M_p(x)=S_p(x)B_p^\top+
        \frac1{\sqrt d}T_p(x)\sum_{i=1}^d x_i U_i^\top.                   \tag{2}
$$
Every output position $k$ has $U_i^\top e_k\ne0$ for at most $h$ indices $i$. Despite the possible variation of $S_p,T_p$, reading $O(br^3)$ signs of this single row suffices to determine them. The other dependence in (2) is linear.

## The private and common spaces

All source rows have the same parity, since $4\mid d$ and two rows differ in $d/2$ positions. Fix one parity. Every sign vector occurs as any named row by column sign changes. Likewise every orthogonal pair $x,y$ occurs on any two distinct named rows by permuting columns to align their pointwise products and then changing column signs.

Set $P_p(x)=M_p(x)^\top M_p(x)/D$, an orthogonal projection of rank $r_p$. For $p\ne q$ we have $P_p(x)P_q(y)=0$ whenever $x\perp y$. Also $P_p(x)-P_q(x)=P_p(y)-P_q(y)$ in this case, by summing all projections to the identity before and after swapping the two source rows. The graph of orthogonal pairs is connected on a parity class. To flip two coordinates of a vector, first flip a set of $d/2$ containing exactly one of them, then flip its symmetric difference with the pair. Hence $P_p-P_q$ is constant on the class.

For $k$ distinct from $p,q$ the constant difference kills $P_k(x)$, by evaluating the difference at any $y\perp x$. At fixed $x$ this shows all products $P_p(x)P_q(x)$ with distinct indices are equal, since one can change either index while keeping the indices different. In particular the projections commute. Their common pairwise product $R(x)$ is a projection. The differences
$$
 Q_p=P_p(x)-R(x)
    =\tfrac12\big((P_p(x)-P_q(x))^2+P_p(x)-P_q(x)\big)
$$
are constant mutually orthogonal projections. They are orthogonal to every $R(x)$. Put $E=I-\sum_p Q_p$. The rank $h$ of $R(x)$ is constant, and for every source table of this parity
$$
               \sum_p R(A[p,:])=E,\qquad R(x)R(y)=0\quad(x\perp y).
$$
Thus $\operatorname{rank}E=dh$. Take $B_p$ to be orthonormal bases of the ranges of $Q_p$, of dimensions $t_p$. The following calculation works inside the range of $E$, writing $I$ for its identity. If $h=0$ the common part can be omitted.

## The common projection has only quadratic terms

On the parity class use the characters $x_S=\prod_{i\in S}x_i$, taking one representative per complementary pair of subsets, of size at most $d/2$. These are an orthonormal basis under the uniform measure. Multiply every column of a fixed table by a random sign, uniformly with product $+1$. In the identity for the sum of the projections, take the coefficient of the corresponding character of these column signs. The constant coefficient gives $\mathbb E_x R(x)=I/d$. For every nonempty representative $S$,
$$
                  \left(\sum_p A[p,:]_S\right)\mathbb E_x[x_S R(x)]=0 .
$$
Here $A[p,:]_S$ means the product of the signs in $S$. For odd $|S|$ one can make the sum $d$ by changing row signs without changing parity. For even $|S|=2l\ge4$ permute the columns uniformly. The expected square of the sum is
$$
               d+d(d-1)(-1)^l\binom{d/2}{l}/\binom d{2l}>0 .
$$
For distinct rows their product has equally many signs of either kind, giving the coefficient of $z^{2l}$ in $(1-z^2)^{d/2}$. The binomial ratio at $l=2$ is $3/((d-1)(d-3))$ and its successive ratio is $(2l+1)/(d-2l-1)$, at most one on the steps up to $d/4$. This proves positivity. We conclude that for real symmetric $C_{ij}=C_{ji}$,
$$
                         d R(x)=I+\sum_{i<j}x_i x_j C_{ij}.             \tag{3}
$$

Take any balanced sign vector $z$. The product of (3) at $x$ and at $x\odot z$ vanishes. Its degree at most four allows ordinary coefficient comparison on the parity class since $d>8$. At four distinct indices $i,j,k,l$ the six coefficients multiplying the six different pairs of $z$ signs must vanish separately, since these four signs can be prescribed arbitrarily and extended to a balanced vector. In particular
$$
                        C_{ij}C_{kl}=0\quad(i,j,k,l\text{ distinct}).    \tag{4}
$$
At $x_ix_j$ we get
$$
 (1+z_i z_j)C_{ij}
 +\sum_{k\notin\{i,j\}} z_k
        (z_j C_{ik}C_{jk}+z_i C_{jk}C_{ik})=0 .
$$
Take $z_i=z_j=1$. Exchanging two opposite remaining signs shows the anticommutator $C_{ik}C_{jk}+C_{jk}C_{ik}$ is independent of $k$, and summing with $\sum_{k\ne i,j} z_k=-2$ shows it equals $C_{ij}$. Taking $z_i=-z_j$ gives independence of the commutator in the same way. Consequently
$$
              L_{ij}=C_{ik}C_{jk}\quad(k\ne i,j)
              \quad\text{is well defined},\qquad
              L_{ij}^\top=L_{ji},\quad L_{ij}+L_{ji}=C_{ij}.
$$

These are off-diagonal matrix units. Indeed $L_{ij}L_{kl}=0$ if $j\ne k$, choosing two distinct intermediate indices outside the displayed indices and using (4) on the middle two factors. For distinct $i,j,k$, expand $C_{ij}C_{jk}=L_{ik}$ to get $L_{ij}L_{jk}=L_{ik}$. Thus $L_{ii}=L_{ij}L_{ji}$ is independent of $j\ne i$ by factoring $L_{ij}$ through a third index. Using that third index again gives $L_{ii}L_{ij}=L_{ij}$. Hence the $L_{ii}$ are pairwise orthogonal projections and $C_{ij}^2=L_{ii}+L_{jj}$. Finally the constant coefficient of the vanished product is
$$
                    0=I+\sum_{i<j}z_i z_j C_{ij}^2=I-\sum_i L_{ii}.
$$
Take an orthonormal basis $U_1$ of the first range and transport it by $U_i=L_{i1}U_1$ for $i\ne1$. The ranges all have dimension $h$ because they are isometric and exhaust dimension $dh$. Then $L_{ij}=U_i U_j^\top$ and
$$
                       R(x)=\frac1d\left(\sum_i x_i U_i\right)
                                          \left(\sum_i x_i U_i\right)^\top .
$$
Together with the fixed private spaces this proves (2), since the rows of $M_p(x)/\sqrt D$ form an orthonormal basis of the prescribed space.

## Recovering the frames and charging integer sizes

Each diagonal entry of $P_p(x)$ is $r_p/D$ by flatness. Thus $R(x)_{kk}$ is constant in $x$. In the last display its quadratic coefficients give $\langle U_i^\top e_k,U_j^\top e_k\rangle=0$ for $i\ne j$. This proves the asserted sparsity. The set $K_i=\{k:U_i^\top e_k\ne0\}$ therefore has size at most $Dh/d\le r^2$ for **some** $i$. Use this one index for all rows. Determine parity once by reading one source row. All fixed matrices and supports can be constructed from the given procedures on hypothetical signs. The linear algebra can use exact algebraic numbers by (3) and orthonormalization.

For each physical row read $x_i$ and evaluate $M_p(x)$ on columns $K_i$. This determines
$$
                            T_p(x)=\sqrt d\, x_i M_p(x)U_i .
$$
It costs at most $1+b r_p r^2$ scalar probes. To recover $S_p(x)$ choose $t_p$ columns giving an invertible restriction of $B_p^\top$. Evaluate the lifted entries there and subtract the known common part, which needs at most $h$ source signs per chosen column by sparsity. Invert the restriction. This costs at most $t_p(b r_p+h)$ probes. Empty components can be skipped. This calculation also proves the single-row claim given its parity.

Let $|v_k|\le V$ for a lifted integer product. For a forward product obtain the common part of (2) by applying $A$ to the $h$ vectors with entries $(U_i^\top v)_a$, bounded by $\sqrt D V$. Then multiply the resulting $h$ numbers at each $p$ by $T_p/\sqrt d$. For a transpose product split $v$ by output rows into vectors $v_p$. Apply $A^\top$ to the $h$ vectors with entries $(T_p^\top v_p)_a$, bounded by $D V$. Combine the answers at each $i$ by $U_i/\sqrt d$ and sum. The private parts are known in both orientations.

Round each real query vector on the grid of denominator $J=16D^2$ and query the integer numerators, of magnitude at most $J D V+1$. When $h>0$ we have $D\ge d$. The entire array of errors before multiplication has Euclidean norm at most $\sqrt{dh}/J$. The raw product scales this by $\sqrt d$. The final forward combination has operator norm at most $\sqrt{D/d}$, and the transpose combination at most $1/\sqrt d$. Thus even the larger final error is at most $\sqrt{Ddh}/J\le D/J<1/2$. Round the integer output exactly. This proves (1).

## The actual first comparison

Consider deterministic rules correct on all raw sign Hadamards at sufficiently large unpadded orders $d=2^K>2g$, where $g$ is the walk parameter. In this section a local product response means $M_p(x)v$ in the **forward** orientation. On the single constant positive input at the first comparison, the [reachable formula](estimator.md#which-quadratic-is-reached) takes the form
$$
              Y(x)=N^{-1}\sum_{j=1}^N a_j x_{u_j}x_{v_j},
              \qquad N=d/2,\quad a_j\in\{\pm1\}
$$
on a perfect matching. Even a sequence of universal lifts cannot supply $Y(x)$ by a fixed affine combination of the lifted responses **at that same row**, if the vector and lift choices are fixed and the total number of local frame probes is $o(d)$. Indeed fix those probe replies and parity. All remaining lifted responses at this row are affine in the unseen signs by (2). At least one matched pair survives untouched. Its quadratic coefficient remains nonzero on the remaining parity class, where more than four signs are free. Every such row can occur.

There is a stronger restriction if each row must estimate its own $\cosh(\kappa Y)$ to the walk's tolerance and no information flows between rows. Allow arbitrary adaptive choices of universal lifts, integer vectors and original scalar probes, using only responses at this row. For polylogarithmic $b,r$, polynomially bounded integers and $D=\widetilde O(d)$, the worst-case number of requests at a row is $\Omega(d/\mathrm{polylog}(d))$. Indeed the frame calculation turns every request into $O(br^3)$ scalar probes and at most $r$ bounded integer dot products on that row, with parity available. Split the signs between two parties, each holding one endpoint per pair. Each scalar probe costs one bit and each dot product costs $O(\log d)$ bits by sending the two partial sums. Parity costs two initial bits.

For completeness take a binary code of length $N$ with pairwise distances between $N/4$ and $3N/4$ and $\exp(\Omega(N))$ words. A greedy packing works since at each step the excluded Hamming tails have total size at most $2^{N+1}e^{-N/8}$ by the fair-sign exponential bound. View words as signs, absorbing $a_j$ into the second party. On equal words $Y=1$, whereas on distinct words $|Y|\le1/2$. The cosh gap is at least $3\kappa^2/8$ by the series. The [requested tolerance in label-mean units](estimator.md#which-quadratic-is-reached) is $o(\kappa^2)$ asymptotically. Two distinct equal-word inputs with one common deterministic message history would admit the mixed input by induction on the history. Distinguishing therefore needs $\Omega(d)$ bits.

This individual-row requirement is stronger than estimating the average. It does not exclude summing inaccurate reports or decoding the full product vectors jointly. In particular the [earlier aggregate obstruction](../h-geometry/rowwise.md) was for a different quadratic test. None of these restrictions is a lower bound on outputting just a mask.

## What can change after a short transcript

Let $d=Lt$, $t=n^2$ with $L,n$ powers of two, and index the rows and columns of $W_L\otimes W_t$ starting at zero. In the first $t$ columns read all entries outside the first $t$ rows. Also read the entire leading $t\times t$ square except its first $n$ columns, using the corresponding Walsh answers. The cost is at most $dt$.

On **every** unrestricted completion, the leading square is a raw Hadamard because its column Gram is forced to equal $tI$ by all the observed entries below it. Write its row indices as $(a,p)$ and column indices as $(b,j)$ in the order $W_n\otimes W_n$. Its unknown $b=0$ columns are orthogonal to every $b\ne0$ column, hence constant across $a$. Their entries are $C[p,j]$ for some order-$n$ sign Hadamard $C$. Conversely every such $C$ is possible. Use the resulting square as $B_0$ and $B_l=W_t$ for $l\ne0$ in the full table
$$
                 A[(l,y),(c,z)]=W_L[l,c] B_l[y,z] .
$$
Different row blocks cancel over $c$, and within a block the inner rows are orthogonal.

Now use the same full construction for a lifted table, with the new first block
$$
           B'_0[(a,p),(b,j)]=W_n[a,b]\, C[p,b] C[p,j].
$$
For different $p$ the rows cancel over $j$, and for equal $p$ and different $a$ they cancel over $b$. This is an order-$d$ lift with one output per physical row and at most two probes per cell, valid on the residual family. The output on a first-block row contains **every pair product** of its $n$ private signs up to public factors. On the displayed subfamily of completions each such source row contains $n$ arbitrary private signs repeated across the $L$ copies, with all other signs fixed. Each local probe reveals at most one private sign. Even restricting their parity, after $o(n)$ local probes some untouched pair remains and its product cannot be affine on the remaining parity class. Thus the constant-probe linearization with $r=1,b=2$ is false on this transcript. For instance at $n=8$ after specifying two private signs and the parity, the six free signs still have all their pair characters orthogonal to the affine functions.

Taking $n$ a power of two of order $\log d$ keeps the prefix within $O(d\log^2 d)$ probes. The whole private block is then cheap to read. The example distinguishes hypotheses without giving an advantage over scalar reads in that regime. It suggests looking for a large family of residual row relations that can be established cheaply and used by a lift on just those completions. The simulation leaves that possibility, constructions mixing physical rows, and unrestricted adaptive products for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.
