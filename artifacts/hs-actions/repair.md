# Finding hidden errors in a fast prediction

Let $A$ be any supplied raw order-$n$ sign Hadamard. Suppose there is a deterministic way to produce a linear circuit of size $\widetilde O(n)$ for a sign table $B$ in $\widetilde O(n)$ charged work, including setup. Use the [exact-real registers](../kh-sprint-2026-12-19/h1/scan.md#statement), with circuit transposition and evaluation on those registers. The predictor need not be orthogonal. Suppose there is a known $0<\eta\le1$ with $1/\eta$ polylogarithmic and
$$
              m=|\{(i,j):A_{ij}\ne B_{ij}\}|
                           \le (1-\eta)n .                            \tag{1}
$$
There is **no bound on the errors per line** beyond this total. The sites are unknown.

**Result.** Deterministically recover all changes and compile an exact circuit for $A$ in $\widetilde O(n)$ work including probes. This gives exact row sums, bounded products and the [sharp sign mask for any bank](../kh-sprint-2026-12-19/h1/circuit.md) in the stipulated charged model. The table probes after constructing $B$ can be made in one batch. This is a stability result. It leaves open how to obtain such a predictor from arbitrary supplied signs.

The [earlier syndrome algorithm](../hs-cube/syndrome.md) allows more errors in total when the errors on **each** row are polylogarithmic. A row or column here can lose a constant fraction of its signs. The mechanism is to test only the predictor first. Every wrong cell has either a detectable entry in a cubic matrix expression or sufficiently large energy on both its lines.

## An observable set containing all the errors

Put $E=B-A$. Let $e_i,f_j$ count errors in row $i$ and column $j$. Use the unnormalized integer matrices
$$
 L=BB^\top-nI=EA^\top+BE^\top,\qquad
 R=B^\top B-nI,\qquad Z=LB .
$$
Their circuits follow from $B$. The following estimates have no computational assumptions. First,
$$
 \|B\|_{\rm op}\le\sqrt n+2\sqrt m\le3\sqrt n,\quad
 \max(\|L\|_F,\|R\|_F)\le8\sqrt{mn},\quad
 \|Z\|_F\le24n\sqrt m .
$$
Indeed $\|E\|_F=2\sqrt m$. In row $i$, the first summand of $L$ has squared length $4ne_i$. Its inner product with the second summand has magnitude at most $\sum_a(2e_i)(2e_a)=4me_i$, by the individual entry bounds. Pairing $L_{i,:}$ with that first summand therefore gives
$$
 \|L_{i,:}\|_2\ge 2\eta\sqrt{ne_i},\qquad
 \|R_{j,:}\|_2\ge 2\eta\sqrt{nf_j}
$$
by Cauchy–Schwarz and then transposition. The zero cases are immediate. Thus
$$
     u_i=\frac{\|L_{i,:}\|^2}{4\eta^2 n},\qquad
     v_j=\frac{\|R_{j,:}\|^2}{4\eta^2 n}
$$
majorize the unknown counts, with each sum at most $16m/\eta^2$.

Second, expand at the **true** table for the proof.
$$
                Z=nE+EA^\top E+BE^\top B .
$$
The last two entries at $(i,j)$ have magnitudes at most $4e_if_j$ and $2m$ respectively. At an error the first has magnitude $2n$. Consequently every error satisfies at least one of
$$
        u_i v_j\ge\eta n/4,\qquad |Z_{ij}|\ge\eta n.                 \tag{2}
$$
The first list has size at most $1024m^2/(\eta^5 n)$ by summing $u_i v_j$. The second has size at most $576m/\eta^2$ by the squared Frobenius estimate. The bound in (2) holds for all signs and all locations simultaneously.

## Extracting the two lists

For a polynomially bounded integer matrix $D$ with a fast linear circuit and any list of at most $\widetilde O(n)$ requests $(i_a,I_a)$ for row indices and column intervals, compute all
$$
                          \sum_{j\in I_a} D_{i_a j}^2 .
$$
Use [one-axis residue packing](../kh-sprint-2026-12-19/h1/crt.md#encoding-one-axis) with **one index per request**, even if rows occur repeatedly. Split into batches of at most $n$. With the idempotents $P_a$ for distinct moduli larger than twice the absolute answer bounds, put
$$
 c_i=\sum_{a:i_a=i}P_a,\qquad h_j=\sum_{a:j\in I_a}P_a .
$$
A difference array and a prefix sum form the second vector in linear work per batch, irrespective of interval lengths. Compute $w=D^\top c$ once. Decode the **single integer** $\sum_j h_j w_j^2$. In residue $a$ only the desired row and interval remain. This costs $\widetilde O(n)$ arithmetic per batch including the [integer setup and decoding](../kh-sprint-2026-12-19/h1/crt.md#charged-construction-and-decoding). Indeed the large final integer has $\widetilde O(n)$ bits outside the circuit, since each $w_j$ is a polynomially bounded combination of at most $n$ idempotents. No simultaneous quotient extraction on the $n$ packed outputs is assumed. Omitting the square at singleton intervals also reads arbitrary specified entries of $D$.

Apply this first to whole rows of $L$ and $R$. Sort the $v_j$ and for each $u_i$ enumerate the prefix passing the first test of (2), in decreasing order. For the second, begin with a full interval per row of $Z$. Discard intervals of squared mass below $(\eta n)^2$, retain passing singletons and bisect the other passing intervals. At every depth the passing intervals are disjoint as sets of cells, so at most $576m/\eta^2$ pass. Batching by depth gives $\widetilde O(n)$ total work, including the children that fail.

Now query $A$ on the union of the two lists. Get the corresponding $B$ entries by the singleton procedure, compare and patch the circuit with one sparse term per error. All other cells agree by (2).

## Two boundaries

At order eight use raw Walsh with indices from zero. Negate $(0,0),(0,1),(0,2),(4,0)$ to form $B$. The true two-by-three corner on rows $0,4$ and columns $0,1,2$ is positive. At $(0,0)$ the three terms of the expansion for $Z$ give $-16+24-8=0$. The line test is necessary here. Conversely, negate only $(0,0)$ at order 64 and take $\eta=63/64$. Both line estimates there equal $64/63$, so their product falls below the line threshold $63/4$. The cubic test finds that error.

At $m=n$ the Gram information alone can disappear. Take $B$ itself to be Hadamard and negate one whole row to get $A$. Both tests vanish for $B$ in the sense that $L=R=Z=0$. The [rectangle switch](correction.md#endpoint) can even change $\sqrt n$ rows and columns without changing either Gram matrix. Thus the proof needs a positive margin in (1). The preceding examples only limit these tests. The scalar table is still available.

## What a larger, unrepaired error pattern must do

The same search has a useful consequence **above** the distance in (1). Suppose only $m\le Mn$ for known $M\ge1$ of polylogarithmic size. Take $0<\delta,\epsilon\le1/4$ with inverse-polylogarithmic lower bounds. Write
$$
      a_i=\|L_{i,:}\|^2/n,\qquad b_j=\|R_{j,:}\|^2/n .
$$
For a changed cell consider the two possible cancellations
$$
 \left|2nB_{ij}+(BE^\top A)_{ij}\right|<\delta n,\qquad
 \left|2nB_{ij}+(AE^\top B)_{ij}\right|<\delta n.                    \tag{3}
$$
These quantities are the magnitudes of $(LA)_{ij}$ and $(AR)_{ij}$ since $E_{ij}=2B_{ij}$. They describe a possible failure. Computing them on the hidden table is unnecessary.

**Claim.** One charged near-linear batch can correct every changed cell except those satisfying at least one cancellation and at most $\epsilon n$ further changes. In particular, if at most $(1-2\epsilon)n$ changes satisfy either cancellation, a second batch by (1) recovers $A$ completely. No location information is required. This allows many edits when their contributions to the signed sums in (3) do not align.

For the first batch read the union of
$$
 |Z_{ij}|\ge\delta n/2,\qquad
 a_i b_j\ge \frac{\delta^4\epsilon n}{16M}.
$$
All the size estimates used for (2) still hold up to polylogarithmic factors because $\|B\|_{\rm op}\le(1+2\sqrt M)\sqrt n$. In particular $\sum_i a_i,\sum_j b_j,\|Z\|_F^2/n^2$ are each $\widetilde O(n)$.

Consider an unqueried error in neither cancellation. From $LA=Z-LE$ and Cauchy–Schwarz,
$$
         \delta n/2< |(LE)_{ij}|\le 2\sqrt{n a_i f_j}.
$$
Consequently $a_i f_j>\delta^2 n/16$, so $b_j<\delta^2\epsilon f_j/M$. But column $j$ of $AR$ has squared norm $n^2 b_j$. Thus fewer than $\epsilon f_j/M$ of its entries can have magnitude at least $\delta n$ in such a column. Summing over columns containing a missed error of this type gives the claim. Patch all measured differences. The remaining count under the sufficient condition is at most $(1-\epsilon)n$.

For example, take $A=W_n$ at square dyadic order, $k=\log_2 n$, and let $r$ be the largest power of two at most $k\sqrt n$. For sufficiently large $n$, flip the first $r$ rows against the first $r$ columns to make $B$. There are $\Theta(n\log^2 n)$ errors concentrated on both axes. Yet the changed submatrix of $E$ equals $-2W_r$. For any two sign vectors $x,y$,
$$
                       |x^\top E y|\le 2r^{3/2}=o(n)
$$
by orthogonality. Neither cancellation can occur. Arbitrary common signed permutations of the two presentations preserve this test. This calculation illustrates the criterion. Easy recovery from a known Walsh layout is already covered by [other means](../kh-sprint-2026-12-19/h1/dispersers.md).

Conversely, if the two batches fail to give the exact table, more than $(1-2\epsilon)n$ original errors must meet one or both of (3). At $m=n$, meeting one inequality means that in the corresponding signed sum of $n$ terms of magnitude two, fewer than $\delta n/4$ terms point the wrong way for cancellation. Thus remaining trouble at this radius requires nearly complete agreement of many signs.
