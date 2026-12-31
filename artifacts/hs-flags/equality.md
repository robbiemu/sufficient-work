# Finding a differing cell with coarse flags

Assume the deterministic [flag solver with an inverse-log fraction of errors](fixed.md#result) on **all** its promised inputs. For each fixed length-loss exponent $c\ge1$, sufficiently large fixed $C_{\rm err},C_\tau$ suffice below. Given two independently supplied raw sign Hadamards $A,B$ of dyadic order $n$, one can then **find an entry where they differ, or certify equality**, in deterministic $\widetilde O(n)$ [charged work](../kh-sprint-2026-12-19/h1/scan.md#statement). One can restrict the search to any given row set times any given column set. Setup and all scalar observations are charged.

The search runs the solver with a time bound and verifies positive answers by exact products. Some search trials can violate the length promise, including all of them at equality. One needs the code with its promised time bound, or a bounded-time extension returning arbitrary replies on such trials. No guarantee about the bits on these trials is used.

Running the comparison at $(A,A)$ gives a near-linear **identifying transcript**. Take the union of the addresses read on both copies. If a labelled Hadamard $B$ agrees there, the run on $(A,B)$ is identical, so $B=A$. With free computation between reads this gives [unrestricted dyadic HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) by enumerating completions and then masks. The charged result gives the addresses and the equality search. Efficient decoding of the whole table as a transform circuit, or efficient mask selection from the transcript, remains open.

## Spreading a column

Write $M=(A-B)/2$, with the two requested coordinate masks applied if needed. Every nonzero column of $M$ consists of signs on some support of unknown size $s$. We will send those signs along paths with branching degree $D$ until there are at least $n/\operatorname{polylog}(n)$ paths. Lossless expansion makes almost every path end alone. A second property is needed because even very few colliding paths could put substantial **squared** mass at one endpoint. We sign the edges so that, averaged over a polylogarithmic number of copies, the squared norm after normalization is nearly preserved for **every** input. This bounds the energy of the collisions.

The sign choice costs $\widetilde O(n)$ and uses no entries of $A,B$. We give the construction first. It will also supply a linear image of a cube containing a Euclidean ball, used to cancel the collisions without knowing their locations.

### A signed graph with several depths

Let $l=\operatorname{pow2ceil}(\log_2 n)$, fix an integer $b\ge4$, and use $a=b+40$ in the [graph step](fixed.md#a-graph-step-with-polylogarithmic-ratio-and-loss). Take
$$
 \delta=1/(128l^a),\qquad k=8/\delta,\qquad Q=l^{200(a+1)},\qquad
 B_0=Q^2,\qquad \rho=1/(4B_0).
$$
All constructions are for sufficiently large orders. In that step with $n=2^uB_0$, pad the right labels of the inner graph to $B_0/k$ places per part instead of $B_0/(kl)$. If the total left degree is an odd power of two, take two disjoint copies of the right labels and edges before padding. There is room by the bound $B_0/(kl)$, and doubling preserves the expansion ratio. Write $D$ for the resulting left degree, a power of four bounded by a fixed power of $l$ and at least $k$.

Identify the $B_0$ right labels, including their part tags, with the $B_0$ left labels in any fixed order. Both sides now have size $n$. The graph step gives at least $(1-\delta)D|S|$ neighbors for every $|S|\le\rho n$. Its other useful properties follow from the construction.

* Each local edge occurrence from label $i$ to label $h$ in part $p$ gives all edges
  $$(x,i)\longmapsto(x+f_p(i),h),\qquad x\in\mathbb F_2^u,$$
  using the shifts of the graph step.
* From a given $i$ to a given $h$ there are at most $D/k$ occurrences, since $h$ specifies the part. The right degrees are at most $B_0D$.

Use
$$
 J=\lfloor\log_D n\rfloor,\qquad
 R=\operatorname{pow4ceil}(B_0^3 l^{b+40}),\qquad \epsilon=l^{-b}.
$$
Take $R$ copies, each with $J$ layers of the same graph. An edge contributes $\pm1/\sqrt D$ times its input to its output. Give a separate sign to each copy, layer and local edge occurrence, **shared over all $x$**. Denote by $F_{r,j}$ the first $j$ layers of copy $r$, with $F_{r,0}=I$, and put
$$
                 \Phi_j=R^{-1/2}\begin{bmatrix}F_{1,j}\\ \vdots\\ F_{R,j}\end{bmatrix}.
$$
We can choose the signs deterministically in $\widetilde O(n)$ work so that
$$
                 \|\Phi_j^\top\Phi_j-I\|_{2\to2}\le\epsilon
                 \quad(0\le j\le J).                              \tag{1}
$$

### Choosing a layer of signs

Walsh transformation on $x$ splits each layer into $2^u$ real blocks of order $B_0$. A local edge in the block of character $\chi$ contributes its coefficient times $\chi(f_p(i))$. We choose the **same** local signs for all these blocks. They number only $\operatorname{polylog}(n)$ per layer. The block descriptions, including all current products in each copy, take $\widetilde O(n)$ operations to form and update by ordinary arithmetic on the small matrices.

Temporarily choose fresh independent fair signs at a layer. Use two types of tests in every character block.

1. In each copy take each nonzero column of the preceding product, normalized to norm one. Require its new squared norm to be within $\gamma=l^{-2}$ of one. Thus every column of every product has squared norm at most $(1+l^{-2})^J\le2$.
2. For each $e_i$ and each $e_i+e_h$ with $i<h$, use the images under the preceding products **without normalization**. Require the average over copies of the new squared norms to differ from the old average by at most $\gamma=1/(B_0 l^{b+2})$.

The second errors accumulate to at most $1/(B_0 l^{b+1})$ per test. Polarization bounds each entry of the block Gram error by twice this, proving (1) by the absolute row sums and orthogonality of the Walsh decomposition.

Within one test the quantity being measured is $\sum_s Z_s$ where $Z_s=X_s^2$ and $X_s$ is a linear form in the fresh signs at **one** output label of **one** copy. Include the factor $1/\sqrt R$ for the second tests. The sets of signs are disjoint over $s$ within this test. Different tests can be dependent. With $\nu_s=\mathbb E Z_s$ and $m_0=\sum_s\nu_s$, vanishing of the cross terms gives exactly the old energy $m_0\le8$. For a first test $\nu_s\le1/k$ by the bound $D/k$ on local multiplicity. For a second test $\nu_s\le8/R$ by the column bounds.

Use $H=l^2/\gamma$ separately for each test, so $H\max_s\nu_s\le l^{-20}$ eventually. For each test and $\eta=\pm1$ use the potential term
$$
    \frac{\prod_s(1+\eta H Z_s+H^2 Z_s^2)}
         {\mathbb E\prod_s(1+\eta H Z_s+H^2 Z_s^2)} .
$$
Keep the denominators fixed at the initial expectations. Add to the sum of all these terms
$$
                         n^4\sum_{\text{tests},s}(H Z_s)^l .
$$
The initial expectation is $\widetilde O(n)$. Indeed $\mathbb E X_s^{2l}\le(2l\nu_s)^l$ by pairing occurrences of equal signs in the expansion, and there are only $\widetilde O(n)$ summands. Choose signs one by one to avoid increasing conditional expectation. Within each test the products factor over $s$ even after fixing signs. The moments of a partial signed sum through order $2l$ are updated by binomial expansion when adding a constant or an independent signed coefficient. Recomputing from scratch for both choices of every fresh sign still takes $\widetilde O(n)$ exact-real operations per layer. No exponential or large table lookup is required for the sign search.

At the end every $H Z_s<1$ by the added term and nonnegativity. For $0\le z\le1$ we have $1+\eta z+z^2\ge\exp(\eta z)$. The denominator is at most
$$
                  \exp(\eta H m_0+3H^2m_0\max_s\nu_s)
$$
by $\mathbb E Z_s^2\le3\nu_s^2$. In the first test $3H^2m_0\max_s\nu_s\le24l^8/k=o(l^2)$. In the second use the stronger bound $8/R$ to get $3H^2m_0\max_s\nu_s\le192l^{b-32}/B_0=o(l^2)$. If a test failed, one of its two terms would therefore be at least $\exp(H\gamma/2)=\exp(l^2/2)$, too large. This completes the construction.

### Unique endpoints and a Euclidean ball

For a support of size $s\ge1$ choose the largest $0\le j\le J$ with $sD^j\le\rho n$, using $j=0$ if none exists. Then $sD^j\ge\rho n/D$. In each copy at depth $j$ there are at least $(1-j\delta)sD^j$ distinct endpoints by successive expansion, including the trivial case $j=0$. An endpoint reached $t\ge2$ times accounts for $t\le2(t-1)$ nonunique paths. Hence at least $(1-2j\delta)sD^j$ paths end alone.

For a vector $u$ of signs on that support and zero elsewhere, restrict $\Phi_j u$ to the endpoints reached exactly once, zeroing the others, and call the result $v$. Then
$$
 \|v\|_\infty\le (RD^j)^{-1/2},\qquad
 \|v\|_2^2\ge(1-2j\delta)s,\qquad
 \|\Phi_j u-v\|_2^2\le(\epsilon+2j\delta)s .                       \tag{2}
$$
The last bound uses (1) and disjoint supports. The choice of $j$ and the endpoint restriction are for existence only.

Define a linear map on $R(J+1)$ vectors of length $n$ by
$$
               P w=R^{-1}\sum_{r=1}^R\sum_{j=0}^J F_{r,j}^\top w_{r,j}.
$$
Writing $B_2^n$ for the Euclidean unit ball and $\mathcal C$ for the coefficient cube, we have
$$
 \alpha\sqrt n\, B_2^n\subseteq P\mathcal C
       \subseteq 2(J+1)\sqrt n\, B_2^n,\qquad
 \alpha=\frac{\sqrt{\rho/D}}{2\sqrt{1+\ln n}}.                   \tag{3}
$$
The upper bound follows at each depth from (1). For the lower bound take a unit vector $y$, order its magnitudes decreasingly, and choose $s$ maximizing $H=s^{-1/2}\sum_{i\le s}|y_i|$ in this order. Then $|y_i|\le H/\sqrt i$ and $H\ge1/\sqrt{1+\ln n}$. Take $u$ equal to its signs on the first $s$ positions, zero elsewhere, and use (2). Since $\langle\Phi_j^\top v,u\rangle=\|v\|_2^2$, (1) gives $\|\Phi_j^\top v-u\|_2^2\le s-(1-\epsilon)\|v\|_2^2\le(\epsilon+2j\delta)s$. Hence by Cauchy–Schwarz,
$$
 \langle v,\Phi_j y\rangle
 \ge\left(H-\epsilon-\sqrt{\epsilon+2j\delta}\right)\sqrt s
 \ge H\sqrt s/2 .
$$
Using the peak bound in (2), the support function of $P\mathcal C$ at $y$ is at least
$$
           R^{-1}\sum_r\|F_{r,j}y\|_1\ge H\sqrt{sD^j}/2
                              \ge\alpha\sqrt n .
$$
Separation proves (3). This gives a near-linear construction of the map. The proof never computes a cube preimage.

## A verified search

Use (3) with **coarse** accuracy $b=4$ on dyadic side $m$. Fix an integer $A_0$ so that $\alpha\ge l^{-A_0}$ whenever $n\le m\le n^2$ at large $n$. This is possible since $l_m=\operatorname{pow2ceil}(\log_2 m)\le2l$ and the degree bound is a fixed log power. Choose a **fine** accuracy $b>2(A_0+\lceil c\rceil+30)$ on side $n$. Use $R,D,J,\rho,\epsilon,\delta,\Phi_j$ for the fine construction, and set
$$
             m=nR,\qquad G_j=\sqrt{RD^j}\,\Phi_j .
$$
Thus $m\le n^2$ eventually and $G_j$ uses unnormalized signed path counts. Write $P$ for the separate coarse map on all $m$ positions together, with its own $R_0,J_0$. Choosing the coarse exponent first avoids dependence on how small the fine support fraction becomes.

For each $0\le j\le J$ and each dyadic power $q\in[\rho/(2D),1]$, form the graph
$$
             y=G_j M x+\sigma P w,\qquad
 \tfrac12\sqrt q\,l^{-\lceil c\rceil-12}\le\sigma
          \le\sqrt q\,l^{-\lceil c\rceil-12},                     \tag{4}
$$
choosing $\sigma$ a power of two. The free variables are $x$ of length $n$ and the coefficients $w$ of the coarse map. The search trial seeks a boxed assignment with $\|y\|_2^2\ge s_0=qm/2$.

If $M\ne0$ there is such a trial. Take $x=e_i$ for a nonzero column and apply (2) to $u=M e_i$ with support size $s$. Use the depth there and $q\le sD^j/n<2q$. Take $y=\sqrt{RD^j}\,v$, so it is boxed and
$$
        \|y\|_2^2\ge(1-2j\delta)RsD^j\ge qm/2 .
$$
The remaining discrepancy has squared norm at most
$$
          \|G_j M x-y\|_2^2\le2(\epsilon+2j\delta)qm
                                      \le \sigma^2 l^{-2A_0}m .
$$
By (3) it can be cancelled by some boxed $w$ in (4). The factor $q$ on both sides is important at very small support fractions.

### Reading and verifying a subtotal

Use the [signed subtotal extraction](lift.md#one-signed-subtotal-despite-bad-edge-information) on the designated **output $y$** of (4), stored as a main input register of the compiled half-block. Here are the parameters and the changes to the length accounting. Set
$$
 L=\lceil\ln(4m)\rceil,\quad W_*=(300L)^{\lceil c\rceil},\quad
 R_*=\operatorname{pow2ceil}(10^7 L W_*m/s_0),\quad \tau=R_*^{-6}.
$$
Use the scale and edge measurements on $m$ positions from that extraction with $R_*$, and let $D_0$ count their registers. Write $f=n+R_0(J_0+1)m$ for the total number of free coordinates. Use
$$
                 p=\lceil 1+D_0+256 W_* f/s_0\rceil
$$
copies of $y$ counting the original, and ask for $S=p s_0$. On any trial meeting the stated box and length goal these copies alone satisfy the flag promise. For any hidden witness $X$ to its reply,
$$
   p s_0/W_*\le\|X\|^2\le24p\|y\|^2+12 f+1,\qquad
                            \|y\|^2\ge s_0/(32W_*).
$$
This uses the [main and internal register bounds](lift.md#interface-to-the-prior-proof), the operator norm bound one for each measurement, and $W_N\le W_*$ for the compiled side $N=m\,\operatorname{polylog}(m)$ eventually. No extra free vector is needed.

Take the error exponent large enough that the total number of bad bits is at most $m/R_*^{12}$. All register counts and $R_*$ are fixed log powers independent of that exponent. In the subtotal proof this gives discarded mass at most $2m/R_*^{12}$ from bad positions and an additional signed adjacency error at most $4\sqrt{2/R_*^{12}}$. Thus the same scale selection and signed graph calculation give a nonempty supported sign vector $z$ with
$$
                 \frac{|\langle z,y\rangle|}{\|z\|_2}
                    \ge\sqrt{\frac{s_0}{2^{14}L W_*}} .           \tag{5}
$$
In particular (5) holds for **one common witness** including (4). The extraction uses the partial-trace calculation only on the public sparse signed graph formed from the reply.

For any boxed coefficients the second term of (4) has norm at most
$$
                 2(J_0+1)\sigma\sqrt m
                  =O(l^{-\lceil c\rceil-11}\sqrt{qm}),
$$
strictly smaller than the right side of (5) for large orders. Consequently
$$
                            M^\top G_j^\top z\ne0 .                 \tag{6}
$$
Verify (6) independently, using the [exact integer products](fixed.md#result) on the original tables, including any row and column masks. The integer $G_j^\top z$ has peak at most $RD^j\le Rn$ by path counting. A nonzero coordinate gives a nonzero column of $M$. Scan this column to find a differing cell.

Run each search trial with the solver's promised time bound, discarding failed computations or malformed answers. The subtotal decoder can also be clocked and its output checked for the supported sign format. Always run the verification from a fresh state on the actual two supplied tables. Its product calls are promised even for an arbitrary candidate $z$. At equality (6) is impossible. At inequality at least one trial satisfies every promise and gives (6), unless a difference was already found. This explains why a silent or adversarial failure of a search trial cannot falsify the final result.

### Cost of the compiled graph

Both constructions, the measurements and the copy counts use only fixed log powers. The search has $O((J+1)(1+\log(D/\rho)))$ trials. All choices by dyadic rounding can use comparisons. Take $C_\tau$ large enough for the threshold above, and take both exponents at least as large as needed for the exact products.

For (4) compute the two raw transforms in parallel, then the signed paths by layers. To apply $P$ one may evaluate each transposed product separately in parallel. All sparse layers have degree and fanout at most $B_0D$ in the corresponding graph. The [disjoint doubling and permutation construction](lift.md#accounting-and-a-replay) takes depth $O(\log l)$ per layer including sums and dyadic scalings. Since $\log D=\Theta(\log l)$ and $J=O(\log n/\log l)$, the total depth is $O(\log n)$, also for the coarse graph on $m$. Even the sum of absolute gains along paths is polynomial by the same bounds. All final constants are short dyadics.

Use the [equation compiler](../hs-actions/dense.md#compiling-linear-constraints) with common padding and the $n$-gate repeated in disjoint lanes when a larger register is needed. In detail one can tensor the raw gate with a public raw Walsh on the lane index, use only lane zero on input, and read one copy of the repeated output. Each simulated sign uses at most one original sign. Use common halving chains before computing the internal registers, with ties to the main results at the same scale. The free $x,w$, the copies of $y$ and all measurements are main registers. The exact assignment is a graph over its $f$ free coordinates, so the kernel dimension is known and at least $N/\operatorname{polylog}(N)$. The leverage bound follows from this dimension. Restoring ties, retaining the free coordinates and recomputing the graph corrects any assignment with cost in Euclidean distance bounded by a polynomial times the equation residual, since undoing the common halving also has polynomial gain. The [doubling estimate](../hs-actions/dense.md#compiling-linear-constraints) therefore gives an inverse-polynomial positive singular gap regardless of $M$. No gap for the difference of the two tables is assumed. All search and verification costs total $\widetilde O(n)$.

## A small check and a boundary

Take 32 positions $(x,i)$ with $x$ a bit and $0\le i<16$. Send four edges, for $0\le r<4$, to
$$
          (x\mathbin{\mathrm{xor}}((i+r)\bmod 2),\ (4i+r)\bmod16).
$$
For the four choices of a two-bit word $a$ sign the edges by $(-1)^{a\cdot\lfloor i/4\rfloor}$ using binary inner products. Take all 16 ordered pairs of choices for two layers. In one layer overlapping distinct columns have different $\lfloor i/4\rfloor$ and zero averaged inner product by character orthogonality. Iterating, the sums of the **unnormalized** Grams over copies at depths zero, one and two are $16I,64I,256I$. For $e_{(0,0)}-e_{(1,0)}$ every two-step endpoint is unique and the raw output has peak one and squared norm 32 in each copy.

The unsigned first layer kills $e_{(0,0)}-e_{(0,4)}$. Even after signing, these two starting positions have identical neighbor sets. This example checks the averaging identity and the distinction between energy and expansion. It gives no asymptotic expansion guarantee. The remaining charged question is whether the short identifying transcript can be used for the [scored motion step](../hs-actions/dense.md#scored-motion-with-no-wide-output-test) without reconstructing a dense table.
