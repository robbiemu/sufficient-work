# The singular gap can track the square root of the active fraction

Consider any [scored request](../hs-transcripts/motion.md#paying-for-a-list)
of the sharp signing walk at dyadic order $d$, with $1\le m\le d$ and
$k_0$ positions after the diagonal screen. Put $b_0=\sqrt{k_0/(md)}$.
Use either of the following searches.

* The [weighted search](../hs-cube/slack.md#the-weaker-request) has
  the stated projector, trace and two output caps.
* The [dense search](dense.md#a-sufficient-problem) has only an
  input box and a residual test, including all three optional promises.

For either search we can construct a polylogarithmic list of trials
of order $\widetilde O(md)$. At least one has the required promise.
In **every** trial the least positive singular value of the square
submatrix is
$$
                      \widetilde\Theta(b_0).                        \tag{1}
$$
This holds also after the specified domain weighting. The construction
allows the following accuracies in the respective searches.

* In the weighted search the relative narrow tolerance $h$ can be
  $1/(\sqrt{md}\,\mathrm{polylog}(md))$.
* In the dense search the **Euclidean** residual tolerance can be
  $b_0/\mathrm{polylog}(md)$.

A successful response gives a scored move. We charge
$\widetilde O(md)$ [exact-real work](../kh-sprint-2026-12-19/h1/scan.md#statement)
and $\widetilde O(m)$ polynomially bounded integer products on the
original table, apart from the searches. Every simulated sign costs
at most one original sign and polylogarithmic work. This applies to
arbitrary supports, input banks and reached weights. The separate
[product step](../hs-cube/slack.md#buying-the-products) for the
weighted search already has a constant gap. We give a dense product
step below too.

In particular both sufficient search problems may require
$$
        \sigma_{\min}^+(C)\ \ge\
          \sqrt{\dim\ker C/N}\,/\,\mathrm{polylog}(N)
$$
using only the square submatrix $C$ of order $N$. In scored trials
this is sharp for the construction. One proposed kernel projection
can be evaluated with $\widetilde O(\sqrt{N/\dim\ker C})$ bounded
products in either search, without any spectral information from
the table beyond this guarantee and the known dimension.

The new gap comes from storing one intermediate of the score, correcting
its two equations together, and selecting the equations directly inside
the square submatrix. The gap is inverse polylogarithmic whenever
$md/k_0$ is polylogarithmic.
For smaller active fractions we prove a matching obstruction for this
construction. We have not obtained that stronger gap on every request
or an algorithm for either search on an arbitrary raw table.

## Keep the two factors of the score separate

Use [the rounded data](../hs-cube/lift.md#implementing-the-request-in-the-walk)
with $a_{ip}=U_i+A[p,\cdot]\odot V_i$. Include the orientation in
$i$ by changing the sign of $V_i$. Pad labels with zeros so their
number $r$ is a power of two, $M=rd$ is a power of four and
$2md\le M<8md$. Write $L=\lceil\ln(4M)\rceil$. Here and below
polylogarithmic constants can depend on the fixed loss exponent of
the search and the walk. All vector norms without a subscript are
Euclidean. Write $T=T_U+T_V$ for the matrix with rows $a_{ip}$
restricted to the retained positions. In particular $T_U$ repeats
the offset on every row. Each row of $T$ has norm at most one, and
$\|U_i\|_1\le\Lambda=\sqrt{2\ln(4md)}$ since before rounding
$|U_{ij}|\le\Lambda |u_{ij}|^2$ for normalized bank row $u_i$.

Write $W_i=\sum_p w_{ip}$ for the rounded masses. Keep positions with
$$
 \sum_i V_{ij}^2\le 8r/k_0,\qquad
 \sum_i(W_i+1/r)|U_{ij}|\le16\Lambda/k_0 .
$$
Each cut discards at most $k_0/8$ by summing. Keep any power of four
$k\ge k_0/8$ that fits and call the set $J$. Put
$b=\sqrt{k/M}$ and $D=k\operatorname{diag}(T^\top\operatorname{diag}(w)T)$,
so $0\le D\le4I$ by the screen and rounding. Let $\mu$ be dyadic
between $\nu/32$ and $\nu/16$ and $0<\theta\le\mu/8$ a dyadic within
a factor two of that upper bound. For a small inverse-polylogarithmic
$\delta$ specified below, take $\Gamma$ the next power of two at
least $32/(\mu\delta)$. At each row $a=(i,p)$ put
$$
 \rho_a=\min(kw_a/\Gamma,1)+\theta b^2/\Gamma,\quad
 \sqrt{\rho_a}\le s_a<2\sqrt{\rho_a},\qquad
 S=\operatorname{diag}(s_a),\quad R=\operatorname{diag}(\rho_a)
$$
with $s_a$ powers of two. Mark $E=\{a:kw_a>\Gamma\}$. Then
$|E|\le k/\Gamma$, $\sum_a\rho_a\le2k/\Gamma$ and
$$
 F=R^{1/2}T,\qquad
 Q=\Gamma F^\top F-D,\qquad
 Q\succeq-4I,\quad \operatorname{tr}Q\le\theta k.                   \tag{2}
$$
We only use the square roots in the analysis.

Use [the geometric bins](../hs-cube/equations.md#data-for-a-trial)
with initial $\Delta=6$, ratio $1-\delta$ and last tried $\Delta\ge\mu$,
where $\delta$ is inverse polylogarithmic. Bin the eigenvalues of
$2\mu I-Q$ into $((1-\delta)\Delta,\Delta]$. Those above $\mu$
contribute at least $(\mu-\theta)k$ and $\sum\Delta\le6/\delta$.
Some bin has dimension at least $\mu\delta k/8$. Intersect that bin with
$\ker T_E$ to retain a space $U$ of dimension at least $\mu\delta k/16$.
On each trial choose dyadics
$$
 |\lambda-(2\mu-\Delta)|\le\delta\Delta/4,\qquad
 2\delta\Delta\le\omega\le3\delta\Delta .
$$

Use the same equations in both constructions, with
$x$ on $J$, $y$ on all $M$ rows and $t$ on $M$ positions. Extend
the second equation by zero outside $J$ except for the term in $t$.
$$
 \begin{split}
 bS^{-1}y-bS^{-1}RTx&=0,\\
 bT^\top y-b\big((D+\lambda I)x+\omega t\big)/\Gamma&=0.           \tag{3}
 \end{split}
$$
Thus $y=RTx$, $t=(Q-\lambda I)x/\omega$. Use $c=1$ for the weighted
construction and $c=b$ for the dense one. The desired primary vector
is $v=cx$, and put $q=ct$. On $U$ we have $\|q\|\le\|v\|$.

**Stability of (3).** For residuals at most $e$ in (3) one can correct
all three vectors at total cost $\widetilde O(e/b)$. Indeed write
$$
 f=R^{-1/2}(y-RTx),\quad
 g=T^\top y-\big((D+\lambda I)x+\omega t\big)/\Gamma .
$$
Then $\|f\|\le2e/b$, $\|g\|\le e/b$. Correct $x$ by adding
$h=(I+F^\top F)^{-1}F^\top f$. Both $h,Fh$ have norms at most
$\|f\|$ by singular values. Recompute $y,t$. The change in $y$ is
$R^{1/2}(Fh-f)$ and that in $t$ is
$$
              \big(\Gamma(g-h)-(D+\lambda I)h\big)/\omega ,
$$
by $F^\top Fh-F^\top f=-h$. No inverse is calculated by the algorithm.
This simultaneous correction is important when $\|F\|$ is large.

For an exact tuple with $\|v\|,\|q\|\le1$,
$$
 \Gamma\|Fv\|^2=\langle v,(D+\lambda I)v+\omega q\rangle\le 14,
 \qquad
 \|y\|_1\le\sqrt{2k/\Gamma}\,\|Fv\|/c .                             \tag{4}
$$
In particular $bS^{-1}y$ has norm $O(b/c)$. We will store
$c\,1_E y/\tau$ explicitly for a small inverse polylogarithm $\tau$.
On $U$ this variable vanishes.

## Implementing the equations without small internal scalings

All Walsh matrices denoted by $W$ below are normalized. Each block
equation is a sum of constantly many order-$M$ normalized sign
Hadamard images of vector variables. We give the implementation
because a small gap for an internal operation can destroy (1).

A logical vector can be stored directly or by a register $u$ with
logical value $D'W_Mu$ for public diagonal signs $D'$. Call the latter
Walsh coordinates. Arithmetic within a representation uses signed
permutations, masks, additions and halvings. In direct storage multiply
an entire arithmetic equation on the left by $W_M$ with any common
column signing. In Walsh coordinates write the equation on the logical
values, giving signed row permutations of $D'W_M$. A mask is half
the sum of the identity and a diagonal signing. Tied copies remove
repeated terms. To convert between representations one needs a
normalized Walsh gate on a direct register. There is an exact
implementation. With $B$ the diagonal signs $(-1)^{\sum_j i_{2j}i_{2j+1}}$
on consecutive bit pairs, $W_M B W_M$ is a sign Hadamard by the
two-bit sum. Thus
$$
                  (W_M B)u'=(W_M B W_M)u
$$
computes $u'=W_M u$. We will convert only vectors of norm
$\widetilde O(b/c)$ on the section (4).

Clear factors of two in a single gate by repeating a term with a
tied copy. Public dyadics use $O(L)$ bits. Apply a diagonal with magnitudes at
most one by reading binary masks from low to high, adding the masked
input and halving at each fractional digit. Handle the endpoint one
separately. For larger bounds first divide the coefficients by a
common power of two and then double up to the output. Intermediate
magnitudes are bounded coordinatewise by a constant times the
larger of the input and output magnitudes. We use these larger gains
only a bounded number of times on a path, all polylogarithmic.

### The offsets

Both $S T_U$ and $S^{-1}R T_U$ can be applied, in either direction,
by public operations with all intermediate gains polylogarithmic.
For either row multiplier $z_{ip}=s_{ip}$ or $\rho_{ip}/s_{ip}$
choose a power $\gamma_i$ of two within a factor two above
$\|z_i\|$, and similarly $\alpha_{ij}$ above $\sqrt{|U_{ij}|}$ at
nonzeros. Distribute coordinate $j$ to $(i,j)$ with weights
$\gamma_i |U_{ij}|/\alpha_{ij}$, sum over $j$ with weights
$\operatorname{sgn}(U_{ij})\alpha_{ij}$, and distribute over $p$
with weights $z_{ip}/\gamma_i$. Zero terms stay zero. The three
families of disjoint maps have squared norms $O(\Lambda)$,
$O(\Lambda)$ and at most one. For the first use
$\gamma_i^2\le16k(W_i+1/r)/\Gamma$ and the second screen.

Here is a stable implementation of each family. In a tree distributing
one scalar to leaves with given coefficients, label every nonzero
internal node by a power of two within a factor two above the norm
of its descendant coefficients. Use the actual signed leaf weights.
Multiply at the root by its label, then use child-to-parent label
ratios on edges. Zero subtrees have zero output. Each intermediate
map down any number of stages has norm at most two after the root
by summing the squared ratios over descendants. Reverse the stages
for sums. All trees of one shape run together by permutations,
diagonals and additions on $M$ slots, masking out unused positions
at each level. Small local errors therefore
accumulate only polylogarithmically, including the binary masks
within each stage. Use these maps on $b x$ and $b S^{-1}y$
respectively, in direct storage. Along (4) every intermediate has
norm $\widetilde O(b/c)$.

### The sign table

Write $H=A/\sqrt d$. For each $j$ put
$\beta_{ij}=\sqrt{k/r}\,V_{ij}$ on $J$, zero elsewhere, so
$\|\beta_{\cdot j}\|^2\le8$. Choose a signed permutation $P_j$ of
$r$ labels as specified below. Set
$$
 \pi_{\cdot j}=W_rP_j\beta_{\cdot j},\qquad
 (\Pi x)_{\ell j}=\pi_{\ell j}x_j,\qquad
 B_*=(I_r\otimes H)\bigoplus_j(P_j^\top W_r).
$$
The direct sum acts on label indices at each $j$. Every entry of
$B_*$ is one original sign times a known sign divided by $\sqrt M$.
We have $B_*\Pi=bT_V$. The entries of $\pi$ are dyadic since
$\sqrt k/r$ is dyadic.

We arrange $\|\pi_{\cdot j}\|_\infty\le L^{O(1)}/\sqrt r$.
Thus $\Pi$ is a public operation. Identify $J$ with its positions
in label zero. Distribute $x_j$ equally into
$r$ slots by binary copying, halving every second level, giving
$x_j/f_0$ with $f_0=2^{\lfloor(\log_2 r)/2\rfloor}$. Then apply
the diagonal $f_0\pi$. The transpose uses the reverse operations.
All partial gains in the copying stages are at most two.

In the weighted version store $x,\Pi x,y$ directly and
$B_*\Pi x,B_*^\top y$ in Walsh coordinates. The two applications of
$B_*$ or its transpose are single block equations. In the dense
version interchange the representations in that sentence, writing
the equations as
$$
             B_*^\top (B_*\Pi x)=\Pi x,\qquad
                    B_* (B_*^\top y)=y .
$$
In particular **the dense version stores $T_V v$ directly**.
Use the input representation of $x$ throughout the distribution
and that of $B_*^\top y$ throughout its subsequent summation by
$\Pi^\top$. At the forward end the diagonal $S^{-1}R$ is applied
before any conversion. The resulting norm on (4) is $\widetilde O(b/c)$
by (4) and the offset bound. At the transpose end the result
$\Pi^\top B_*^\top y$ also has norm $\widetilde O(b/c)$ by the second
equation of (3) and the offset bound. Convert only at these ends.
Likewise $bS^{-1}y$, $bx$, $bt$ can be converted. In the dense
case store $v,q$ directly. Require $v$ to have support $J$ by
computing $v=(b1_J+1_{J^c})x$ with the output restricted to $J$.
This also forces $x$ zero off $J$, with unit gain there. In the
weighted case simply use $x=v$ supported on $J$ and $t=q$.
For the heavy test use $c1_E y/\tau$ in direct storage. In the
dense case convert $b1_E y$ before multiplying by $1/\tau$.

All remaining additions in (3) are on vectors of norm
$\widetilde O(b/c)$ in direct storage. Use the second equation
on the full length, with zero extension as specified there. For the
forward gate in the dense case the support test is performed before
using $x$ elsewhere, or equivalently one can mask $x$ on $J$ throughout.

### Choosing the label order

The following argument keeps every partial sum flat. Put
$d_i=\sum_p\rho_{ip}/k$, so $\sum_i d_i\le2$. Fix $j$ and abbreviate
$\beta_{\cdot j}$ by $\beta$. Arrange the labels in a binary tree so
at every class size $t_0$ the classes satisfy
$$
        \sum_i d_i
          \sum_{h\in C(i),\,h\ne i}\beta_h^2=O(t_0/r).               \tag{5}
$$
Start with singletons. At a level of $n_0$ classes sort their masses
$\sum_{i\in C}(d_i+\beta_i^2)$, pairing the heaviest with the
lightest and so on. The increase on merging is at most the sum of
the paired products, $O(1/n_0)$ by opposite ordering, as total mass
is at most ten. Sum this geometric bound. Use dyadic classes of that
order, so a Walsh frequency block of size $a$ summing out some bits
has dual classes of size $r/a$ in (5). Interchanging bit order is
allowed.

Choose one sign per label so that all raw Walsh sums on every class,
also after dropping any one position, have magnitude at most
$L^{O(1)}$ times the norm of the remaining coefficients. It suffices
to include each full class and the class with its heaviest coefficient
removed. For any other omission use the full bound and the triangle
inequality, since at least half the squared norm remains. These
tests for a fixed $j$ have a known circuit of size $\widetilde O(r)$,
using all disjoint Walsh transforms at each level. Use the
[capped merge on a circuit](../hs-cube/slack.md#extract-a-long-vector-with-both-caps)
on the tests divided by powers of two estimating their nonzero norms
from above within a factor two. The common scalar in $\beta$ may be
dropped, so realized entries have a common dyadic denominator of
$O(L)$ bits. For small $r$ use $L$ for the bit and degree bounds.
This costs $\widetilde O(M)$ over all $j$. The resulting signed
order defines $P_j$ and gives the required bound on $\pi$.

To check a partial sum, write $h_i=(H^\top y_i)_j$ and
$g=W_rP_j h$ at this $j$. For a dyadic block $B$ of $a$ frequencies
the actual sum, up to a factor at most two, is
$$
          \sqrt{r/a}\sum_{\ell\in B}\pi_{\ell j}g_\ell
             =\sqrt{a/r}\sum_i(\beta_i+e_i) h_i.                  \tag{6}
$$
Indeed the entries of $W_r1_B W_r$ on a dual class are $a/r$
times character signs and are zero between classes. Conjugating by
$P_j$ gives the diagonal terms and the off-diagonal signed sums
$e_i$. By the one-omission bounds and (5),
$\sum_i d_i e_i^2\le L^{O(1)}/a$. The full sum
$\sum_i\beta_i h_i$ has magnitude $\widetilde O(b/c)$ by the
transpose end bound. Also
$$
             |h_i|\le \sqrt{k d_i/d}\,\|(Fv)_i\|/c
$$
by Cauchy–Schwarz over physical rows. A second Cauchy–Schwarz in
(6) bounds the error term by $\widetilde O(b/c)$. The initial $g$
itself has this peak by (4) and flatness of $B_*$. Thus all stages
of the summation, including the individual signed or masked terms,
have peak $\widetilde O(b/c)$.

For example, with four labels, $P_j=I$ and $\beta=(1,0,0,0)$,
the two frequencies $\{0,1\}$ give $(h_0+h_2)/\sqrt2$ in (6).
The complete sum is $h_0$. A bound on that sum alone gives no
bound on $h_2$. Ordering the labels controls how much weight can
be paired with the large coefficient before one invokes the signed
Walsh estimates.

### Individual block terms

We specify the sign choices left open in the wiring. In a block
equation write the terms as $F_j u_j$ on physical registers. For
each equation choose a normalized sign Hadamard $G$ on the left.
On (4) we require the following bounds, allowing polylogarithmic
factors.

| Construction | Physical registers | Individual terms |
|---|---|---|
| Weighted | $\|u_j\|\lesssim1$ | $\|F_j u_j\|_\infty\lesssim b$ |
| Dense | $\|u_j\|_\infty\lesssim1$ | $\|G^\top F_j u_j\|_\infty\lesssim1$ |

Here $\lesssim$ allows powers of $L$. For the weighted version
the norm bound follows from the stage gains and (4). Choose $G=W_M$
in this version. For the dense version take $G=W_M$ for direct
arithmetic, cancelling its left Walsh. Small-norm conversions and
the offset operations already meet the respective bounds. The
forward output of $B_*$ in logical coordinates has peak at most
$b/c$ since it equals $(b/c)T_V v$. The backward output and its
partial sums satisfy (6). For arithmetic on these outputs the
weighted version uses signed row permutations in Walsh coordinates.
The dense version uses direct arithmetic. For $y$ and its masks
the weighted version can use any sign Hadamard by (4), and the
dense version can use Walsh coordinates with $G=W_M$ by the same
$\ell_1$ bound. This covers the dense equation $B_*g=y$ as well.
For the heavy test in the weighted case use its support of size
at most $k$ and its norm from (4).

The remaining large vectors in the distribution of $x$ have the
form $z_{\ell j}=a_{\ell j}v_j/c$, with known columns of norm
$\widetilde O(1)$, including each signed permutation or mask used
there. The label operations keep $j$ fixed. For any constantly
many such terms choose a common diagonal signing $D'$ with
$$
                   \|W_M D' z\|_\infty\lesssim b/c .
$$
Indeed choose signs within each $j$ by the known Walsh selector
for the $r$ labels, then sum over $j$ using
$\|v\|_1\le\sqrt k$. Use this signing on the left of each direct
arithmetic equation in the weighted case, in the form $W_M D'$.
In the dense case choose the physical storage $W_M^\top D' z$
of each such vector, and choose $G=D'W_M$ separately per equation
to give this bound on its individual terms after $G^\top$.
This includes the equation $B_*^\top (B_*\Pi x)=\Pi x$, whose two
logical terms agree. For sparse $t$ the same bounds follow directly
from its support in an exact tuple. For every tie one can choose
a single safe block by the same rules, using identical representations
for the two copies.

In both cases each term of every arithmetic equation can thus be
read as a single signed and permuted sign Hadamard image, counting
mask expansions separately. Residuals bounded in **Euclidean**
norm by $e$ on all these equations allow correction of the whole
assignment at cost $\widetilde O(e/b)$. To see this first substitute
copies. Correct the forbidden part of $x$ in the dense construction
at cost $\widetilde O(e)$ by the equation defining $v$. Recompute
all gate variables on the three current inputs to get (3) to
$\widetilde O(e)$, by the stage bounds and orthogonal representations.
Apply its simultaneous correction and recompute once more. This
argument needs no box assumption.

## A square compression that retains the gap

The [previous doubling](../hs-cube/equations.md#imposing-the-half-supports)
uses a Gram compression and squares the smallest singular value.
Here the two sides can be different. We describe all dimensions
to avoid a rectangular submatrix in the search.

Use two independent copies of the trial. Include $P_0$ tied primary
registers per copy counting the original, in the representation of
$x$, with $P_0$ a polylogarithmic power of four. Use full registers
except for the one $v$ per copy restricted to $J$. All variables
other than the free one per copy have one full defining equation
each. This count includes the two equations (3) for $y,t$, the
dense equation defining $v$, and all ties and gate outputs.
The free register in the dense case is the one for $x$. Add
full zero registers with their defining equations until with $V$
registers, $p=2V-2$ is a power of two.

Use two slots per register, with the plus slot carrying its
support restriction and the minus slot full. Take $V$ block rows
imposing equality of pairs. Use $({\bf1}{\bf1}^\top-2I)$ on their
differences after a safe block on each register. Its least singular
value is at least one for $V\ge3$. In the dense case use $W_M$
as these blocks and as the left $G$. Take $V-2$ further rows for
the equations, using the specified coefficient on both slots
when present and an opposite pair of safe blocks elsewhere.
For an absent term in the dense case use the left $G$ and its
negative, giving back the physical register after $G^\top$.
Thus a residual bound on these $p$ block rows bounds each original
equation to the same accuracy up to polylogarithmic factors, by
substituting the plus slots for the minus slots.

Let $s$ be a sufficiently large power of four, polylogarithmic in
$M$. Index the $2V$ slots by distinct $j\in[0,s)$ with a common
zero first bit. Use the [three-stage matrix](../hs-cube/equations.md#one-raw-sign-hadamard-with-selected-equations)
in normalized form, with $N=Mps$,
$$
  K[(a,l,i),(j,f,t')]=W_s[l,j]\,F_{aj}[i,t']\,W_p[a,f].
$$
Here $a$ indexes block rows. We may multiply each column block by
a fixed sign below. Unused blocks are Walsh. Use $f=0$ with the
slot supports on the input, a set $X$ of $pM+2k$ positions.
Take the second sign Hadamard
$$
  J_*[(a,l,i),(h,g,t')]=W_p[a,h]\,D_s[l,l]W_s[l,g]\,G_a[i,t'],
$$
where $G_a$ is the chosen left block for row $a$ and $D_s$ is the
diagonal of paired-bit signs as before. These are orthogonal by
their factorizations.

In $J_*^\top K$ the inner sum over $l$ gives
$(W_s D_s W_s)[g,j]$, of modulus $1/\sqrt s$. Correct the column
block signs of $K$ so these coefficients are positive at $g=0$.
At one other $g\ne0$ the signs also agree on all active slots.
Indeed the ratio to the zero row is a character times a constant
sign by the paired-bit formula. Choose the character of the fixed
zero bit. Select all $pM$ positions at $g=0$ and any $2k$ positions
at this other $g$, giving a set $Y$ of size $|X|$.
The first $pM$ outputs, after inverting the $h$ Walsh and the
$G_a^\top$, are the desired block rows divided by $\sqrt{ps}$.
The extra outputs are redundant up to sign.

Take the normalized order-$2N$ sign Hadamard and the selected inputs
$$
             \mathcal H=2^{-1/2}
                  \begin{pmatrix}K&J_*\\ K&-J_*\end{pmatrix},
             \qquad x_0=(u,w),\quad u\text{ on }X,\quad w\text{ on }Y^c .
$$
Write $C$ for the last output half on these $N$ allowed inputs.
Then
$$
                 \sqrt2\|C x_0\|=\|J_*^\top K u-w\|.               \tag{7}
$$
The kernel consists precisely of the two exact trial assignments
and $w=J_*^\top K u$. Correcting the block residuals as above and
then recomputing $w$ bounds distance to this kernel by
$\widetilde O(\|C x_0\|/b)$. This proves the lower bound of (1).

For the dense input box observe that every coordinate of $w$ is a
sum with coefficients of magnitude $1/(p\sqrt s)$ of individual
$G_a^\top F_{aj}u_j$ coordinates over $a,j$. Thus the bound in
the table carries over with a factor at most $2V/\sqrt s$.
In the weighted case set the weight to $1/\sqrt{P_0}$ on all
primary slots and on $w$, one elsewhere. Write $D_*$ for this
weight. For $\|D_* x_0\|\le1$ on the kernel the primary repetitions
give $\|v\|\le1$, also $\|q\|\le1$, in each copy. The input row bound
on $w$ follows from the same formula by $\|u_j\|\le\sqrt{P_0}$,
taking $s\ge (2V)^2P_0$. Other inputs obey the bound by their
weights or by the repetitions. The wide output equals $\sqrt2 K u$
there. For $Z=D_*^{-1}\operatorname{proj}_{\ker(CD_*^{-1})}$ we
therefore have
$$
       \|Z\|_{2\to\infty}\le1,\qquad
       \|A_+ Z\|_{2\to\infty}\le b'=\sqrt{l/N},\qquad
                  l=L^{O(1)}k .                                 \tag{8}
$$
Indeed sum the individual weighted term bounds with coefficients
$1/\sqrt{ps}$, choosing $l$ to cover the squared polylogarithmic
factor times $(2V)^2 k$. Increase $s$ if needed for $l\le N$.
All such choices are independent of the actual solution. The
lower gap estimate persists after weighting since $\|D_*\|\le1$.

### Why the active fraction remains in (1)

Take a unit eigenvector $a$ of $Q$ for its smallest eigenvalue
$\ell\in[-4,\theta]$. In one copy take
$$
       (x,t)=\frac{((\ell-\lambda)a,-\omega a)}
                    {\sqrt{(\ell-\lambda)^2+\omega^2}},\qquad
                y=RTx .
$$
Compute all wires exactly, leaving only the second residual in (3)
of size $b\sqrt{(\ell-\lambda)^2+\omega^2}/\Gamma$. Use zero in
the other copy and set $w$ to the allowed part of $J_*^\top K u$.
By (7) the total residual is $O(b)$, as the repeated output positions
add at most the same norm. The pair $(x,t)$ is a unit vector
orthogonal to every exact pair, by symmetry of $Q$. Hence distance
to the kernel is at least one in original coordinates, and also
in weighted coordinates by all the primary copies together and
one $t$ register. This proves the upper bound of (1). For example,
at $Q=0,\lambda=0$ the test takes $x=0,t=-a$. Its residual is just
$b\omega/\Gamma$ before inserting the block rows. On the kernel
$t$ must vanish. Improving only the arithmetic gates cannot remove
this loss.

## Evaluating a proposed projection

There is a product bound on **every** trial, even without a supplied
circuit. Given one polynomially bounded vector, apply the orthogonal
projector onto the kernel of $B=C$ or $B=CD_*^{-1}$ to any fixed
inverse-polynomial Euclidean accuracy using $\widetilde O(1/b)$
bounded integer products by the trial and its transpose, and
$\widetilde O(M/b)$ other work. These are products by the lifted trial. Simulating them uses
$\widetilde O(m/b)$ bounded products by the original table in total.
For $md/k_0$ polylogarithmic this
also verifies the [short row filter condition](../hs-cube/slack.md#constructing-one-direction-without-a-basis)
with a common polynomial.

Indeed take $a\ge1$ the polylogarithmic upper bound on $\|B\|$
from the weights, and $0<\zeta<a/2$ the lower bound in (1)
decreased if necessary. Set
$$
    L_B=\frac{(a^2+\zeta^2)I-2B^\top B}{a^2-\zeta^2},\qquad
    c_*=\frac{a^2+\zeta^2}{a^2-\zeta^2}=\cosh u .
$$
On the positive spectrum of $B^\top B$, $L_B$ lies in $[-1,1]$.
On the kernel it acts by $c_*$. Thus $T_j(L_B)/T_j(c_*)$, for
the ordinary Chebyshev polynomial, is a contraction fixing the
kernel and suppressing its complement by at most $2e^{-ju}$.
Here $u=\ln((a+\zeta)/(a-\zeta))\ge2\zeta/a$.

Use the three-term recurrence divided at each step by $T_j(c_*)$,
with those scalar normalizers computed exactly. A local vector error
at step $i$ is multiplied at step $j\ge i$ by
$T_i(c_*)U_{j-i}(L_B)/T_j(c_*)$, for the second-kind Chebyshev
polynomial. Its norm is at most $2(j-i+1)$. The scalar ratio is
at most $2e^{-(j-i)u}$, while $|U_t(z)|\le(t+1)e^{tu}$ for
$z\in[-1,1]\cup\{c_*\}$ by summing $e^{(t-2h)v}$ over
$0\le h\le t$ with $z=\cosh v$ and $v$ purely imaginary or $u$.
This proves the bound with $j=O((a/\zeta)\ln M)$ and any sufficiently
small inverse-polynomial local error. The vectors stay polynomially
bounded. Rounding each product input to a sufficiently fine polynomial
grid gives that error by orthogonality, with only polynomial integer
numerators. Choosing a source whose projection has the required
length and coordinate bounds remains a separate task.

## Paying for the primary length and the score

We spell out the order of parameter choices. Fix a large constant
$C_0$ and write $A_0=L^{C_0}$, taking it large enough for the
following bounds.

* On the good subspace $U$ of one copy, with $\|v\|\le1$, every
  physical dense coordinate has magnitude at most $\sqrt{A_0}$.
  In the weighted version $\|D_* x_0\|^2\le A_0$ on this subspace.
* For an exact tuple of either construction with peak at most two,
  in both copies together,
  $$
        \|x_0\|^2\le
             A_0 c^{-2}\left(P_0\sum\|v\|^2+k\right).             \tag{9}
  $$

Here $C_0$ can be chosen independently of the inverse-logarithm
exponents in $\delta,\tau$ and of the polylogarithmic exponents
in $P_0,\Gamma$. To check this, on $U$ we have $\|q\|\le1$,
the heavy test is zero and all bounds in (4), (5), (6) and the
offset estimates are uniform. For (9) use the actual $v,q$
boxes to get $\|v\|,\|q\|\le2\sqrt k$. By homogeneity (4) and
the stage estimates give each ordinary wire norm at most
$L^{O(1)}\sqrt k/c$. The heavy test can have norm at most
$2\sqrt{|E|}$ by its own box. Use a mask before amplifying it.
All diagonal intermediates are bounded by their input and output
envelopes as above. Use division by $\Gamma$ in (3), and never
multiply by $1/\omega$. The counts of ordinary wires are bounded
by fixed powers of $L$ by the binary stages, even with $O(L)$-bit
dyadics. The primary duplicates use direct ties only. Finally
$\|w\|=\|u\|$ on the kernel. In the weighted unit calculation
the full $w$ block and primary repetitions are discounted. In
the dense one use the chosen padding for $w$. These observations
give both estimates.

Take $W_*$ a fixed log power bounding the prescribed loss $W$
at order $N$ (eventually $N\le M^3$), and put
$$
         \alpha=\frac{\mu\delta}{32 A_0 W_*},\qquad
         S_0= P_0\,\frac{\mu\delta k}{32 A_0 c^2}.
$$
Choose $\delta$ sufficiently small that
$10\delta\sqrt{8A_0/\alpha}<1/4$, possible with inverse
polylogarithmic $\delta$ since $\alpha$ is linear in $\delta$.
Choose $\Gamma$ as above, $P_0\ge 16 A_0/\alpha$ and
$\tau$ a reciprocal power of two so small that $100 A_0\tau^2/\alpha<\mu/8$.
All choices can be dyadic with slack. Increase $l$ to cover $S_0$
in the weighted case and the padding to cover all prescribed sizes.

In the weighted case each unit vector of $D_* x_0(U)$ is expanded
by $Z$ to squared length at least $P_0/A_0$ by the primary copies.
Thus $\|Z\|_F^2\ge S_0$ and $l/S_0$ is polylogarithmic. In the
dense case each tuple on that subspace before weighting has
squared length at least $P_0\|v\|^2/b^2$. Its coordinate leverages
are therefore at most $A_0 b^2/P_0\le\dim U/S_0$. We have
$N/S_0$ polylogarithmic. On the full kernel the primary and $t$
registers bound $\|v\|,\|q\|$ by $b$ for a unit tuple. Thus the
full leverage bound is $\widetilde O(b^2)$ by the dense coordinate
estimates, now allowing even the factor $1/\tau$. The kernel has
dimension $2k$ and $\dim U\ge\mu\delta k/16$. This verifies the
dense promises.

Ask for squared length $S_0/W$. In either construction it is at
least $P_0\alpha k/c^2$. Use the unweighted gap to make the distance
from the reply to some exact tuple at most $\epsilon$ in Euclidean
norm, with $\epsilon$ an arbitrarily small inverse log power.
In the dense case this uses residual $b/\mathrm{polylog}(M)$.
In the weighted case the narrow cap $h b'$ gives norm at most
$h\sqrt l$, so this costs
$h=b/(\sqrt k\,\mathrm{polylog}(M))$ by (1) and (8).

For clarity, check the wide peaks in the weighted case on the
actual reply. Adding the two output halves bounds
$\|K u\|_\infty$ by $O(W b')$. Inverting the $l$-index Walsh of
$K$ bounds the individual block outputs by $O(\sqrt{ps}\, W b')$,
which is $b L^{O(1)}$ by (8). In particular this holds on the
slot of the forward sign gate. Recompute just the public distribution
of the actual primary $x$. The error in that gate input is at most
$\widetilde O(h\sqrt l)$ from (7) and the **forward** stage bounds,
before any simultaneous correction in (3). It is at most $b$.
Hence $T_V v$ has polylogarithmic peak on the actual primary since
$B_*\Pi x=b T_V v$ in this version. Changing to the nearby exact
primary costs at most $\epsilon$ in this last peak, by unit row
norms. In the dense case $T_V v$ is stored directly on the exact
tuple. In both cases the offsets are bounded by $2\Lambda$ via
the primary box.

The nearby tuple has peak at most two and at least half the required
squared length. By (9) some copy has
$\|v\|^2\ge\alpha k/(8A_0)$. Its marked affine projections obey
$|(Tv)_a|\le 2\tau$ since $\rho_a\ge1$ there. With $q$ supported on
$J$, (3) gives
$$
 \frac{v^\top Q v}{\|v\|^2}
 \le 2\mu-\Delta+\delta\Delta/4
           +6\delta\Delta\sqrt{8 A_0/\alpha}
 \le 2\mu-\Delta/2 .
$$
Restoring the original weighted Gram at scale $k$ raises this
quotient by at most $4k\tau^2/\|v\|^2<\mu/8$ since only marked
weights can exceed their replacements. Read the actual $v$ slots
on both copies and try both. On the qualifying copy the change in
$v$ is at most $\epsilon$ in norm, changing each affine projection
by at most $\epsilon$ and the quotient by $\epsilon L^{O(1)}$.
For the latter bound use the polylogarithmic peaks, total weight
one, $\|D\|\le4$ and the length lower bound. Choose the exponent
of $\epsilon$ last. The grid perturbations are negligible and
$k_0/k\le8$, giving the target $2\nu$ with slack. Divide by a
common polylogarithmic bound on both peaks. The surviving fraction
of squared motion is inverse polylogarithmic.

Use [the product checks](../hs-cube/lift.md#implementing-the-request-in-the-walk)
on the extracted candidates with slack in length, cap and score.
A solver can be time limited on every trial, so its behavior on a
failed promise is immaterial. All masks, orders and sign choices
use $\widetilde O(M)$ work. Block products in either orientation
use $\widetilde O(m)$ original integer products and
$\widetilde O(M)$ other work by the displayed factorizations.
For these products use raw Walsh and sign blocks, clearing their
common normalizations. Only constantly many raw transforms occur
on a path of $K$ or $J_*$, so arguments remain polynomially
bounded. The trial data and checks have the same charges.
This gives the stated bounds for [cumulative motion](../hs-transcripts/motion.md#paying-for-a-list).

## A well-conditioned line for buying products

For the dense product step take $M=d$ or $2d$ so it is a power
of four. Use a full register $v$ and the single equation
$$
                   v=q^{-1}\sum_{\ell=1}^{q} S_\ell v ,
$$
where $q$ is the next power of two at least $\log_2 M$, the first
$\log_2 M$ permutations flip one bit each and any remaining ones
are identities. The Walsh eigenvalues of the difference map are
$2|j|/q$ for Hamming weights $|j|$. The kernel consists of
$v=t\mathbf1_M$ and the gap is $2/q$. Use binary averages.
Compute and store
$$
              z=(W_{M/d}\otimes H)v/\sqrt M .
$$
First halve to form $v/\sqrt M$, then use a normalized sign
Hadamard equation and the Walsh conversion. At $t=1$ every
intermediate of the averages and chain has peak at most one
and the transform stages have norm at most one. The first $d$
entries of $z$ equal $A\mathbf1_d/d$.

Use the square compression with one full equation per full
register including the one for $v$. Thus $p=2V$, taking $V$ a
power of two by zero padding, and no extra $2k$ rows are needed.
The same left-block choices preserve the dense coordinate bounds
up to polylogarithms. The singular gap is inverse polylogarithmic
by (7), the averaging gap and the contraction stages. The line
has squared length at least $M$ at $t=1$ from $v$ alone, so its
leverage is $\widetilde O(1/M)$. Give the corresponding dense
promise $S_0=M/\mathrm{polylog}(M)$. A residual
$1/(d\,\mathrm{polylog}(d))$ suffices. The gap places the reply
within $1/(d L^C)$ of the line for any fixed large $C$ by choice of
the tolerance. Its length forces $|t|$ inverse polylogarithmic.
Using the mean of the $v$ register for $t$ gives the row sums by
rounding $dz/t$, with error below $1/2$ for large $C$. Column signs,
differences and binary expansion recover all bounded products, also
in the transpose orientation.

## Scope

At $M=16$ the four bit flips give gap $1/2$ on the complement of
the constant line. A single permutation cycling all sixteen entries
would instead have a smallest positive singular value
$2\sin(\pi/16)$, of order $1/M$ as its length grows. Averaging
the bit flips keeps the cost of enforcing the line polylogarithmic.
For scored motion, the obstruction following (8) persists even for
exact arithmetic. Can one use the scale $\sqrt{k_0/(md)}$ to obtain
one direction without resolving every small singular value?
A raw solver with the stated guarantees would imply
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
by the charged constructions above and the existing scan when
$m\ge d$ or the order is bounded. Neither the line nor (1)
supplies such a solver.
