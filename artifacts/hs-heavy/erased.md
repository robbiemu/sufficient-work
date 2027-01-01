# An exact transpose residual need not suffice on an orthogonal panel

Consider this possible step in [removing the coarse report](alternative.md).
The missing rows are marked. Write $X$ for those rows, $e$ for their
unknown sums and suppose that the transpose residual $g=X^\top e$ is
known **everywhere**. Read a small set of columns of $X$ spanning its
row-index space, then solve the equations they give for $e$. Can one
do this deterministically from orthogonality, signs, $g$ and scalar
reads of the panel?

**No for rectangular panels.** For sufficiently large dyadic $m$, set
$n=m^{16}$. Given
$$
 X\in\{\pm1\}^{2m\times n},\qquad XX^\top=nI,\qquad
 g=X^\top X\mathbf1 ,
$$
returning $X\mathbf1$ requires more than $n m^{1/32}$ deterministic
adaptive entry probes in the worst case, even with free computation.
The set of $2m$ rows needing answers is known. Some answers can be zero.
In particular even *specifying* a spanning set of $\widetilde O(n/m)$
columns costs more than near-linear probes. Otherwise one could read
all of them and solve for the sums with the displayed data.

This is a boundary for a proposed step. The proof does not complete
$X$ to a square Hadamard, give access to the other rows, or allow
further signed products. The [two-estimate repair](../hs-safe/path.md)
and the [repeated and separated panel algorithm](sampler.md) use
different hypotheses. The result gives no lower bound for the
[HS criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
or for a reduction allowed further reporter calls.

## A pair that still looks equal

We use sign rows $f_1,\ldots,f_m$, a sign word $u$, and mates
$x_1,\ldots,x_m$. All the $f$ and $x$ rows together are orthogonal.
For every $i$,
$$
                  f_i u^\top\ne0,\qquad x_i u^\top=0 .
$$
Give physical pair $i$ the rows $f_i\odot u,x_i\odot u$ in that
order initially. The input
$$
             g=\sum_i (f_i u^\top)(f_i\odot u)^\top
$$
is known before choosing any mates. On both rows of each pair
initially answer from $f_i\odot u$. At a threshold of distinct columns
touched in the pair, *release* it by choosing the entire $x_i$, agreeing
with $f_i$ at every column touched so far. Use the actual pair for
later probes. After the algorithm stops choose the remaining mates
with the same agreement rule.

Take
$$
 p=m^{-15/16},\qquad P=\lfloor pn\rfloor,\qquad
 t=\lceil m^{3/8}\rceil,\qquad q=4mp/t .
$$
At threshold $P$, releasing every pair would cost $mP>nm^{1/32}$.
In an unreleased pair we can interchange the two final rows. All
answers and $g$ stay fixed and two unequal sums change places.

For example take $f=(1,1,-1,-1)$, $x=(1,-1,1,-1)$ and $u=f$.
The physical rows have sums 4 and 0, and $g$ is constant 4. Probes
at columns 1 and 4 (one-based) miss the interchange. Our task is to
make the agreement sites depend on the adaptive probes in many pairs
while maintaining **exact** orthogonality.

## How the completion will work

First build a matrix $Y$ with rows $\mathbf1,f_1,\ldots,f_m,u$, in
that order. The $f_i$ are balanced and orthogonal. Choose $u$ with
evenly many minus signs and
$$
             0<|u y^\top|\le \sqrt n\log n
$$
for every preceding row $y$. Then append one mate at each release,
also including the final choices. Each mate must be orthogonal to
every earlier row. At all prefixes with these rules,
$$
       \|YY^\top/n-I\|\le m^{-4},\qquad
       \text{every row sum is divisible by four}.                     \tag{1}
$$
Here and below matrix norms are Euclidean operator norms. The only
off-diagonal terms in the normalized Gram matrix can touch $u$, and
their Euclidean norm in its row is at most
$\sqrt{m+1}\log n/\sqrt n$.

At each step after $\mathbf1$ we will propose independent signs with
means $b_j$, then condition on the exact new constraints. For $f_i$
and $u$ the means are zero. For a mate, fix some sites at the required
signs and use small biases on the others to make $Yb^\top=0$ before
conditioning. Let $B$ collect these means, with a **zero** first row,
and $N=Y-B$. The means refer to the independent proposals throughout.
We use the following size parameters.
$$
                   d=m^{-1/8},\qquad d_0=m^{-1/4}.
$$

The construction maintains, at each prefix,
$$
 \|B\|/\sqrt n\le d,\qquad
 \|Y_{:,J}\|/\sqrt n\le d\quad (|J|\le 2qn).                          \tag{2}
$$
For the smaller sets of at most $2pn$ sites that have not yet been
frozen in the construction below, it maintains
$$
                       \|Y_{:,J}\|/\sqrt n\le d_0 .                   \tag{3}
$$
For clarity, the proof first specifies the typical estimates used for
$N$, then proves that the conditioning has sufficient probability,
and finally constructs the means and checks (2) and (3). The
probabilistic justification at the end allows adaptive choices of
all the agreement sets.

### Estimates used for the centered rows

For both $a=p,q$ use
$$
    \|N_{:,J}\|/\sqrt n\le C\sqrt{a\log n}\qquad (|J|\le 2an).        \tag{4}
$$
For every row $i$ after the first use
$$
 \left|\frac1n\sum_j N_{ij}
   \exp\left(\mathrm i\sum_{h<i}z_hY_{hj}\right)\right|
       \le m^{-5}\qquad (z\in[-\pi,\pi]^{i-1}).                      \tag{5}
$$
Here $\mathrm i^2=-1$. The constant $C$ in (4) is absolute, chosen
sufficiently large. The deterministic first row fits (4) separately.

## Exact orthogonality in a single extension

Suppose the current $s$-row matrix $Y$ satisfies (1), (2), (5) and
$s\le 2m+2$. Propose independent signs $\xi_j$ with means $b_j$,
fixed at prescribed signs on a set $F$ of at most $2qn$ sites,
with $|b_j|\le1/2$ elsewhere and $Yb^\top=0$. We prove
$$
                        \Pr[Y\xi^\top=0]\ge n^{-C_1m}.              \tag{6}
$$
Unbiased signs with $F$ empty are allowed. The proof uses the
same dyadic summation idea as the [weight path](../hs-safe/path.md#movement-of-the-weights).

### A Fourier bound at every frequency

Write $y_j$ for column $j$ of $Y$. After removing $F$ we need
$$
   \frac1n\sum_{j\notin F}\sin^2(\theta\cdot y_j)
       \ge c\min(1,\operatorname{dist}(\theta,\Lambda)^2),\qquad
   \Lambda=\{(\pi/2)a:a\in\mathbb Z^s,\ \textstyle\sum_i a_i
                       \text{ even}\}.                             \tag{7}
$$
Subtract the coordinatewise nearest multiples $(\pi/2)a$ from
$\theta$, leaving $h$ with $|h_i|\le\pi/4$. For the full average,
twice the left side is
$$
       1-(-1)^{\sum_i a_i}\operatorname{Re}\phi_s,\qquad
       \phi_r=\frac1n\sum_j\exp(2\mathrm i\textstyle\sum_{i\le r}
                                                   h_iY_{ij}).
$$
Expanding one sign at a time multiplies the preceding real part by
$\cos(2h_i)$ and adds
$$
      -\sin(2h_i)\,\frac1n\sum_j Y_{ij}
                        \sin(2\textstyle\sum_{\ell<i}h_\ell Y_{\ell j}).
                                                                    \tag{8}
$$
At the first row the added term is zero. On any terminal interval of
indices $I$, the total absolute contribution using $N$ in (8) is at
most $2\sqrt s\,m^{-5}\|h_I\|$ by (5).

Here is the corresponding bound for $B$. Put $v_r$ equal to the
vector of sines of the partial phases through $r$. If $I$ begins
at $l+1$, then
$$
 \sum_{i\in I} |\langle B_{i,:},v_{i-1}\rangle|^2
 \le C_2\|B\|^2\log^2(2s)
                (\|v_l\|^2+n\|h_I\|^2).
$$
Indeed telescope $v_{i-1}$ from $v_l$ over $O(\log(2s))$ aligned
dyadic intervals in $I$. Apply Cauchy–Schwarz and sum over rows.
Each difference $v_b-v_a$ used contributes at most
$\|B\|^2\|v_b-v_a\|^2$ after summing its row pairings. At a fixed
scale the intervals are disjoint and
$\|v_b-v_a\|^2\le 4\|Y\|^2\sum_{a<i\le b}h_i^2$ by the Lipschitz
bound for sine. This proves the estimate.

When $\|h\|\le1$ use the full interval and $v_0=0$. By (2) and
Cauchy–Schwarz the $B$ contribution in (8) is
$O(d\log(2s))\|h\|^2$. The factors $\cos(2h_i)$ are in $[0,1]$.
Thus for $m^{-1}\le\|h\|\le1$,
$$
             \operatorname{Re}\phi_s
               =\prod_i\cos(2h_i)+o(\|h\|^2).
$$
The product is at most $\exp(-c'\|h\|^2)$. For $\|h\|>1$, take a
terminal interval with $1\le\|h_I\|^2\le 1+\pi^2/16$. Its starting
real part has absolute value at most one and $\|v_l\|\le\sqrt n$.
Now (8) gives $|\operatorname{Re}\phi_s|\le e^{-c'}+o(1)$.
For $\|h\|<m^{-1}$ all $|h\cdot y_j|=o(1)$ and (1) gives the
quadratic bound directly for even parity, and a constant bound
for odd parity.

This proves (7) before deletion. In the quadratic case (even parity
and $\|h\|\le1$) the loss from deletion is at most $d^2\|h\|^2$
by (2). In the constant cases it is at most $2q$. This proves (7).

### The probability at zero

The characteristic function of $Y\xi^\top$ is the product over $j$
of $\cos(\theta\cdot y_j)+\mathrm i b_j\sin(\theta\cdot y_j)$.
Its modulus is bounded by
$$
                \exp\left(-\tfrac38\sum_{j\notin F}
                                      \sin^2(\theta\cdot y_j)\right).
$$
Translation by a point of $\Lambda$ preserves the product. Each
factor gains a sign independent of $\xi_j$ and their product is one
by the row sum congruences in (1).

Integrate with normalized measure on the $2\pi$-torus to obtain the
probability at zero. Outside the balls of radius $m/\sqrt n$ about
$\Lambda$ the modulus is at most $\exp(-c''m^2)$ by (7). In the
ball at zero the logarithm of the product, expanded at zero, is
$$
       -\tfrac12\sum_j(1-b_j^2)(\theta\cdot y_j)^2
                      +O(ns^{3/2}\|\theta\|^3).
$$
The linear term vanishes by the mean constraint. The complex
remainder is uniformly $o(1)$ since $n=m^{16}$. Thus every such
ball contributes nonnegative real part. Within radius $1/\sqrt n$
the real part is bounded below by a positive constant by (1).
Even the inscribed cube there has normalized volume
$(1/(\pi\sqrt{ns}))^s$, proving (6).

## Choosing all the means

The initial unbiased proposals for $f_i$ are conditioned on exact
orthogonality to all previous rows, including $\mathbf1$. For $u$
condition instead on its even number of minus signs and the displayed
nonzero, bounded correlations. This event has probability at least
$1/3$ at large $m$ by the sign-sum tail and the central binomial
bound $O(1/\sqrt n)$ for each zero. Conditions (2), (3) during this
initial part follow immediately from (4). There are no frozen
columns yet.

### Limiting the number of obligations at a site

When releasing mate $x_i$, let $F$ contain the at most $P$ sites
touched in the pair before release and **all previously frozen
sites**. Use $b_j=f_{ij}$ on $F$. On the other sites set
$$
                       b_j=-\operatorname{clip}_{[-1/2,1/2]}
                                               (c\cdot y_j)          \tag{9}
$$
with $c$ chosen below. Count a site once in this step if it was
unfrozen and either in $F$ or clipped in (9). Freeze a site for
future steps once its count reaches $t$. There will be at most $2pn$
counts per step, so there are always at most $2mpn/t\le qn$ frozen
sites. This convention means the restrictions on frozen sites form
a staircase even when the query sets are arbitrary.

By (2) the vector $a=n^{-1}\sum_{j\in F} f_{ij}y_j$ satisfies
$\|a\|\le d\sqrt{2q}$. For $\|c\|\le 4d\sqrt{2q}$ fewer than $pn$
sites outside $F$ can have $|c\cdot y_j|>1/2$. Otherwise take
$\lceil pn\rceil$ such sites. They are unfrozen and (3) gives a
normalized sum of squares at most
$32d_0^2d^2q=o(p)$, impossible.

Choose $c$ minimizing, on that closed ball,
$$
              \frac1n\sum_{j\notin F}\psi(c\cdot y_j)-c\cdot a,
   \qquad \psi'(v)=\operatorname{clip}_{[-1/2,1/2]}(v),\quad
           \psi(0)=0 .
$$
On the boundary the gradient paired with $c$ is positive. Discarding
$F$ and the clipped sites removes at most $2qn$ terms, costing at
most $d^2\|c\|^2$ in the full quadratic form by (2). The remainder
is at least $(1-m^{-4}-d^2)\|c\|^2$ by (1), whereas
$c\cdot a\le\|c\|^2/4$. So the minimizer is interior and its gradient
equation is precisely $Yb^\top=0$.

### Checking the operator estimates

We prove (2), (3) after every extension, assuming (4), (5) through
the new row and the earlier bounds before it. Now $Y$ includes the
new row. Place each $c$ on its row in a strictly lower triangular
matrix $C_*$, padding by zeros, including zero rows in the initial
part. We have
$$
                         B=L-C_*Y+D .                               \tag{10}
$$
Here $L$ is the imposed $f_i$ on $F$, zero elsewhere. The correction
$D$ equals $C_*Y$ on $F$ and on the remaining clipped sites is that
entry times a number in $[0,1]$. Elsewhere it is zero.

Split $L,D$ according to whether the site was already frozen when
the row was added. For their unfrozen parts each column has at most
$t$ entries and each row uses at most $2pn$ sites. Thus
$$
 \|L_{\rm unfrozen}\|/\sqrt n\le\sqrt{2tp}=o(d_0),\qquad
 \|D_{\rm unfrozen}\|/\sqrt n
       \le \sqrt t\,d_0\,4d\sqrt{2q}=o(d_0).
$$
Indeed a matrix with at most $t$ entries per column has norm at most
$\sqrt t$ times the largest row norm by Cauchy–Schwarz. For $D$ use
(3) just before adding the row and the bound on that row's $c$.

Keeping only a staircase of suffixes of rows, one suffix per column,
increases operator norm by at most $O(\log(2m))$. Pad at the bottom
with zero rows to the next power of two, extending each suffix through
the padding. Decompose these suffixes into aligned dyadic intervals,
at most one per scale in each column. At each scale the row
intervals are disjoint and so are the sets of columns assigned to
the different intervals, giving a direct sum of submatrices.
This applies also to strictly lower triangular truncation. On the
set of all frozen columns so far, (4) for the initial $f_i$ and (2)
for the **previous** $Y$ therefore give
$$
 \|L_{\rm frozen}\|/\sqrt n=O(\log(2m)\sqrt{q\log n}),\qquad
 \|D_{\rm frozen}\|/\sqrt n=O(\log(2m))\,d\|C_*\|.
$$
The $f_i$ may be permuted in release order. The last column of $C_*$
is zero, so the previous $Y$ suffices here.

The strictly lower triangular part of $BY^\top$ vanishes by the mean
constraints. Apply this truncation to (10) multiplied on the right
by $Y^\top/n$. By (1),
$$
             \|C_*\|\le O(\log(2m))
               \big((\|L\|+\|D\|)/\sqrt n+m^{-4}\|C_*\|\big).
$$
All terms multiplying $\|C_*\|$ on the right after substitution are
$o(1)$. Since $\sqrt q=O(m^{-5/32})$, we get $\|C_*\|=o(d)$ and
then $\|B\|/\sqrt n=o(d)$. Together with (4) this proves (2).
For a set $J$ of at most $2pn$ still unfrozen columns the frozen
parts vanish identically on $J$. Restrict (10) there and use $Y=N+B$
to get
$$
       (1-\|C_*\|)\|Y_{:,J}\|/\sqrt n
                       \le C\sqrt{p\log n}+o(d_0)=o(d_0).
$$
This proves (3) and finishes the induction.

## Existence on an adaptive transcript

Fix the deterministic algorithm, stopping it at the claimed probe
budget if necessary and extending its decision tree arbitrarily at
unreachable histories. Sample each proposal conditioned as specified,
with the current agreement sites determined from the earlier history.
Stop this construction at a failure of (4) or (5) and pad later
centered rows by zeros. Before such a failure, the preceding arguments
ensure that the next conditioning event has probability at least
$n^{-C_1m}$, uniformly in the earlier history. We check that the
probability of any failure tends to zero.

For (5), conditional on the past **before** imposing the new row
constraints, each fixed complex sum divided by $n$ is a mean of
independent centered terms of bounded magnitude. The probability
of exceeding $m^{-5}/2$ is at most $4\exp(-c n m^{-10})$ by the
exponential bound for bounded variables on both components. Use a
grid of mesh $m^{-8}$ in each coordinate and the Lipschitz bound
for the complex exponential to get (5). The grid size and the
conditioning factor together cost $\exp(O(m\log n))$ per row.

For (4), fix unit vectors $v,w$ in the row space of indices and in a
specified set of column indices respectively, padding with zeros.
Exclude the deterministic first row. Before conditioning each row,
the exponential moment at $\lambda$ of
$v_i\langle N_{i,:},w\rangle$ is at most $\exp(C_3\lambda^2 v_i^2)$
by independence and boundedness. Conditioning multiplies the bound
by at most $n^{C_1m}$. Iterating over the rows, including any padded
zeros, gives the two-sided tail bound
$$
            2\exp(O(m^2\log n)-c_3 T^2)
$$
at threshold $T$ for the bilinear form. Take $1/4$-nets of both
unit spheres, of sizes at most nine to their respective dimensions
by the disjoint ball argument. A bound on the nets gives twice that
bound on the norm by the triangle inequality. Union over all supports
of size at most $2an$, all prefixes and both choices of $a$ in (4)
costs $\exp(O(an\log n))$ for each $a$. Taking $T$ a sufficiently
large constant times $\sqrt{an\log n}$ proves (4) with probability
tending to one, since $pn\gg m^2$.

Consequently there exists a complete transcript with the required
agreements. Randomness was used to establish existence only. The
interchange argument proves the deterministic lower bound.

## What remains available to a reporter

On these two completions a new transpose query with opposite
coefficients on the two rows of the interchanged pair distinguishes
them. The rows disagree on exactly half the columns. Even one
alternating coefficient vector over **all** pairs distinguishes this
particular pair of completions. The proof also leaves open whether a
full Hadamard completion is possible. Can additional bounded transpose
tests find a spanning set on general panels without access to the
remaining Hadamard rows?
