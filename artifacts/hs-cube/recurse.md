# Repeating the correction after rounding to signs

The [panel method](panel.md) bounds the cost of correcting a short
list of bad outputs. A correction leaves a point in the cube. Rounding
it may produce a **different** list of bad outputs. We show that the
Euclidean norm of the overshoot contracts. The key is to spend more
probes per column on the smaller supports arising during rounding.
This buys a second estimate through the transpose.

## Result

Let $A$ be a supplied raw sign Hadamard of order $n$. Give the same
access as in [the panel result](panel.md#claims), namely scalar entries
and products in either orientation on polynomially bounded integers.
Suppose the negative-entry bits of $A$ differ from some unknown binary
matrix of rank at most $r$ in at most $b$ entries per row and per column.
Use given upper bounds $r,b\ge1$ with $r$ polylogarithmic in $2n$.

For **one flat input** and any fixed $0<\gamma<1/7$, the deterministic
algorithm returns signs $s$ with
$$
             \|As/\sqrt n\|_\infty\le\sqrt{2\ln(4n)}
             \qquad\text{if}\qquad b\le n^{1/7-\gamma}.
$$
Known signs of the input can be absorbed into the mask. This costs
$\widetilde O(1)$ products and $\widetilde O(n)$ other operations and
scalar probes, including setup. We use the
[exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement) with
large integer registers. We do not require that $2^r$ be polynomial.

More generally take $m$ real inputs normalized to unit length $u_i$.
Omit zero inputs from all tests, retaining the original $m$ in the
threshold and bounds. Write
$$
 T_{(i,p),j}=A_{pj}u_{ij},\qquad \lambda=\sqrt{2\ln(4mn)},\qquad
 B=mb\le n^{1/7-\gamma},\qquad \max_{ij}|u_{ij}|\le K/\sqrt n
$$
with $K\ge1$ polylogarithmic. As in the
[clipping argument](../hs-transcripts/clip.md), assume a correction
matrix $S$ with entrywise bounds
$$
 \|S\|_{\max}\le K/\sqrt n,\qquad
 \|TS-I\|_{\max}\,B n^{1/4}\le n^{-\eta}                         \tag{1}
$$
for some fixed $\eta>0$. Require products by $S$ on polynomially
bounded arguments to max error $n^{-10}$ within the same cost per
application as for the result below. This can be a promise.
Then the algorithm solves [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
at $\|Ts\|_\infty\le\lambda$ with $\widetilde O(m)$ products by the
table or its transpose and $\widetilde O(mn)$ other work and probes.
The cost includes all uses of $S$.

* For a single input with every $|u_j|\ge1/(K\sqrt n)$ take
  $S=\operatorname{diag}(1/u)A^\top/n$. Here $TS=I$ and one bounded
  transpose product on a sufficiently fine grid suffices.
* If the distinct tests have absolute pairwise inner products at most
  $n^{-\eta}/(B n^{1/4})$, take $S=T^\top$. This includes restricted
  supports satisfying that condition. The construction does not test
  all the pairwise correlations.

All estimates below are for sufficiently large widths with the fixed
parameters. Bounded widths can use the scan. Throughout one can use
the inputs rounded toward zero to denominator $n^{40}$. Keep the
notation $u_i,T$ for the rounded versions. The norms are at most one,
the eventual peak costs at most $n^{-39}$ more on the original bank
and the change in $\|TS-I\|_{\max}$ is at most $K n^{-39}$.

## A predictor valid in both directions

Keep the measured row and column generators $W,C$ from
[learning one side](panel.md#learning-one-side). Use bits throughout
this construction. As there, append a line only when its distance
from the corresponding span is certified greater than $h=(r+1)b$.
There can be at most $r$ appends on each side, by applying a binary
dependence of the ideal lines to the last line of the dependence.
After an append restart the calculation, retaining both lists.

On each axis use $N=100rh$ disjoint bases after discarding at most
$r^2 N$ positions by the panel construction. Let $y_j$ be the column
of $W$ at $j$, in coordinates on the remaining span, and $x_p$ the
analogous row of $C$ at $p$. Give discarded positions zero labels.
Call the two discarded sets $E_W$ and $E_C$ respectively. Write $Y_t$
for the invertible matrix of column labels of the $t$th basis and
$X_l$ for that of row labels of the $l$th basis, written as rows.
The ranks can differ. Empty bases and maps to or from zero spaces
have their usual meanings.

Read the binary submatrices $P_{lt}$ on all pairs of bases and compute
$$
                      D_{lt}=X_l^{-1}P_{lt}Y_t^{-1}.
$$
Check each individual column on these panels. Its $N$ decodings
by the $X_l$ must give the same coefficient vector at least $N-h$
times, or it can be appended to $C$. Indeed a column within $h$
of the span of $C$ meets at most $h$ bases in an error. Make the
same check on every panel row via the $Y_t$.

For each $t$ the matrices $D_{lt}$ are therefore constant on at
least $99\%$ of the indices $l$, by a union bound on the columns
in that basis. The analogous statement holds for each $l$. Write
$D_t'$ and $D_l''$ for these two modes. For independently uniform
$l,t$ we have $\Pr[D_t'=D_l'']\ge0.98$. Each distribution must
put mass at least $0.98$ on one matrix, and these two matrices
must coincide. Call this common matrix $D$. The resulting predictor is
$$
                      M_{pj}=(-1)^{x_p^\top D y_j}.
$$
Here $x_p$ is treated as a column in the formula. This costs
$\widetilde O(n+b^2)$ operations and probes including construction
of the panels.

Set
$$
 H_0=h+r^2N,\qquad R=r^2N+4rh,\qquad H_1=H_0+R.
$$
Two consequences will be used.

1. If more than $R$ distinct rows have more than $H_0$ disagreements
   with $M$, given their indices we can append a line. Take $R+1$
   such indices and read their true entries on the $Y_t$ bases.
   If any row has no mode of frequency at least $N-h$, append it.
   If its mode agrees with its predicted functional, append it too.
   Otherwise discard the rows in $E_C$ for this count. Each remaining
   row differs from its prediction on at least $0.98N-h>N/2$ of the
   bases with $D_t'=D$. On those bases every panel column is predicted
   by its own modal coefficient vector, by the construction of $D_t'$.
   Among at most $rN$ columns some column has more than $h$ observed
   disagreements outside $E_C$, so can be appended. The same argument
   works with the axes interchanged.
2. On a requested support $J$ of size $k\le n/b$, read the true
   entries on the $X_l$ bases of **every column in $J$**. Demand
   frequency at least $N-h$ or append that column. Replace each
   predicted column on $J$ by its modal prediction from $C$.
   This still gives a binary factorization, with the same $x_p$.
   At most $R$ columns can change unless an append is found. Indeed
   any changed column outside $E_W$ already gives the $>N/2$ basis
   disagreements of the preceding count, now on the other axis.
   On the resulting predictor a column in $J$ with more than $H_0$
   errors can itself be appended. More than $R$ rows with more than
   $H_1$ errors on $J$ trigger the first rule using the original $M$.
   These replacements are local to the request and cost
   $\widetilde O(kb+n)$.

The counting argument only uses failures actually found. It does not
assert that the prediction already agrees with all but $R$ physical
rows. When $k>n/b$ use $M$ unchanged. In both cases write $\widehat T$
for the predicted tests using the corresponding sign matrix.
For a vector $z$ supported on $J$, $\|z\|_\infty\le1$, compare the
actual and predicted products and mark every physical row having a
difference larger than
$$
                     e=2H_1 K/\sqrt n
$$
on some input. This certifies more than $H_1$ discrepancies on each
marked row. Unless restarting, let $F$ comprise the tests of all the
marked rows, so $|F|\le mR$. The products are exact for the grid
vectors below. In particular there is no testing over unknown labels.

## Signing one support

On any nonempty $J$ we can obtain signs $z$ there, zero elsewhere,
with a decomposition
$$
 Tz=g+d,\qquad
 \|g\|_\infty\le D_0 K\sqrt{k/n}+e,\qquad
 |\operatorname{supp}d|\le mR,\qquad
 \|d\|_2\le
 \begin{cases}
   \widetilde O(\sqrt{B/n}\ k^{3/4})& k\le n/b,\\
   \widetilde O(\sqrt B\ k^{1/4})& k>n/b .
 \end{cases}                                                       \tag{2}
$$
Here $D_0$ is a polylogarithmic cap. Only $z$ is needed for rounding.
Use the [signed merge](panel.md#a-signed-comparison-on-the-predictor)
to obtain
$$
 \|\widehat Tz\|_\infty\le D_0 K\sqrt{k/n}=:P_k,\qquad
 \|\widehat Tz\|^2\ge\sum_{j\in J}\|\widehat T e_j\|^2=\|Tz\|^2 .
$$
For the cap divide the tests by $K\sqrt{k/n}$, evaluating integer
power sums before rescaling. Use negative weights on the unscaled
squares. The last equality follows from column orthogonality on
each input. Mark $F$ as above, take $d=(Tz)_F$ extended by zeros,
and put $g=Tz-d$. With $w$ equal to $\widehat Tz$ off $F$ and zero
on $F$, dropping a nonpositive square gives
$$
          \|d\|^2\le mR P_k^2+2\langle w,(\widehat T-T)z\rangle.      \tag{3}
$$
For any support the second term is at most $2mnP_k e$, proving the
larger-support bound.

When $k\le n/b$, compare the predicted and actual transpose
products on each $w_i=(w_{ip})_p$ **before** multiplying by $u_i$.
If a difference at a column in $J$ exceeds $2H_0 P_k$, append that
column by the second panel rule. Otherwise
$$
       2\langle w,(\widehat T-T)z\rangle
          \le 4H_0 P_k\sum_i\sum_{j\in J}|u_{ij}|
          \le 4mH_0 P_k K k/\sqrt n .
$$
This proves the first bound of (2). In particular the potential
loss $n e$ from summing an entrywise forward error has been
replaced by a quantity proportional to $k$. The check uses just
one actual transpose product per input.

## A sharp starting point with a controlled deficit

We need a sharper bound than the cap in (2) for the first signing.
Use the original $M$ for the entire
[grid walk](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions)
on the predicted tests. We modify its scalar potential and signed
comparison. Here are the details to keep the loss independent of
the number of states.

Use that walk's $L,C,D,K_{\rm walk},h_{\rm walk},T_{\rm walk}$, with
$B_{\rm walk}=2CD$, step size $\theta=h_{\rm walk}=1/K_{\rm walk}$
and $T_{\rm walk}=128L/\theta^2$. Write $x$ for the current walk
point, $W_r$ for its upper weights, and $J_t$ for the survival
term at step $t$. Initially $\sum W_r\le1$ and $J_0=1/10$.
Include the rows of $\widehat T$ on the live coordinates in every
cap calculation, increasing the logarithmic parameter for the
number of tests if necessary. Thus each sign direction $\xi$,
zero on frozen coordinates, has $\|\widehat T\xi\|_\infty\le D$.
All visited points have $\|\widehat T x\|_\infty\le P$ for
$P=1+T_{\rm walk}\theta D$. Set
$$
 \mathcal L=mR P^2+2mn P e+1,\qquad a=1/(100\mathcal L),\qquad
 q(x)=\|Tx\|^2-\|\widehat T x\|^2.
$$
The first term in $q$ is diagonal, known from the input squares.
After each accepted step do the forward check with threshold $e$.
Unless it finds a restart, the calculation of (3) gives
$$
                 \|(Tx)_F\|^2\le q(x)+\mathcal L ,
                 \qquad q(x)\ge-\mathcal L.                        \tag{4}
$$

Use the potential $\Psi=\sum W_r+J_t+a q(x)$. With $\hat Z_r,\hat v_r$
the rounded direction projection and its row variance in the grid
walk, require
$$
              \sum_r W_r(\hat Z_r^2-\hat v_r)+2a q(\xi)\le0 .
$$
This is one signed merge comparison with coefficient $-2a$ on the
additional squared projections. Their sum at singletons is precisely
$\|T\xi\|^2$ because every live coordinate gets a sign. No genuine
table query is needed in the merge. Each of the two proposed
orientations $x\pm\theta\xi$ is scored using the usual weight updates
and the new potential. Their average $q$ is $q(x)+\theta^2 q(\xi)$.
The grid walk's multiplier and survival estimates therefore give
$$
  \Psi_{\rm next}\le\Psi+12\theta^3 B_{\rm walk}^3\sum W_r
     \le \Psi+12\theta^3 B_{\rm walk}^3(\Psi+1/100)
$$
on choosing the smaller proposal, using (4) at the old point.
Thus $\Psi+1/100\le1.11\exp(128\cdot12\cdot10^{-6})<1.5$.
By (4) this also bounds $\sum W_r+J_t$. The grid survival argument
finishes with signs $s$. The exponential estimate of the walk gives
$$
          \|\widehat T s\|_\infty
                 \le\lambda-\ln(4/3)/\lambda,\qquad q(s)\le150\mathcal L .
$$
All rounded direction tests and extra tests use the common subset
queries of the scan, with separate slices for the different
coefficient grids and with scaling outside the integer calculation.
The terminal bound on the predicted peak uses only $\|u_i\|\le1$.

For a scalar radius $t$ write
$d_t(s)=Ts-\operatorname{clip}_{[-t,t]}(Ts)$, with coordinatewise
clipping. Take $t_0=\lambda-1/(5\lambda)$. Since $e=o(1/\lambda)$,
only the last marked tests can have positive overshoot. By (4)
we have obtained
$$
       |\operatorname{supp}d_{t_0}(s)|\le mR,\qquad
       \|d_{t_0}(s)\|_2\le Q_0:=\sqrt{151\mathcal L}
          =\widetilde O(\sqrt B\,n^{1/4}).                           \tag{5}
$$

## A contraction after a complete dyadic rounding

Set $L_1=\lceil10\ln(2n)\rceil$,
$\Delta=1/(20\lambda L_1)$, $t_j=t_0+j\Delta$ and $Q_j=2^{-j}Q_0$.
Keep the bound $\|d_{t_j}(s)\|\le Q_j$ on the current signs with
at most $mR L_1$ nonzero entries. Stop when $Q_j\le1/(20\lambda)$.
This requires at most $L_1$ rounds by (5). The final peak, even
after restoring the original inputs, is at most $\lambda$.

In an active round put $d=d_{t_j}(s)$, $Q=Q_j$ and
$E=\sqrt{mR L_1}\,Q=\widetilde O(\sqrt B\,Q)$, so $\|d\|_1\le E$.
Compute $c$ within $n^{-10}$ of $Sd$ in max norm and set
$$
      \delta=K E/\sqrt n+n^{-10},\qquad
      w=(s-c)/(1+\delta),\qquad p_j'=(1-s_j w_j)/2 .
$$
Then $\|w\|_\infty\le1$, $0\le p_j'\le\delta$ and
$$
       \|Tw\|_\infty\le t_j+\|I-TS\|_{\max}E+\sqrt n\,n^{-10}
                    \le t_j+\Delta/4 .
$$
Here $E\le\widetilde O(Bn^{1/4})$ and (1) absorbs the logarithms.
In particular $\delta=\widetilde O(Bn^{-1/4})$ is polynomially small.

Round each probability down to the dyadic grid of mesh
$2^{-\lceil2\log_2 n\rceil}$. The peak cost is at most $2\sqrt n/n^2$.
Use [dyadic rounding](../hs-transcripts/clip.md#fast-rounding-from-a-loose-selector)
from this place through $1/2$. At place $\alpha$, use the positions
where the current probabilities divided by $\alpha$ are odd. For
nonempty support choose (2), changing the current cube point by
$2\alpha z$ or $-2\alpha z$. In probability coordinates this means
adding or subtracting $\alpha$ at each selected position. Both
orientations are feasible, and one keeps the total probability from
increasing. Thus the size of each support satisfies
$$
          k_\alpha\le U/\alpha,\qquad
          U=n\delta=\widetilde O(\sqrt{nB}\,Q).                      \tag{6}
$$
Every probability is integral at the end, giving a new sign word.

The contributions of $g$ in (2), summed in max norm, cost at most
$$
   2D_0K\sqrt{U/n}\sum_\alpha\sqrt\alpha+2e\sum_\alpha\alpha
                  =o(\Delta).
$$
Together with the initial clipped point and the grid error these
fit inside radius $t_{j+1}$. The new overshoot is therefore supported
on at most $mR L_1$ tests and has norm at most the sum of the costs
$2\alpha\|d\|$ for the exceptional parts in (2). We bound this sum in
two ranges.

* For $k_\alpha\le n/b$ the total is
  $$
    \widetilde O\left(\sqrt{B/n}\ U^{3/4}\sum_\alpha\alpha^{1/4}\right)
    =\widetilde O\left(B^{7/8}n^{-1/8}Q^{3/4}\right).
  $$
* For $k_\alpha>n/b$, (6) implies $\alpha<bU/n$. The total is
  $$
    \widetilde O\left(\sqrt B\, U^{1/4}
                \sum_{\alpha<bU/n}\alpha^{3/4}\right)
      =\widetilde O\left(B b^{3/4}n^{-1/4}Q\right).
  $$

Both are $o(Q)$ since $Q>1/(20\lambda)$ and $B\le n^{1/7-\gamma}$.
This gives the next bound $Q/2$, completing the induction. In
particular the proof permits a new set of exceptional rows at every
place and round.

## Cost and boundary

Each support signing costs $\widetilde O(m)$ products on bounded
integers and $\widetilde O(mn)$ additional operations and probes,
including all reads for the local replacements. Indeed the
[binary factor codes](../kh-sprint-2026-12-19/h1/factor-codes.md)
work in either orientation of each prediction. Actual forward and
transpose checks use the rounded inputs, signed grid points and the
masked predicted projections with denominators at most
$n^{40}K_{\rm walk}$ before clearing. The $S$ application has its
separate accuracy allowance. No packed register is supplied to an
actual product. There are polylogarithmically many grid steps, rounds
and places per attempt, and at most $2r$ restarts. A final forward
product on the rounded inputs can check the claimed peak with the
$n^{-39}$ allowance.

For a small correction take normalized Walsh of order four and the
all-positive signs, whose transform is $(2,0,0,0)$. Clipping to
radius one discards $(1,0,0,0)$. With $S=T^\top$ and exact arithmetic,
$\delta=1/2$ gives $w_j=1/3$, hence all four probabilities equal
$1/3$. If instead we clip to radius $4/3$, then $\delta=1/3$ and
all four probabilities are $1/4$. At that place choose a word
with two signs of each kind so two probabilities become $1/2$.
At the last place make just one of those two probabilities one.
The resulting transform has all magnitudes one. This illustrates
the conversion, without using the asymptotic estimates at order four.

At the boundary $B=n^{1/7}$ with $b=B$ the two powers in the
contraction give no decay at $Q$ of order one. The smaller-support
bound in (2) used a worst-case transpose error on each active column.
Can one bound their signed sum more tightly? Also, arbitrary
restrictions of a flat bank can make distinct rows identical on its
support, defeating (1) for $S=T^\top$. The result supplies neither
an arbitrary-bank correction nor bounded products on unrestricted
raw tables. General HS remains open.
