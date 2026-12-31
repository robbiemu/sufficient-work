# How many bits can be read on an error-free first call?

Fix the [flat initial packet call](marginals.md#the-physical-request)
and the public parameter exponents. There is a constant $\kappa>0$
such that for every sufficiently large dyadic $d$ the
[common moment conclusion](higher.md) holds through order
$$
             K=\left\lfloor\kappa
                        \sqrt{\frac{\ln d}{\ln\ln d}}\right\rfloor .
$$
In particular, on each supplied table for which the call is promised
there is a law on physical replies with **zero extra errors**, with
the same moments through degree $K$ for all the tables. As before, we
can match up to $K$ public bits jointly with up to $K$ distinct test
rows, with one exact boxed witness per reply. The laws may depend on
the table. No efficient sampling claim is made.

## Adaptive bits and fresh trials

For a deterministic tree reading individual physical bits, fix one path
and multiply $b_j$ for each set answer and $1-b_j$ for each clear answer.
This is the path indicator, even with adaptive indices or repeated reads.
At depth at most $K$ its expectation is common. Thus the entire path
distribution agrees, and any path of positive probability is realizable
on every table. A degree-$K$ real polynomial threshold with a fixed tie
rule also cannot force opposite decisions, by equality of expectations.

For any fixed finite number of fresh trials one can use the corresponding
laws independently, with up to $K$ bit reads **per reply**. The tree
may even choose later public calls from earlier answers if each call on
the path is of this form and promised on the tables being compared.
Along a fixed path the calls are specified and its probability is the
product of the expectations of the individual reply indicators. For
fixed calls, polynomial expectations also agree for degree at most $K$
in each reply separately. These conclusions allow a common prior raw
transcript. They impose no consistency of hidden witnesses across calls.
They leave general decoding, calls at changed walking states and
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) open.

## Parameters and costs

We give the modifications to the [fixed-order proof](higher.md),
using its notation and equation numbers. Write $\ell=\ln d$ in this
note and $k=K+1$. In the estimates take $k\le\sqrt\ell$. All constants
in $O(\cdot)$ are independent of $k,d$ and the table, with the public
parameter exponents fixed. We keep losses down to $\ell^{O(k^2)}$
before comparing them with a fixed power of $d$. A sufficiently small
$\kappa$ makes each of the finitely many such bounds used below at most
$d^{1/100}$, since $k^2\ln\ell\le4\kappa^2\ln d$ eventually. When taking
high moments we make this comparison on the norm **before** raising to
the moment power.

Use
$$
 D=100k^2,\qquad U=\sqrt{D\ell},\qquad J=100k,\qquad
 p_*=100k^2,\qquad \rho=100Dk .
$$
Here $J$ controls input quadrature, $p_*$ controls smoothness and
$2\rho$ is the high moment used for both probability bounds. Two
further changes will keep the number of graph choices small. We
group the external sites at distance $4K$ and restrict each $\Gamma$
in (4) to sets $E$ satisfying
$$
                 \sum_{e=(u,v)\in E}\operatorname{dist}_G(u,v)
                                \le 2K .                         \tag{8}
$$
The double edges $Q$ are unchanged.

### Inputs and their tails

Use the [quadrature and product basis](higher.md#bounded-inputs-and-sparse-public-functions)
with $J+1$ nodes. The orthonormal polynomials are
$\mathrm{He}_j/\sqrt{j!}$ through $J$ by exactness through $2J+1$.
The nodes have magnitude at most $2\sqrt J$. Indeed the recurrence
$\mathrm{He}_{j+1}=x\mathrm{He}_j-j\mathrm{He}_{j-1}$ gives
$\mathrm{He}_{J+1}$ as the characteristic polynomial of the symmetric
tridiagonal matrix with zero diagonal and off-diagonal entries
$\sqrt1,\ldots,\sqrt J$. Bound its norm by the maximum absolute row
sum. The recurrence also bounds the basis peaks at the nodes by
$\ell^{O(k)}$, and the quadratic functions $W_e$ by $\ell^{O(1)}$.

With $v=\sqrt2\,aX$ the input and residual peaks are
$O(\sqrt{J/\ell})=o(1)$ by the promised-bin bound. Since
$M/s_0\gtrsim\ell$ and $W_N\gtrsim\ell$, we have
$aU=O(k/\sqrt\ell)=o(1)$ for the stated choice of $K$. Thus the test
box holds on $\max_i|Y_i|\le2U$. The probability of missing the length
condition $\sum_j X_j^2\ge d/2$ is at most
$(e^{1/12}\cdot7/8)^d$, using
$\mathbb E e^{-X_j^2/6}\le1-1/6+3/72$ by the second and fourth moments.

We need a tail estimate that still works during normal replacement.
Let $Y^0$ be the image under $H$ of any subset of independent input
coordinates, each either quadrature or standard normal, with the others
zero. For at most $k$ distinct rows, $0\le x_i\le2U$, and fixed
increments $v_i^0$,
$$
 \Pr\big(|Y_i^0+v_i^0|\ge x_i\text{ on all these rows}\big)
 \le 2^k\exp\left(
       -\tfrac12\sum_i x_i^2+\sum_i x_i|v_i^0|+o(1)\right).        \tag{9}
$$
For each orientation use the exponential moment with coefficients
$\pm x_i$. The input coefficients have peak at most $2kU/\sqrt d$
and sum of squares at most $\sum_i x_i^2$ by orthogonality. For
$|t|\,2\sqrt J\le1$, symmetry and the fourth moment give
$\log\mathbb E e^{tX_j}\le t^2/2+O(t^4)$ with an absolute constant by
Taylor's formula. The fourth powers sum to $O(k^3 U^4/d)=o(1)$.
This proves (9), uniformly also in the omitted coordinates.

### A shorter transition in each gray interval

Retain the same depths $t_l\le U$ and write
$r_l=\min(t_l,1/t_l)$. Let $\phi_l$ go from zero to one on
$[t_l,t_l+r_l]$ in absolute value, using the normalized integral
of $[z(1-z)]^{p_*}$ from zero to $(|y|-t_l)/r_l$ there. Use constant
extensions. The interval is contained in $[t_l,2t_l]$, so the
[two draws, identities (1) and (2) and prefix rule](higher.md#two-independent-draws-in-the-gray-band)
still apply with the new $\mu_l,f_l,\lambda_l,h_l$.

The normalizing integral is at least $c\,4^{-p_*}/p_*$ for an
absolute $c>0$, by integrating within $1/(4p_*)$ of the midpoint.
After $j-1$ derivatives at least $p_*-j+1$ of the paired factors
$z(1-z)$ are intact in each term, with at most $(2p_*)^{j-1}$
terms. Consequently $\phi_l$ is $C^{p_*}$ and
$$
       \|\phi_l^{(j)}\|_\infty\le (C p_*/r_l)^j
                      \le\ell^{O(j)},\qquad 1\le j\le p_* .
$$
Here $1/t_0$ is bounded by a fixed log power. By symmetry and the
first derivative bound, $\phi_l$ stays between $1/4$ and $3/4$ on
an interval of length at least $c' r_l/p_*$. The normal density
throughout the transition is at least a constant times $w_l$ since
$t_l r_l\le1$. Thus
$$
          c''r_l/p_*\le\lambda_l\le 2,\qquad
          |\xi^b_{il}|\le\ell^{O(1)} .
$$
The upper bound uses the normal tail, which also gives
$\mu_l\le2w_l$. In particular $\mathbb E|f_l''(Z)|\le\ell^{O(1)}$.

### Product norms and shifts

For independent sites, the [one-site argument](higher.md#bounded-inputs-and-sparse-public-functions)
costs at most $(Cr\sqrt m\,B)^s$ on the coefficient norm for
$2r$-norm, at most $s$ occupied sites, at most $m$ centered functions
per site and peak $B\ge1$. Indeed for centered $V$,
$\|u+V\|_{2r}^2\le u^2+C^2r^2\|V\|_{2r}^2$. Use the triangle inequality
when $|u|\le r\|V\|_{2r}$, and otherwise expand the power. The terms
from order two up after dividing by $|u|^{2r}$ sum in absolute value
to at most $C^2r^2(\|V\|_{2r}/|u|)^2$ by the exponential series.
Conditioning on one site at a time and applying the triangle inequality
to sums of squares gives the stated cost. For $r\le\rho$ this costs
$\ell^{O(k^2)}$ on $\mathcal P_{2K}$, with at most $4K$ occupied
sites. For products on $O(k)$ sites using only degrees one and two,
or for conditional donor draws on $O(k)$ rows, it costs $\ell^{O(k)}$.

An arity-$b$ entry of (3) costs $d^{-b}\ell^{O(b)}$ since there are
at most $(2b)!$ assignments. The graph has degree $\ell^{O(1)}$.
For an exact graph distance $j$ the second endpoint has at most
$\ell^{O(j)}$ choices from the first, with one choice at $j=0$.
Thus (8) leaves at most $d^b\ell^{O(k)}$ ordered lists of labels,
including the choices of distances. With one row fixed the remaining
rows and depths have at most $d^{b-1}\ell^{O(k)}$ choices.
In the coefficient norm argument for (4), repeated representations
of one product basis element by disjoint pairs cost at most $(2b)!$.
Apply the conditional donor bound, then the degree-one and degree-two
bound on $X$, summing the squared coefficient norms as in (4).
Together with the direct absolute count this gives
$$
     \|C_{il}\|_{2\rho}\le d^{-1/2}\ell^{O(k)},\qquad
     \|C_{il}\|_\infty\le d^K\ell^{O(k)} .                         \tag{10}
$$
Consequently the probability that some $3|C_{il}|>\lambda_l$
is at most $d^{-\rho/2}$ eventually, by Markov and the union bound
over $d\,O(\ell)$ indices.

## The local expansion with growing order

We show that [the residual estimate (5)](higher.md#the-sum-of-squared-residuals)
holds with right side $d^{-1}\ell^{O(k^2)}$. First consider the local
expectations $\mathbb E[L(X)g(Y_I)]$ of (6). There are at most
$k^2$ distinct rows in $I$ and $O(k^2)$ sites in the support $S$ of
$L$. The latter is a product of a public basis element on at most
$4K$ sites and at most $K^2$ quadratic labels. Thus
$\|L\|_\infty\le\ell^{O(k^2)}$, including any analogous factors
averaged separately on $X'$.

After coin averaging, every partial derivative of $g$ through total
order $p_*$, including order zero, is bounded in absolute value by
$$
     \ell^{O(k^2)}
       \prod_{i\in V\cup T}
         \left(1+\frac{1_{\{|y_i|\ge t_{l_i}\}}}{w_{l_i}}\right).
                                                                    \tag{11}
$$
Indeed there are $O(k^2)$ coin and row factors. Conditional moments
of $\eta$ of order $j$ at one depth are
$\phi(1-\phi)^j+(1-\phi)(-\phi)^j$, and different random depths at
one row give zero products. Products thus involve $O(k^2)$ smooth
factors and inverse $\lambda$ factors. At most one $1/w$ occurs
per queried row or row of $V$, with support as displayed after
separating $\mu_l/w_l$. Distributing derivatives costs at most
$(Ck^2)^{p_*}$ terms and the derivative losses multiply according
to total order. This proves (11).

At independent standard normals the expectation of the product in
(11) is at most $3^K$. For a partially replaced image with increments
from omitted sites $S_0$, say $v_i^0=\sum_{j\in S_0} H_{ij} u_j$,
(9) instead bounds its expectation, for fixed $u$, by
$$
        \ell^{O(k)} \exp\left(
               \frac{kU}{\sqrt d}\sum_{j\in S_0}|u_j|\right).       \tag{12}
$$
This follows by expanding the product and paying for each $1/w$
with the corresponding tail. The exponential is bounded for
$O(k^2)$ bounded quadrature increments, including fractional steps.

For the expansion (6) through degree $J$ the error is at most
$$
                 d^{1-(J+1)/2}\ell^{O(k^2)} .                     \tag{13}
$$
In fact, for each single-site replacement outside $S$ omit just that
site in (12), bounding $L$ by its peak. In the joint replacement on
$S$ use the signed normal density from (6). Its normal $L^2$ norm
is at most $\|L\|_2$ by Bessel's inequality, since the normalized
Hermites through total degree $J$ are orthonormal under quadrature
as well. Each Taylor remainder on $S_0$ costs the derivative bound
times
$$
           d^{-(J+1)/2}\left(|I|\sum_{j\in S_0}|u_j|\right)^{J+1}
$$
for increments from that set, using (12) along the segment. For
standard normal increments the power of the sum, times the exponential
in (12), has $L^2$ norm $\ell^{O(k^2)}$. Indeed the sum has
$L^{4(J+1)}$ norm $O(|S_0|\sqrt{J+1})$ by the normal moments, and
the exponential has fourth moment at most
$(2\exp(8k^2U^2/d))^{|S_0|}$. Cauchy–Schwarz handles the signed
density. Summing at most $d+1$ replacements proves (13). In the
main sum of (6), the number of multi-indices and directional
choices is at most $(Ck^2)^{O(J)}$. Each Hermite coefficient after
division by the factorial is at most $\|L\|_2$ by orthogonality.
Thus the terms of any total order $j\le J$ cost together at most
$d^{-j/2}\ell^{O(k^2)}$.

One more estimate avoids needing $J$ of order $k^2$. Write $h=s+z$
for the number of isolated centered public factors on $X$ in the
[count for (5)](higher.md#counting-the-terms-that-can-survive).
A singleton on $X'$ already gives zero. The $h$ factors occupy
disjoint groups of sites and $h\le K^2+2K$. If $h>K$, write
$\Delta_j$ for the increment of $Y_I$ from group $j$ and $Y^0$
for the image with these groups omitted. In the expectation against
$L$ we can replace $g(Y_I)$ by
$$
  \int_{[0,1]^h}
     \left(\prod_{j=1}^h (1-u_j)D_{\Delta_j}^2\right)
          g\left(Y^0+\sum_{j=1}^h u_j\Delta_j\right)\,du .
$$
Apply Taylor's formula in one group at a time. Its constant and
linear terms vanish by centering and simultaneous sign symmetry
on that group. There are $2h\le p_*$ derivatives. Each increment
has peak at most $d^{-1/2}\ell^{O(1)}$, and (11)–(12) apply with
all the groups omitted. Bounding $L$ by its peak gives
$d^{-h}\ell^{O(k^2)}$ for the expectation.

Hence the local cost is always
$d^{-\max(h,n-q)}\ell^{O(k^2)}$ in the notation of the count.
For $h>K$ the other count $n-q$ of centered rows is smaller. For
$h\le K$ use (6) with (13), since centering and parity force at
least $2\max(h,n-q)$ derivatives. At equality $h=n-q$ the terms
of degree $2h$ are precisely the quadratic assignments of (6)
with the means of all other factors. Higher orders gain at least
$d^{-1/2}$ up to the same log cost.

## Counting and contracting the cycles

For an external basis element of $\mathcal P_{2K}$, join its occupied
sites within graph distance $4K$. The resulting $c$ components are
the external labels. They have even total degree because every
component of the witnessing union of at most $2K$ edges or single
vertices lies within this distance. The **sum** of graph distances
over all quadratic external labels is at most $2K$. In fact the
two odd sites of any such pair must be connected in the witnessing
union, and distinct external labels use disjoint components there.
Loops cost zero. This verifies (8) for every subset of the external
quadratic labels.

There are at most $d^c\ell^{O(k^2)}$ external lists. Choose roots
and span at most $4K$ sites by steps of length at most $4K$,
including the choices of basis degrees. The $m=B+q+q'\le K^2$
internal labels have total graph distance at most $2K^2$ by (8)
and the bound $2K$ for each $Q$. Specify their distances in the
count. Free groups of overlapping supports have at most
$d^r\ell^{O(k^2)}$ choices together with all attached groups.
Start with one site per free group or with an external site, then
follow overlaps, paying $\ell^{O(j)}$ per length-$j$ label.
Donors cost at most $d^a\ell^{O(k^2)}$, saving a factor $d$ for
a collision with $V$. All patterns, including choices of depths,
distances, assignments and partitions of the $O(k^2)$ places, cost
at most $\ell^{O(k^2)}$ since each place can be given a label from
a set of size polynomial in $\ell$.

The shorter grouping radius allows an overlap group to meet several
external labels. Each internal label meets at most one, so at least
$c-z$ internal labels are still needed in the attached groups.
Moreover, two internal labels meeting distinct external labels
cannot overlap, since each has length at most $2K$. Therefore a
group meeting several external labels needs an additional internal
label. This keeps $\delta_2=m-(c-z)-2r+s\ge0$ and rules out every
such group at equality.

With these counts the absolute bound per pattern and fixed external
data is
$$
      \ell^{O(k^2)}d^{-m+a+r-\max(n-q,s+z)} .
$$
Twice the decay exponent is still
$t+c+\delta_1+\delta_2+q'+|n-q-(s+z)|$, with
$\delta_1=B-p-e-2a$. Positive excess suffices after squaring and
summing over at most $d^{t+c}\ell^{O(k^2)}$ choices. At equality
only the leading assignments need consideration. As in the
[cycle contraction](higher.md#connected-cycles-with-a-summed-index),
extend the summed indices independently, now keeping the **exact**
distance of each public label fixed. This keeps (8) fixed as well.
Any new coincidence of indices or support overlap costs a factor
$d$ in the absolute count up to $\ell^{O(k^2)}$, by fixing one
row or requiring a label to meet a specified support.

For an arity-$b$ cycle with label distances of sum $j$, its
Frobenius norm is at most $\ell^{O(b+j)}$. For $b\ge2$ every
nontrivial split has operator norm at most
$d^{-1/2}\ell^{O(b+j)}$. Indeed for one connected assignment
fix all indices except the endpoints of a crossing factor of $H$.
The block has at most $\ell^{O(j)}$ repeats per column of $H$.
Since the cycle is simple, the other factors split into row and
column multipliers whose peaks have product at most
$d^{-(2b-1)/2}\ell^{O(b)}$. There are at most
$d^{2b-2}\ell^{O(b+j)}$ blocks. Take the square root of the sum
of their squared operator norms and sum over the assignments.
Over all arrays the sum of $b+j$ is $O(k^2)$, since each internal
label can occur at most twice and the external ones cost at most
$2K$ in total distance. Donor weights cost $\ell^{O(1)}$ per
place. Contracting as in the fixed-order proof thus costs
$d^{-1/2}\ell^{O(k^2)}$ in Frobenius norm whenever a larger cycle
has a summed index.

In the [remaining cancellations](higher.md#cancellation-of-the-remaining-terms)
the paired double edges are unchanged. Every isolated larger cycle
uses only external public labels and so its $\Gamma$ correction is
present by (8). Each of its $b$ receiver choices still cancels
$1/b$ of the term. This proves (5) with the claimed loss.

## Restriction and exact probability correction

The [matrix estimate (7)](higher.md#exact-correction-by-the-second-draws)
now has right side $d^{-1/2}\ell^{O(k^2)}$. Indeed the two fourth
moment bounds cost $\ell^{O(k^2)}$ and the count of incoming row
subsets is at most $2^K$. The vector dimension is at most
$d^{2K}\ell^{O(k^2)}$ by choosing up to $K$ public edges or
vertices, their degrees and up to $K$ labeled rows.

For the restriction to $\mathcal G$, (10) and the basis peaks give
the following bound for each entry of $\widehat O L^\top$,
$$
       d^{K^2}\ell^{O(k^2)}
        \prod_{i\in T}\left(1+
           \frac{1_{\{|Y_i|\ge t_{l_i}\}}}{w_{l_i}}\right).
$$
The product is at most $2^K d^{DK/2}$. Thus even after multiplying
by the dimension, the loss from length and shift failures is at
most $d^{2K+K^2+DK/2-\rho/2}\ell^{O(k^2)}$. For a violating row
$|Y_j|>2U$ use (9) on that row and the other rows in each expanded
term. The other denominators are paid in full. At $j$ the cost is
at most $d^{D/2}$ against $d^{-2D}$. Summing over $j$ and including
the dimension gives $d^{2K+K^2+1-3D/2}\ell^{O(k^2)}$. Both losses
are smaller than $d^{-1}$. Hence
$$
        \|A_{\mathcal G}-I\|_{\rm op}
           \le d^{-1/2}\ell^{O(k^2)}\le d^{-49/100}.
$$

Finally, for each unit direction use the
[density construction](higher.md#a-bounded-density-with-the-exact-target)
with margin $d^{-1/4}$. Its coefficient vector $b$ has norm at
most $4d^{-1/4}$. Applying the conditional and public product
bounds gives
$$
           \|b^\top L\|_{2\rho}
                      \le 4d^{-1/4}\ell^{O(k^2)}\le d^{-1/5}.
$$
On $\mathcal G$ the Euclidean norm of $O$ is at most
$d^{K+DK/2}\ell^{O(k^2)}$, including the square root of the
dimension. Clipping $b^\top L$ to $[-1/2,1/2]$ therefore moves
the moment vector by at most
$$
      d^{K+DK/2}\ell^{O(k^2)}\,2^{2\rho}d^{-2\rho/5}
                            =o(d^{-1/4}).
$$
The separating hyperplane argument still gives the exact target
with total mass one on legal outcomes.

## Example and limit

On a path graph with $K=2$, external quadratic pairs $(0,2)$ and
$(12,14)$ can be witnessed by four edges. Their connected
two-row term needs both receiver corrections. Changing the latter
pair to $(12,15)$ makes the total distance five. Although each
pair individually has length at most four, the product of these
two labels cannot occur as an external basis element in
$\mathcal P_4$. This illustrates why (8) can discard the latter
correction. The graph example concerns the counting argument.

The scale of $K$ above comes from absorbing $\ell^{O(k^2)}$ in a
fixed power of $d$. This argument gives no upper limit on achievable
moment order. Can the growth from many simultaneous corrections
be reduced enough to reach order $\ln d/\ln\ln d$?
