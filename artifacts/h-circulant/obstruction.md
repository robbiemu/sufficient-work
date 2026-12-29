# A single flat input can defeat every cyclic shift

For [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) write
$A$ for a sign Hadamard and $H=A/\sqrt d$. With the one input
$x=\mathbf 1$ the raw target is
$$
 \|Au\|_\infty\le\lambda\sqrt d,\qquad
 \lambda=\sqrt{2\ln(4d)},\qquad u\in\{-1,1\}^d.
$$
Consider a list of possible masks fixed before seeing $A$. Allow the
selector to read the entire table and to choose any member of the list.
Even the complete shift lists of two words with nearly constant Fourier
modulus can fail together. The obstruction uses only an **upper** bound on the
operator norm of the list. It also applies when the list was chosen
specifically for this input.

## The result

Let $d=2s$ be a sufficiently large power of two. Fix $0<\delta<1$ and
choose either line of the table. Stack the masks as the rows of $S$,
allowing repetitions.

| Maximum group size $r$ | Maximum number of masks $L$ | $a$ | $b$ | Forced peak divided by $\lambda\sqrt d$ |
| --- | --- | --- | --- | --- |
| 3 | $3(1-\delta)s$ | $0.70$ | $0.40$ | $>1.10$ |
| 5 | $5(1-\delta)s$ | $0.70$ | $0.31$ | $>1.01$ |

If $\|S\|_{2\to2}\le d^{1/2+1/400}$, there exists **one** sign
Hadamard $A$ forcing the indicated peak for **every** mask on the list.
The required lower bound on $d$ can depend on $\delta$. The matrix has
only two Walsh halves, a permutation and column signs. In particular
the failure persists on a family admitting fast circuits.

For the cyclic application let $P(z)$ have $d$ consecutive sign
coefficients. The matrix of their $d$ cyclic shifts has operator norm
$\max_{\omega^d=1}|P(\omega)|$, by diagonalization in the orthonormal
Fourier basis. Translating all exponents multiplies the eigenvalues by
phases. Hence one full orbit with $\max_{|z|=1}|P(z)|=O(\sqrt d)$ fits
the first line. Two such orbits stacked together fit the second, since
their squared operator norms bound the squared norm of the stack by
addition. Take $\delta=1/10$ in both applications.

* **Conditional application to the Christmas paper.** Assume the
  all-circle bound of [Lluis Eriksson, Theorem 1, AIRR v1, pp. 1–2](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/ARR-2026-75WS8EBMVT80ZAJD-v1.pdf).
  At odd length $N=d-1$ the asserted upper bound is
  $(1+\exp(-c\sqrt{\log\log N}))\sqrt N$. Appending either sign adds
  at most one on the circle. This covers both complete length-$d$
  shift lists at once. Alternatively shift at length $N$ and append
  one arbitrary sign per shift at a fixed position. The extra column
  has norm $\sqrt N$, so the resulting list still qualifies. No
  lower Fourier bound, reflection rule or claim about the cost of
  constructing the word enters the proof.
* **Unconditional examples.** Start with $P=Q=1$ at length one and
  replace the pair at length $n$ by $P+z^nQ,P-z^nQ$. The coefficients
  are signs by disjoint supports. On the circle the sum of the squared
  moduli doubles, hence equals $2d$ at length $d$. Both complete lists
  of shifts qualify simultaneously.

The [earlier matching obstruction](../h-followup/golay.md) prescribes
relations between signs and uses specially weighted supports. Here the
input is fixed and flat and each proposed mask can have arbitrary signs.
The list must be fixed independently of the supplied matrix. A rule
that first reads a row and uses it to change the list can fall outside
this result. This gives no lower bound on probes for unrestricted HS.

## A small example

On $\mathbb Z/15$ put $+1$ on $D=\{0,1,2,4,5,8,10\}$ and $-1$
elsewhere. The fourteen values $|D\cap(D+h)|$, $1\le h\le14$, all
equal three by counting the differences. Distinct shifts have inner
product $15-4(7-3)=-1$, and each shift sums to $-1$. Append $+1$ to
each and add a last row of all ones. The resulting $A$ is Hadamard.
The fifteen padded shifts as a list have operator norm exactly four.
Every one has raw peak 16, above $\sqrt{32\ln64}\simeq11.536$.
The unrestricted mask $(1,1,1,-1)$ repeated four times has peak eight
by direct summation. This illustrates the failure at one width. The
asymptotic proof below does not assume that the proposed shifts are
orthogonal or completable.

## How to force the peaks

Write the two halves of mask $i$ as $l_i,v_i\in\{-1,1\}^s$. Let
$W$ be the sign Walsh matrix of order $s$. For sign vectors $\xi,\zeta$
of length $s$ and a permutation $\pi$ of the row labels use the $2s$ rows
$$
 \big(W_p\odot\xi,\ \epsilon W_{\pi(p)}\odot\zeta\big),
 \qquad 1\le p\le s,\quad\epsilon\in\{-1,1\}.
$$
Here $\odot$ denotes entrywise multiplication. Distinct labels are
orthogonal on each half. Opposite signs at the same label cancel the
two equal squared norms. This proves the Hadamard property.

First match each mask to a label $p$ where
$$
 |(W_p\odot l_i)\cdot\xi|/\sqrt s>T_a,\qquad T_c=c\sqrt2\,\lambda.
$$
Use at most $\lfloor(1-\delta/2)s\rfloor$ labels, with at most $r$
masks per label. Next match each occupied label to a distinct label
$q$ where **all** its masks satisfy
$$
 |(W_q\odot v_i)\cdot\zeta|/\sqrt s>T_b.
$$
Complete the assignment $p\mapsto q$ arbitrarily to a permutation.
Each mask can use whichever of the two physical rows at its label
adds the absolute values, since $\max_{\epsilon}|u+\epsilon w|=|u|+|w|$.
Its peak exceeds $(a+b)\lambda\sqrt d$.

The construction needs two facts about rare large correlations. For a
single mask, a label is usable with probability at least
$d^{-2a^2-o(1)}$ over independent column signs. For a group of $h$
masks with small mutual correlations on the second half the corresponding
bound is $d^{-2hb^2-o(1)}$. The exponents are at most $0.98$ and
$0.961$, respectively. To find compatible assignments we need many
usable labels per mask and control of how often labels are requested.
We prove both estimates, including concentration for the dependent
requests, before doing the matchings.

## Weighted edges

For each proposed edge $g$ in a matching, let $D_g$ have
$h_g\in\{1,\ldots,5\}$ rows with entries $\pm1/\sqrt s$.
Use a vector $X$ of $s$ independent fair signs. All edges
in one matching use the **same** $X$. For $T=T_a$ or $T_b$ define
$$
 \chi(t)=
 \begin{cases}
  0&t\le0,\\
  3t^2-2t^3&0<t<1,\\
  1&t\ge1,
 \end{cases}
 \quad
 f_g(z)=\prod_{i=1}^{h_g}\chi(|z_i|-T),\qquad
 p_g=\mathbb E f_g(D_gX)^2.
$$
An edge with positive weight enforces every required strict inequality.
Assume the off-diagonal entries of $\Sigma=D_gD_g^\top$ have magnitude
at most $1/\ln d$. Use $h_g=1$ at $T_a$ and $h_g\le r$ at $T_b$.

**Lower bound on $p_g$.** Uniformly over these edges, for sufficiently
large $d$,
$$
 p_g\ge p_0=d^{-99/100}. \tag{1}
$$
Indeed let $t=(T+5)\mathbf 1$, $w=D_g^\top\Sigma^{-1}t$.
The eigenvalues of $\Sigma$ are within $4/\ln d$ of one, by bounding
the absolute off-diagonal row sums. Thus $D_gw=t$,
$\|w\|_\infty=O((T+5)/\sqrt s)$ and
$\|w\|_2^2=t^\top\Sigma^{-1}t=h_g(T+5)^2(1+O(1/\ln d))$.
Tilt the sign law by $\exp(w\cdot X)/\prod_j\cosh w_j$.
The new means are $\tanh w_j$, independently. Each component of
$D_gX$ now has variance at most one and mean $T+5+o(1)$, using
$|\tanh z-z|\le |z|^3$ and the bound on $\|w\|_\infty$.
With probability at least $1-5/9$ all components are within three
of their means by Chebyshev and a union bound. On this event $f_g=1$
and $w\cdot X=t^\top\Sigma^{-1}D_gX=\|w\|_2^2+O(T+5)$.
Also $\sum_j\ln\cosh w_j=\|w\|_2^2/2+o(1)$ by Taylor expansion,
as $\sum_j w_j^4=o(1)$. Undoing the tilt gives
$$
 p_g\ge (4/9)\exp(-\|w\|_2^2/2-O(T+5))
       \ge d^{-2h_gc^2-o(1)}\qquad (T=T_c),
$$
which proves (1).

Give the edge weight $u_g f_g(D_gX)^2$ with $u_g=p_0/p_g\le1$.
Each weight lies in $[0,1]$ with expectation $p_0$. The probabilities
are used to prove existence. They need not be computed by a selector.

**Degree estimate.** At one vertex suppose there are $N\le5s$ possible
edges and the vertical stack $D$ of their matrices has
$\|D\|_{2\to2}\le\sqrt5\,d^{1/400}$. For their total weight $F$ and
$\eta=d^{-1/1000}$ we have
$$
 |F-Np_0|\le 8\eta sp_0 \tag{2}
$$
except with probability $O(d^{-3})$, uniformly. Thus (2) holds
simultaneously at $O(d)$ vertices with probability tending to one.

Here are details for the concentration estimate. Extend $F$ to real
arguments using the same formula. Put $f=f_g$ on one edge. The ramp
satisfies $\chi'^2\le12\chi$, $|\chi'|\le2$, $|\chi''|\le6$
where the second derivative exists. Product differentiation gives
$$
 \|\nabla f\|_2^2\le60f,\qquad
 \|\nabla^2 f\|_{2\to2}\le30,\qquad
 \|\nabla^2(f^2)\|_{2\to2}\le180f.
$$
For example each mixed Hessian entry of $f$ is at most four in
magnitude and each diagonal entry at most six. The first derivatives
are continuous, and the second derivative bounds apply along segments
by splitting at the ramp endpoints. Composing with $D$ yields
$$
 \|\nabla F\|_2^2
 \le \|D\|_{2\to2}^2\sum_g 240 u_g^2 f_g(D_gX)^2
 \le 1200d^{1/200}F.
$$
Flip coordinate $j$, writing $\Delta_j$ for the new value minus the
old. Each tuple changes in Euclidean norm by at most $5/\sqrt s$,
and along the segment $f_g$ increases by at most $40/\sqrt s$.
The total Taylor remainder after the linear term $-2X_j\partial_jF$
is bounded by
$$
 \frac{2250}{s}\sum_g u_g\big(f_g(D_gX)+40/\sqrt s\big)
 \le \frac{500000}{\sqrt s}(\sqrt F+1).
$$
This uses $\sum u_g f_g\le\sqrt{5sF}$. Consequently $G=\sqrt{F+1}$
satisfies pointwise
$$
 \sum_j(\Delta_jG)^2\le
 \frac{\sum_j(\Delta_jF)^2}{F+1}
 \le M,\qquad M=2\cdot10^{12}d^{1/200}. \tag{3}
$$

For any real function $Y$ of the signs,
$\operatorname{Var}Y\le\frac14\mathbb E\sum_j(\Delta_jY)^2$.
Indeed expanding in the orthonormal products of coordinate signs counts
each nonconstant squared coefficient once on the left and once per
coordinate in its product on the right. Put $Z=G-\mathbb EG$. Apply
this inequality to $Z^k$. The finite difference of the power is at
most $k|\Delta_j Z|$ times the larger absolute endpoint to the power
$k-1$. Bounding the squared maximum by the sum of the two endpoint
powers and exchanging endpoints in expectation gives
$$
 \operatorname{Var}(Z^k)\le(k^2/2)M\,\mathbb E|Z|^{2k-2}.
$$
Also $(\mathbb E Z^k)^2\le\mathbb E Z^2\,\mathbb E|Z|^{2k-2}$ and
$\mathbb E Z^2\le M/4$. Induction gives
$\mathbb E|Z|^{2k}\le(k!)^2M^k$. Taking $k=1000$ in Markov's inequality,
$$
 \Pr\{|Z|>\eta\sqrt{sp_0}\}
 \le (1000!)^2\left(\frac M{\eta^2 sp_0}\right)^{1000}
 =O(d^{-3}),
$$
since $sp_0=d^{1/100}/2$. Finally
$\mathbb EG\le\sqrt{Np_0+1}\le3\sqrt{sp_0}$ for large $d$ and
$\operatorname{Var}G\le M/4\le\eta^2 sp_0$ eventually. Expanding
$G^2-(\mathbb EG)^2$ and using $\mathbb EG^2=Np_0+1$ proves (2).

## Two matchings

We use the elementary weighted form of Hall's criterion. If every left
weighted degree exceeds every right weighted degree and is positive,
the positive edges admit a matching covering the left. Summing incident
weights over any nonempty left subset forces at least as many neighbors.
For completeness, in a maximum matching start at an uncovered left
vertex and follow unmatched edges to the right and matched edges back.
An uncovered reachable right vertex would give an augmenting path.
Otherwise every reachable right vertex is matched to a reachable left
vertex other than the start, and the reachable left set has too few
neighbors.

Call distinct list positions $i,j$ incompatible when
$|v_i\cdot v_j|>s/\ln d$. For each $i$,
$$
 \sum_j |v_i\cdot v_j/s|^2\le\|S\|_{2\to2}^2/s\le2d^{1/200}.
$$
Thus each mask has at most $2d^{1/200}\ln^2d=o(sp_0)$ incompatible
neighbors, even if some masks coincide.

**First half.** Fix $P=\lfloor(1-\delta/2)s\rfloor$ labels. Partition
the masks into $r$ batches of size at most $\lceil(1-\delta)s\rceil$,
allowing empty batches. Within a batch use a bipartite graph from masks
to these $P$ labels. The edge $(i,p)$ has the single row
$(W_p\odot l_i)/\sqrt s$ as its matrix $D_g$ and threshold $T_a$.
Draw $\xi$ once for all batches. At a fixed mask the stack is a
restriction of an orthogonal matrix with column signs. At a fixed label
it is a restriction of $S$ with column signs divided by $\sqrt s$, so
its operator norm is at most $\sqrt2\,d^{1/400}$. The degree estimate
applies to all these graphs simultaneously. Fix an outcome satisfying it.

Process the batches successively. Delete an edge if an incompatible
mask was assigned to its label in an earlier batch. A left vertex
loses at most $o(sp_0)$ in weight, since each earlier mask occupied
one label and each edge weighs at most one. The left degrees are now
at least $(1-\delta/2-o(1))sp_0$ and the right degrees at most
$(1-\delta+o(1))sp_0$. Match the entire batch. Each label ultimately
gets at most $r$ masks, pairwise compatible, and all satisfy the
first-half strict threshold.

**Second half.** Keep the assignments fixed. The left vertices are
the at most $P$ nonempty groups and the right vertices are all $s$
labels. For a group and a label $q$, stack $(W_q\odot v_i)/\sqrt s$
over the masks in the group to make $D_g$. Compatibility gives the
covariance hypothesis in (1) at threshold $T_b$. Draw fresh signs
$\zeta$. At a fixed group the stack over all labels is, after reordering,
at most $r$ orthogonal matrices stacked vertically. Its norm is at
most $\sqrt r$. At a fixed label each mask occurs once, so the same
restriction bound $\sqrt2\,d^{1/400}$ applies. By (2) we can fix
$\zeta$ giving left degrees at least $(1-o(1))sp_0$ and right degrees
at most $(1-\delta/2+o(1))sp_0$. The second matching follows, completing
the construction.

## If the list depends on the table

There is a different obstruction when a list may be tailored to $A$
but must precede the bank. It needs no operator bound. For $m$ inputs
put $\lambda_m=\sqrt{2\ln(4md)}$. For any fixed normalized Hadamard
$H$, any list of at most $mk$ masks can be defeated by a bank of $m$
real inputs if $1\le k\le d$ and
$$
 \sum_{j=0}^{k-1}\frac d{d-j}<\frac d{\lambda_m^2}. \tag{4}
$$
Split the list into batches of at most $k$ masks and start one input
$x=0$ for each batch. After $j$ steps $x$ lies in the span of $j$
previously chosen unit rows. For the next mask $u$, the rows of
$H\operatorname{diag}(u)$ are an orthonormal basis. Some row $v$ has
squared projection onto this span at most $j/d$ by averaging. Add
to $x$ along the normalized orthogonal residual of $v$, with the
sign making $|v\cdot x|$ increase, and length equal to the reciprocal
of the residual norm. This preserves every earlier inner product,
makes $|v\cdot x|\ge1$, and adds at most $d/(d-j)$ to $\|x\|_2^2$.
At the end $\lambda_m\|x\|_2/\sqrt d<1$ by (4). Empty batches can use
zero inputs. For example $m=\lceil3\ln d\rceil$ and $k=\lceil d/m\rceil$
work for all large $d$, since the left side of (4) is at most
$k/(1-(k-1)/d)\sim d/(3\ln d)$ and the right side is asymptotic to
$d/(2\ln d)$.

This last argument permits table dependence at the cost of letting the
bank change. Neither argument restricts selectors that construct new
masks using both the table and the bank, as in the
[supplied circuit result](../kh-sprint-2026-12-19/h1/circuit.md).
