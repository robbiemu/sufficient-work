# One integer system for a path of real comparisons

Fix $0<\zeta<1/2$. Use one [initial flat packet trial](marginals.md#the-physical-request)
with a common public layout and bin and $\lfloor n^{1/2+\zeta}\rfloor$
extra errors. For every fixed $0<\alpha<\zeta/2$ and all sufficiently
large physical sides $n$, a deterministic tree of $q<n^\alpha$ adaptive
comparisons of arbitrary real affine forms on the bits of one reply
admits a path realized on **every** promised table. All answers on that
path use one legal word per table. The tree may even distinguish negative,
zero and positive scores.

This gives the [bounded integer sum exponent](rounding.md) for real
comparisons as well. In particular $\zeta=1/4$ gives $\alpha<1/8$.
The [interleaving argument](counts.md#eliminating-the-comparisons-even-when-raw-reads-interleave)
therefore eliminates these comparisons at the larger exponent, with the
same independence and worst-case requirements on the hidden words.

The [single comparison argument](counts.md#converting-any-real-comparison-to-a-short-system)
can spend $O(q+\ln n)$ integer equations on each question. Recording
the orders of magnitude of **all** scores along a path lets us bound
their joint probability and approximate the weights in all rows with
one system of $O((q+1)\ln n)$ integer equations.

## Few scales even at unrestricted precision

Use the [independent reference bits](rounding.md#parameters) $X$ with
$p=n^{-1/2+\zeta}/16$. Both probabilities at each bit are at least $p/2$.
Take $q\ge1$, padding short paths with constant questions. For a score
$s(x)$ record either zero or the interval $[2^k,2^{k+1})$ containing
$|s(x)|$, with $k$ an integer.

There are at most $2(n+1)^2$ possible records for one fixed affine score
on the Boolean cube when $n\ge4$. Indeed put $d=n+1$. If $d^2$ occupied
intervals have indices of the same parity, choose one signed score
from each. In order of increasing magnitude, each magnitude exceeds
twice the preceding one, so it exceeds the sum of all earlier magnitudes.
The subset sums of these scores are distinct. The corresponding
augmented inputs $(x,1)$ must also have distinct subset sums, since
the score is linear on them. This would give
$2^{d^2}\le(d^2+1)^d$, impossible since $2^d>d^2+1$ for $d\ge5$.
Count both parities and the zero record.

Label each input by its path and its $q$ records on that path. There
are at most $H=(6(n+1)^2)^q$ labels. Those of probability less than
$\epsilon_0=1/(nH)$ under $X$ have total probability at most $1/n$.
For each remaining label fix its path scores
$$
              s_j(x)=\sum_i a_{ji}x_i-z_j,\qquad 1\le j\le q.
$$
Write $\Delta_j=0$ for a zero record and otherwise use the upper
endpoint of the recorded interval. On this label each score is either
exactly zero with $\Delta_j=0$, or satisfies
$\Delta_j/2\le |s_j(x)|<\Delta_j$.

## Joint concentration limits separated subsets

Call a set of positions separated if for any two distinct subsets, in
at least one row $j$ their sums of the $a_{ji}$ differ in absolute value
by more than $\Delta_j/(4n)$. Set
$$
 m=\lceil4/p\rceil,\qquad
 h=\left\lceil10\big(\ln(1/\epsilon_0)+q\ln(100n)\big)\right\rceil .
$$
There cannot be $m$ disjoint separated sets of size $h$.

Suppose such sets $U_1,\ldots,U_m$ exist. Use $\sigma_j=\Delta_j$
on positive scales. For zero records choose $\sigma_j>0$ small enough
that all the required separations still hold with $\sigma_j$ in place of
$\Delta_j$. Indeed in each such row take $\sigma_j/(4n)$ below the
smallest nonzero absolute difference among the finitely many subset
pairs in the sets, or use any positive value if there is none. Put
$$
 c_i=(a_{ji}/\sigma_j)_{j=1}^q,\qquad
 t=(z_j/\sigma_j)_{j=1}^q,\qquad T=\sum_i c_i X_i .
$$
On the chosen label $\|T-t\|^2\le q$, including the exactly zero
coordinates. All expectations below use the **unconditional** reference
law. Let $G$ be an independent standard Gaussian vector in $\mathbb R^q$
and let $\phi_k$ be the characteristic function of
$\sum_{i\in U_k} c_iX_i$. Gaussian integration, independence and Hölder
give
$$
 \epsilon_0 e^{-q/2}
 \le \mathbb E e^{-\|T-t\|^2/2}
 \le \mathbb E_G\prod_{k=1}^m|\phi_k(G)|
 \le \max_k\mathbb E_G|\phi_k(G)|^m .
$$
For the middle inequality use
$\mathbb E_G e^{\mathrm i\langle G,y\rangle}=e^{-\|y\|^2/2}$,
take absolute values and drop factors of modulus at most one.

For one bit of mean $b$ and argument $g$ set
$u=\sin^2(\langle g,c_i\rangle/2)$. Its factor in $|\phi_k(g)|^m$ obeys
$$
 (1-4b(1-b)u)^{m/2}\le e^{-mpu/2}\le e^{-2u}\le 1-3u/4 .
$$
The last inequality follows from the chord on $[0,1]$. The right side
is the characteristic function of $c_i(B_i-B'_i)$ for independent
Bernoulli bits of mean $1/4$. Using independent pairs throughout,
multiplication and Gaussian integration bound
$\mathbb E_G|\phi_k(G)|^m$ above by
$$
 \mathbb E\exp\left(-\tfrac12\left\|
        \sum_{i\in U_k}c_i(B_i-B'_i)\right\|^2\right).
$$

Fix the primed sum. The first sum takes distinct values separated by
more than $1/(4n)$ in the maximum norm. A unit cube contains at most
$(4n+1)^q$ values by subdivision, each of probability at most $(3/4)^h$.
Cover both sides of the primed sum in each coordinate by intervals of
unit length starting at distances $\ell=0,1,\ldots$. Thus the last
expectation is at most
$$
 \left(2(4n+1)\sum_{\ell\ge0}e^{-\ell^2/2}\right)^q(3/4)^h
 \le (30n)^q e^{-h/4}<\epsilon_0 e^{-q/2}.
$$
The series is bounded by $1/(1-e^{-1/2})<3$. This contradiction proves
the claim.

## Matching a whole path

Remove disjoint separated sets of size $h$ until none remain, marking
fewer than $mh$ positions to copy. On the rest take a maximal separated
set $J$, of size less than $h$. For every unmarked position $i$ there
are coefficients $D_{ki}\in\{-1,0,1\}$, $k\in J$, with
$$
 \left|a_{ji}-\sum_{k\in J}a_{jk}D_{ki}\right|
                  \le \Delta_j/(4n)\qquad\text{for every }j .
$$
Use the corresponding unit vector for $i\in J$. Otherwise adding $i$
produces two subsets close in **all** rows. Exactly one contains $i$,
as deleting a common $i$ would leave a close pair in $J$. Subtracting
the other columns gives the coefficients. This uses the original
$\Delta_j$, so every zero tolerance gives an exact identity.

Extend $D$ by zero on marked columns. If $x$ has this label and $Z$
agrees on the marked positions and satisfies $DZ=Dx$, the error in
score $j$ is at most $\Delta_j/4$ by summing over the unmarked positions.
Hence all strict signs and all ties agree. Inducting down the tree
realizes the same path even if some magnitudes move to different bins.

Fix these systems for every retained label before sampling $X$. We have
$h=O((q+1)\ln n)$ and can take $K=\lceil200h\ln(100n)\rceil$ in the
[list of systems](counts.md#a-reference-experiment) with coefficient
bound one. This covers all $H$ labels and all the equations in each.
Since $\alpha<\zeta/2$, we have $K\le n^{\zeta/2-\epsilon}$ for some
fixed $\epsilon>0$ eventually. The marked count $O(h/p)$ is $o(np)$
since $np^2=n^{2\zeta}/256$. The [rounding result](rounding.md) now
applies simultaneously to this list with probability $1-o(1)$ over $X$.
An additional failure probability of at most $1/n$ covers discarded
labels. Matching the system of the sampled label on each table gives
the common path. For $\zeta=1/4$ the same bounds also fit the original
[covariance argument](counts.md#a-reference-experiment) directly.

## A tie and a strict sign

Consider the two scores
$$
 x_1+4x_2+5x_3+9x_4-5,\qquad
 2x_1-x_2+(1+1/64)x_3+4x_4-1/2 .
$$
At $1100$ their values are $0,1/2$, so the tolerances on columns are
$0,1/16$. Column three can use the sum of columns one and two in
both rows. Matching $x_1+x_3,x_2+x_3,x_4$ permits $0010$, with values
$0,1/2+1/64$. If the second threshold is raised to one, its reference
score becomes zero. The second tolerance then vanishes and the same
substitution fails. This illustrates the need to retain exact ties.
