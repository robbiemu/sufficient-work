# An integer fallback for supplied sign tables

[The scan paper](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex)
gives a rounded degree-one test for a proposed mask. Some masks meet
the peak bound but fail the test. This coordinate rule produces a mask
that passes, including for nonorthogonal tables. It uses a separate
selection algorithm from the paper's simultaneous walk.

## Input and rule

Let $A$ be the supplied $d\times d$ sign table, $M=2md$,
$\lambda=\sqrt{2\log(4md)}$ and $Q=\lceil32d(1+\lambda)\rceil$.
For each nonzero row $x_i$, set $r_{ij}=\operatorname{trunc}(Qx_{ij}/\|x_i\|_2)$
toward zero. Keep zero rows zero. Thus $\sum_j r_{ij}^2\le Q^2$.
Choose rational $0<\beta\le\lambda$ with $\lambda^2-\beta^2\le1/8$.
For example, at the sizes supported below, $\lambda<6$, so
$\lfloor4096\lambda\rfloor/4096$ suffices.

Take $B$ to be the least power of two at least $16d$. Write

$$
t(z)=\frac{3z}{3+z^2},\qquad
k_{ij}=\operatorname{trunc}\bigl(Bt(\beta r_{ij}/Q)\bigr).
$$

Start all $M$ integer weights $W_{ip\sigma}=B$ for $\sigma=\pm1$.
In column order, choose $s_j=+1$ if
$\sum_{i,p,\sigma}W_{ip\sigma}\sigma A_{pj}k_{ij}\le0$ and $-1$ otherwise.
Then update every weight to
$\lceil W_{ip\sigma}(1+s_j\sigma A_{pj}k_{ij}/B)\rceil$.
The choice minimizes the unrounded sum. The two unrounded sums average
to the old sum. Rounding costs at most $M$ per column, so the total
after $j$ updates is at most $M(B+j)$.

## Why the rounded check succeeds

For every real $z$, $|t(z)|<1$ and $e^{z-z^2/2}\le1+t(z)$.
Indeed $\log(1+t(z))-z+z^2/2$ vanishes at zero and its derivative is

$$
\frac{z^3((z+1)^2+2)}{(z^2+3)(z^2+3z+3)}.
$$

Thus its minimum is at zero. With $z=s_j\sigma A_{pj}\beta r_{ij}/Q$,
replacing $t(z)$ by $s_j\sigma A_{pj}k_{ij}/B$ can only increase the factor
$1+t(z)$ for negative $t(z)$. For nonnegative $t(z)$ the rounded
factor is at least one and loses less than $1/B$ additively. In both
cases the original factor is at most $1+1/B$ times the rounded one.

Fix $i,p$, put $Z=\sum_j A_{pj}s_jr_{ij}$ and choose $\sigma Z=|Z|$.
The sum of the corresponding squared $z$ values is at most $\beta^2$.
Rounding the weights up preserves the product as a lower bound on
$W_{ip\sigma}/B$. Consequently

$$
e^{\beta |Z|/Q-\beta^2/2}
\le (1+1/B)^d W_{ip\sigma}/B
\le e^{d/B}M(1+d/B).
$$

Using $\log M=\lambda^2/2-\log 2$ gives
$\beta |Z|/Q\le\beta^2-\log2+3/16$. Since $\beta d/Q\le1/32$,
we get $(|Z|+d)/Q<\beta\le\lambda$. The $d/Q$ allowance covers
all the input truncations. For every supplied row,

$$
\|(A/\sqrt d)\operatorname{diag}(s)x_i\|_\infty
\le\lambda\|x_i\|_2/\sqrt d.
$$

**Example.** At $m=1,d=2$, use $x=(1,1)$, $Q=195$,
$r=(137,137)$ and $\beta=65/32$. Both coefficients are 27 at $B=32$.
For table rows $(1,1),(-1,-1)$ the first sign is positive and the
weights become $(59,5),(5,59)$. The second sign is negative and both
sums vanish. Replacing the second row by $(1,-1)$ makes the second
score zero, so the rule takes positive. On the
[width-eight example](../kh-sprint-2026-12-19/formalization/certificate_boundary.py)
the all-positive mask passes the original bound and fails the rounded
check. At $\beta=673/256$ the rule lowers the rounded peak numerator
from 2444 to 1404.

## Implementation and cost

[greedy.cpp](greedy.cpp) accepts disjoint contiguous buffers for
`int8_t A[d,d]`, `int32_t r[m,d]` and `int8_t out[d]` in row-major order.
The caller supplies $Q$ and the positive numerator and denominator of
$\beta$, checks their relation to $\lambda$, and establishes that $r$
represents the original rows. Return 0 means success. Codes 1 through
4 report invalid dimensions, scalar ranges or null pointers (1),
a nonsign table (2), an invalid row magnitude or norm (3), or allocation
failure (4). [greedy_ref.py](greedy_ref.py) evaluates both choices
directly on tiny valid inputs.

For $1\le m\le16384$, $1\le d\le512$ and each positive scalar input
at most $2^{20}$, the norm sum after entry checks is at most $2^{49}$.
The coefficient calculation uses signed 128-bit arithmetic with
$|n|,h\le2^{40}$ for $n=\beta_{\rm num} r_{ij}$ and
$h=\beta_{\rm den}Q$. Its numerator $3Bnh$ has magnitude below $2^{95}$.
The total weight stays below $2^{38}$. All partial scores have magnitude
below $2^{51}$ and update numerators are below $2^{53}$, so signed
64-bit arithmetic suffices. The first score is zero. Each update also
scores the next sign. The final update can be omitted.

The routine checks all $d^2$ signs and $md$ cells, computes $md$
coefficients and makes $(d-1)md$ paired updates. Scratch space is
$16md$ bytes for weights plus fixed arrays of 17,408 32-bit integers.
Count the original normalization and the final independent check
separately. General selection costs $O(d^2+md^2)$ integer operations
after normalization, which fits $\widetilde O(md)$ when $m\ge d$
and, for example, $d\le\lceil\log(4md)\rceil^3$. The extra factor
of $d$ remains in general. The full large-bank theorem beyond
polylogarithmic widths uses the paper's walk. Timing this fallback
does not measure that walk.
