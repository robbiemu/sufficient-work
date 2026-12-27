# All 64 individual rows can matter at gap 1/320

Keep the [public scores and scales](../../information/margin.md) at 64
candidates and 16 winners. Fix any distinct pair of the 63 masks, and
even announce it before measuring. There are 65 possible gradient arrays
with identical public observations such that every comparison has cosine
gap at least $1/320$, and **64 individual rows are necessary for exact
answers**. Give the service the entire library except the active index.
One exact weighted norm identifies the answer string on this library.
The update lengths vary beyond the small entrywise cube.

## Change one gradient

Use the [centered mask matrix](../../information/three-queries.md) $V$.
Choose either mask of the announced pair as index $a$. Let
$g=1/320$, $l=4/5-g$, $d=1/4$ and $t=1/40$. Take $D$ diagonal with entry
$d$ at $a$ and one elsewhere. The baseline candidate Gram $G^\circ$
has unit diagonal and
$$
V^\top G^\circ V=\gamma D R D,\qquad
R=(1-l)I+l\mathbf1\mathbf1^\top .
$$
For each candidate $u$ let $c=V^\top e_u$. Its entries are $-1/4,3/4$.
Solve $V^\top h=e_a$ and impose $h_u=0$, possible because $V$ spans
$\mathbf1^\perp$. Set
$$
G^u=G^\circ-\frac{\gamma t d^2}{2c_a}(e_u h^\top+h e_u^\top).
$$
The diagonal is unchanged. In $V^\top G^uV=\gamma D(R+E)D$ the only
changes are
$$
E_{aa}=-t,\qquad E_{aj}=E_{ja}=-\frac{td}{2}\frac{c_j}{c_a}
   \in\{-g,g/3,3g\}\quad (j\ne a).
$$
Every comparison between distinct masks starts low. In every alternative
precisely the comparisons involving $a$ become high. Their cosines are
at least $254/(320\sqrt{39/40})>257/320$, since
$40\cdot254^2-39\cdot257^2=4729$.

## Feasibility with the same public observations

The off-diagonal part of $E$ has operator norm equal to the length of
the changed off-diagonal row, at most $3g\sqrt{62}<24g$.
Hence $U=D(R+E)D$ has minimum eigenvalue above
$d^2(1-l-t-24g)=33/5120>1/320$. Its diagonal is at most one, so its
entries have magnitude at most one. Both bounds hold for the baseline.

These bounds suffice for the [checked Schur argument](../margin-geometry/review.md)
at $\gamma=2^{-50},\epsilon=2^{-54}$. With $y=\gamma(1923/16)^2$ and
$p=2\epsilon^2$, the mean entry after subtracting the fixed blocks is
at least $1-y-p>0$, and
$$
(1-y-p)(33\gamma/5120-63p\cdot24^2)>63\cdot24^2(y/2+p)^2.
$$
Thus every hidden Gram is positive definite. All hidden dots away from
row $u$ agree with the baseline, so a common orthogonal map aligns all
those rows exactly. Fix that realization of alternative $u$.

## What can be decoded

One norm for column $a$ of $V$ gives either $\gamma d^2$ or
$(1-t)\gamma d^2$, distinguishing both entire answer strings. With
individual rows, every skipped row on the baseline hides an alternative
with the opposite answer to the announced pair.

Even for simultaneous correctness on every request, the exact minimum
worst-case error on this library at hard cap $0\le q\le64$ is
$p=(64-q)/(128-q)$. At fixed coins a correct baseline answer forces
at least $64-q$ erroneous alternatives. Summing gives
$64p\ge(64-q)(1-p)$ for any worst-case error $p$. For equality sample
$q$ distinct rows uniformly. Output the changed string upon detecting
any difference from the baseline. Otherwise choose that string with
probability $p$ and the baseline string with probability $1-p$.

This gives the same error curve as the [smaller-gap example](library.md)
and a lower bound over all compatible arrays at gap $1/320$. The matching
rule uses the library. The [exact check](row_gap.py) verifies the dual
equations for all 63 choices of $a$ and 64 choices of $u$, all entry
ratios and the Schur inequality. Run from the repository root and compare
with the [recorded output](row_gap.txt).

~~~sh
set -e -o pipefail
d=artifacts/tc-followup/reviews/vector-cost
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$d/row_gap.py" | cmp - "$d/row_gap.txt"
~~~
