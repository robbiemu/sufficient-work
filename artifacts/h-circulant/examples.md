# Fourier endpoints at finite widths

For the sampled sign words below the polar factor wins on maximum entry
error at every odd width through 23. At width 32749 the endpoint heuristic
has lower maximum error, yet loses many more signs. Neither comparison is
a guarantee for other words. These tests use the ideal $Q_*$ formula from
[the construction](phase.md) with $e=\epsilon$, in floating point.
They do not implement the [balancing walk](balance.md) or rational output.

## Replay

From the checkout root with Python 3.12.16 and NumPy 2.5.4, run

~~~sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 python3 -B artifacts/h-circulant/phase.py
~~~

[The script](phase.py) computes $\epsilon$ only at $d$th roots of unity.
Even the skew examples provide no all-circle estimate. Rows with
$\epsilon>1/2$ exercise the formula outside the theorem's hypothesis.
Write $Q=Q_*$, $U$ for ordinary polar normalization, $D=C^{-\top}$.
The column "op" is $\|Q-C\|_{2\to2}$. For each map $M$ report
$E_M=\max_j|\sqrt d\,M_{j0}-a_j|$ and count as "bad" all
$j$ with $a_j\sqrt d\,M_{j0}\le10^{-10}$, including numerical zeros.
Each column is a shift of the first. The replay checks the Fourier
round trip, orthogonality of $Q,U$, and $C^\top D=I$ within $10^{-10}$.
Through width 23 it also checks against dense matrices, SVD and inversion.

~~~text
    d    eps     op    E_Q  bad    E_U  bad    E_D  bad  j   eps'     u'j
    4 0.0000 0.0000 0.0000    0 0.0000    0 0.0000    0
    3 0.4226 0.6774 0.6401    0 0.4226    0 1.0000    1  1 0.4226 -0.5774
    5 0.3416 0.7794 1.2805    1 0.3416    0 0.6667    0  1 0.3416 -1.3416
    7 0.6220 0.8566 1.5018    0 0.3089    0 1.0000    3  1 0.6986 -0.4195
    9 0.5440 0.9688 1.1622    1 0.6667    0 1.6667    1  1 0.5440 -0.3333
   11 0.3730 0.9058 1.0945    2 0.5274    0 1.1030    1  7 0.6985  1.1094
   13 0.3186 0.8614 1.1897    2 0.3186    0 0.7333    0  1 0.8309  1.1673
   15 0.2618 0.8253 0.9233    0 0.3985    0 0.8405    0  4 0.7418 -0.6785
   17 0.4167 0.9273 0.9981    0 0.5084    0 1.1908    0  3 0.7523  0.9139
   19 0.2571 0.8138 0.9547    0 0.4394    0 0.8519    0  9 0.8244 -0.3545
   21 0.3619 0.8996 1.0830    2 0.4877    0 1.1635    0  4 0.7454  0.4477
   23 0.3745 0.8970 1.1228    0 0.4751    0 1.0916    0  5 0.8381 -0.0772
  128 0.3514 0.8934 1.4161   18 0.3434    0 0.7329    0 51 0.4835  0.0880
   61 0.6375 0.9853 1.5594   20 1.8720    2 4.7109    3  1 0.7920 -0.1651
  509 0.7470 0.9904 1.9180  166 1.9557   10 4.6734   11  1 0.7951 -0.1017
 4093 0.5916 0.9720 1.9900 1250 1.9844   30 4.3147   31  1 0.5627 -0.0340
32749 0.4332 0.9343 1.8587 7808 1.9945   88 4.1294   89  1 0.4390 -0.0117
~~~

## Inputs and decisions

* Width four checks the integer Gram identity for $(1,1,1,-1)$ and $Q=C$.
* At each odd width through 23 enumerate all words with $a_0=1$
  and $a_{-j}=(-1)^j a_j$ for $1\le j\le(d-1)/2$. Minimize $\epsilon$.
  For that word enumerate all Fourier endpoint signs and minimize $E_Q$.
  Both searches take the first minimum in increasing bitmask order
  (lowest positive index first in the bits, zero means plus), rounding
  computed floating-point objectives to 12 and 10 decimal places respectively.
  Tiny residuals at a mathematically zero lift can split a tie. At width 19
  the independent higher-precision replay chose mask 302 in place of 367.
  Both give $E_Q=0.9547$ to the displayed precision. Width three uses
  the two-sided $\epsilon$, larger than the illustrative scale in [phase.md](phase.md).
* Width 128 uses the [planted layer word](layer.md). The last four
  widths are the largest primes $p\equiv1\bmod 4$ below $2^r$ for
  $r=6,9,12,15$. Start with the quadratic character $\chi$ modulo $p$,
  replace $\chi(0)=0$ by one and flip $k=\lfloor(\sqrt p-1)/4\rfloor$
  negative pairs $\pm j$ to plus. Sample positive representatives without
  replacement using NumPy's default generator seeded afresh with zero.
* Above width 23 use 32 trials starting with random signs (fresh seed zero).
  Write the trial spectrum as $\text{base}+\Delta s$ with diagonal
  $\Delta$. For error $x=\sqrt d\,Qe_0-a$, put
  $w=x-\operatorname{clip}(x,-1,1)$ and let $F$ be the unitary DFT.
  Between trials independently flip eligible signs with probability $1/4$.
  Eligibility means $s_j\Re(\overline{\Delta_j}(Fw)_j)>|\Delta_j|^2\|w\|_0/d$,
  where $\|w\|_0$ counts nonzeros. This favors directions that reduce the
  squared excess to first order. Keep the smallest observed $E_Q$.
* The final three columns test the [polar perturbation](phase.md).
  Select the first nonzero index $j$ minimizing
  $(\sqrt d\,U_{j0}-a_j)^2+((U^2)_{2j,0})^2$ rounded to 12 places.
  Flip $j$ in every row except width four. Also flip $-j$ in the odd
  skew rows through width 23. Recompute
  $\epsilon'$ and $u'_j=\sqrt d\,U'_{j0}$. Small skew widths give
  mixed results. For example at width 5 the entry still exceeds one in magnitude.

## Two checks by hand

At width five the word is $(1,1,1,1,-1)$. The DC multiplier becomes
one and both nonreal pairs have radius $2/3$ before the imaginary lift.
At indices $4+\ell$ modulo five, the scaled column $\sqrt5\,Qe_0$ has
value $-\sqrt5/3$ for $\ell=0$. Elsewhere its values are
$$
 \sqrt5/3+(2/3)\sum_{k=1}^2 s_k\sin(2\pi k\ell/5).
$$
The sine sums run through $\pm(\sin(2\pi/5)\pm\sin(\pi/5))$ for every
choice of signs. Exactly one entry is negative among these four, so even
exhaustive endpoint search at this scale cannot preserve the word.

For the prime inputs the character is even. Its nonzero shifts have
correlation $-1$ since $(j+h)/j$ for $j\ne0$ runs over all residues
except $1$ when $h\ne0$. Thus its unnormalized Fourier values away
from DC are real with magnitude $\sqrt p$. The edits change each by
at most $1+4k<\sqrt p$ and keep them real. Polar normalization therefore
recovers the original character spectrum divided by $\sqrt p$ there,
and sets DC to one. Hence $\sqrt p\,Ue_0=\chi+\mathbf1/\sqrt p$.
Every flipped pair has the wrong polar signs, and the scaled entry at
zero is small even before the extra one-bit perturbation. The script
checks this identity. No asymptotic rate for the sampled words is assumed.
