# When can we choose the pair ratios after looking?

This answers [the first checkpoint's test](../../docs/hadamard-follow-up.md#exact-next-check). Let $d=2N$, with flat input and consecutive pairs. For a sign Hadamard $A$ write
$$
 C_{pv}=A_{p,2v}A_{p,2v+1},\qquad S_p=\sum_{v=0}^{N-1}\epsilon_v C_{pv}.
$$
Choose a ratio $\epsilon_v$ for each pair, then its orientation $s_{2v}$, with $s_{2v+1}=\epsilon_v s_{2v}$. The proposed sufficient test for the ratios is
$$
 \max_p S_p\le\frac{N\ln 2}{2\ln(2d)}. \tag{1}
$$
It can be impossible even when all entries are known. We can keep an aggregate test in place of the worst row.

## Three completions of ten columns

The [width-32 example](../h-followup/golay.md) specifies the Walsh column labels $0,1,2,3,4,5,8,9,16,17$ first. Complete in ascending order. Then vary the entries at physical positions $11,13,15$, counting from zero. For each completion [the replay](pairs.py) checks all $2^{16}$ choices of ratios.

| Last three specified labels | Minimum of $\max S_p$ | Minimizers | First bad $(p,S_p)$ for the anchor rule | First bad for pivots |
| --- | ---: | ---: | --- | --- |
| $7,11,13$ | 0 | 12,870 | none | none |
| $13,11,7$ | 0 | 6,864 | $(2,4)$ | none |
| $11,13,7$ | 2 | 13,728 | $(6,4)$ | $(0,4)$ |

The anchor rule reads row zero and multiplies each anchor pair product by alternating signs. A stronger rule for hidden signed Walsh first dephases each column by its anchor entry. Whenever two columns have identical labels on the pivot rows so far, scan them for a distinguishing row and append that row on all columns. Each new row difference is independent of the preceding ones in the hidden binary coordinates. Otherwise agreement on the preceding rows would imply agreement on the new one. With $d=2^k$, at most $k$ pivots recover all labels in an unknown invertible coordinate system, up to a common translation. Alternate signs separately for each XOR of paired labels and multiply by the anchor products. The common translation and row signs both cancel. This takes at most $d(1+3k)$ probes and $O(d(1+k))$ time using binary labels. Success outside this promise is tested only on the displayed examples.

For signed Walsh, dephased product columns with the same XOR are identical and those with different XORs are orthogonal. Thus zero is achievable exactly when every multiplicity is even. In the third completion the four XORs $1,13,7,11$ have multiplicities $13,1,1,1$. Also $\sum_p S_p=0$ by column orthogonality. Since the cap in (1) is $4/3$ and scores are even integers, any success would have all scores zero. This already rules out (1).

The two rules use 32 and 254 probes respectively on each completion. On the [width-256 switch](../h-followup/switches.md) with original adjacent pairs both give zero at 256 and 2,814 probes. The full checks occur after selection and give no feedback.

## A whole range with no successful ratios

Put $N=2^n$, $n\ge2$. Use rows $(a,y)$ and adjacent columns $(v,0),(v,1)$, for $a$ a bit and $y,v$ binary $n$-vectors. Let $L$ and $I+L$ both be invertible over the binary field. For example take a direct sum of multiplication by $X$ modulo $X^2+X+1$, first using one $X^3+X+1$ summand if $n$ is odd. Neither polynomial has zero or one as a root. For a permutation $\pi$ set
$$
 A_{(a,y),(v,0)}=(-1)^{y\cdot v},\qquad
 A_{(a,y),(v,1)}=(-1)^{a+\pi(y)\cdot Lv}.
$$
This is Hadamard by summing the two halves. Pair products are Walsh characters at $f(y)=y+L^\top\pi(y)$ with a common sign $(-1)^a$. If $f$ is onto, as it is for the identity permutation, every Walsh coefficient of the ratio vector occurs with **both signs**. Parseval forces a peak at least $\sqrt N$. The largest allowed even score is $2\lfloor N/(4(n+2))\rfloor$.

| $d$ | 8 | 16 | 32 | 64 | 128 | 256 | 512 | 1,024 | 2,048 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Allowed even score | 0 | 0 | 0 | 2 | 4 | 6 | 12 | 22 | 42 |
| Peak of tensor ratios | 2 | 4 | 4 | 8 | 8 | 16 | 16 | 32 | 32 |

Through $d=1,024$ the allowed score squared is less than $N$. For $n\ge10$, tensor copies of $(1,1,1,-1)$, with one further $(1,1)$ if $n$ is odd. This gives squared peak $N$ or $2N$ respectively and meets (1). Check $n=10,11$ directly. On increasing $n$ by two the peak doubles while the unrounded cap increases by a factor greater than two.

When $f$ misses a value, choose that character as the ratio vector for zero scores. A transposition of two images of the identity removes both old labels, since $L^\top$ is invertible and the two $y$'s differ. At $d=256$ swapping 64 and 127 leaves 32 and 84 missing. With the left half and coordinates public, one can find $f$ by $nN$ probes on right-half basis columns. The example takes 896 probes. For (1) the distinction between an exact zero and an impossible cap can thus depend on a single transposition.

In contrast the flat HS target is met throughout this family, including the impossible cases. Use all ratios $+1$ and the tensor signs as orientations. Each half contributes at most $\sqrt{2N}$ in magnitude, hence the total is at most $2\sqrt d$.

## Retaining an aggregate test

For a general table put $L_0=\ln(4d)$ and $\lambda=\sqrt{2L_0/d}$. Under independent random orientations the raw response is a sum of $(N+S_p)/2$ independent doubled signs in row $p$. The expected two-sided exponential score is
$$
 F(\epsilon)=2e^{-\lambda^2 d}\sum_p \cosh(2\lambda)^{(N+S_p)/2}.
$$
If $F<1$, some choice of orientations meets the peak. Under independent random ratios the mean is $2d e^{-\lambda^2 d}\cosh(\lambda)^d\le1/2$. Conditional expectations can choose both stages with a full scan by updating one row accumulator per choice. This replaces the hard cap by a sufficient average condition. It does not give a fast raw-table evaluation.

Here is a second, energy-based certificate. For $L_0\ge 6+2\sqrt3$ write $v_p=S_p/N$. If
$$
 \frac1d\sum_p v_p^2 < \frac1{2\sqrt d}, \tag{2}
$$
there are good orientations. In fact optimizing the exponential parameter separately per row bounds the failure probability by $2\sum_p f(v_p)$ with $f(v)=\exp(-L_0/(1+v))$, $f(-1)=0$. Its third derivative on $(-1,1)$ has the sign of $L_0^2-6L_0(1+v)+6(1+v)^2$, hence is nonnegative. The integral Taylor remainder divided by $v^2$ is $\int_0^1(1-s)f''(sv)\,ds$, increasing in $v$. Comparing at $v=1$ and using continuity gives
$$
 f(v)\le e^{-L_0}(1+L_0v)+ e^{-L_0/2}v^2 .
$$
Since $\sum_p v_p=0$, the summed bound is at most $1/2+\sqrt d\,d^{-1}\sum_p v_p^2<1$.

In particular any ratios work under the promise $\|C^\top C/d\|_{\rm op}<\sqrt d/4$, by $\|\epsilon\|_2^2=N$. In the surjective family $C^\top C=dI$, although the small sizes in the table are outside the logarithm premise of this certificate. Conversely, consecutive natural Walsh pairs can all have the same product column. For positive ratios $v_p=\pm1$ in equal numbers, so (2) fails, even though the alternating rule gives zero. The two checks use different information. Finding lightweight deterministic orientations for unknown product tables remains open.

Run `python3 -B artifacts/h-geometry/pairs.py` for the finite ratio, probe and peak tests. The aggregate estimates above are analytic.
