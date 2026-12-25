# Smaller fixed-point caps at zero second loss

Continue the [four-draw fixed-point calculation](positive-fixed.md) at $B=0$. For any fixed $0<\alpha<1$ the integer magnitudes are bounded by $\alpha T$, where $T=4^d$. The amplitude cap on the actual numbers is $\alpha\sqrt T$. Retain either endpoint convention, including the case of just the positive endpoint excluded. Let $E=4T^2\min D_1$.

* For every $27/32<\alpha<1$ the eventual value is **20**. This also holds at $\alpha=27/32$ if the negative endpoint is included.
* For **every fixed rational** $0<\alpha<1$, there is a finite procedure returning the eventual value of $E$ separately on each residue class of $d$ modulo a computable period. The proof allows period 1. It leaves open whether any of these optimal sequences actually has nontrivial period.

These statements apply to deterministic or stochastic joint decisions and to local decisions with or without common coins. As in the [integer reduction](positive-fixed.md#integer-reduction), once the first error tends to zero, mixed tables are impossible at zero second loss. The nearest pure assignment can be used deterministically with exact second outputs.

## A uniform upper bound

Use $x=(9,-1)$, $y=(5,3)$, first columns $x,2x+y$ and second columns $w=((224-5T)/6,-T/2)$ and $w'=y$. The integer matrices are
$$
 M=\begin{pmatrix}3T/32&-5T/32+3\\3T/32&-5T/32-1\end{pmatrix},
 \qquad
 H=\frac{T}{32}\begin{pmatrix}15&7\\27&19\end{pmatrix}.
$$
These are integral for large $d$ since $T\equiv4\pmod6$. The high first outputs and both second outputs are exact. Low first errors in units of $1/T$ are $(-3,1),(3,-1)$. The maximum integer magnitude is $27T/32$ eventually. Flipping the first coordinate makes the extreme entry negative.

For a smaller cap take the unique nonnegative $q$ with $27/32<\mu=2^q\alpha\le27/16$, using $q=0$ if already in that interval. Use grid exponent $d-q$ and the above code when $\mu\le1$. When $\mu>1$, use the [zero-second-loss code at integer cap $T+5$](positive-fixed.md#constructing-the-books) at exponent $d-q$. The coarser grid is a subset of the requested grid. With the finer grid's accounting, the resulting upper bound $E_{\max}$ is $16^q$ times 20 or 4 respectively. In particular
$$
 \alpha^4 E_{\max}\le\max\{20,4(27/16)^4\}<36.
$$

## Determinant reduction

Use the [integer notation](positive-fixed.md#integer-reduction) with low first errors $a,f$, high errors $c,l$, $b_0=f-2a$, $e=l-2c$, $s=n^\top a$, $t=n^\top b_0$, $n=(-1,1)^\top$, $C_0=a_1t-(b_0)_1s$. For clarity the values of the integer rows $P=M_1$, $D=M_2-M_1$, and the high matrix are
$$
 Px=T+a_1,\quad Py=(b_0)_1,\quad Dx=s,\quad Dy=t,\quad
 Hx=TU+c,\quad Hy=TV+e .
$$
The reversed ordering would require $|t|\ge33/\alpha^2$ by (1) there. This contradicts $t^2\le10E_{\max}$. Thus $U=(4,7)^\top$, $V=(3,6)^\top$ and $|t|\ge6/\alpha^2$. Also $(b_0)_1\ne t$, since otherwise $\|b_0\|^2=5t^2\le5E_{\max}$ would contradict the upper bound.

After a coordinate permutation let $\Delta=\det[x\ y]>0$. Put $h=(y_2,-y_1)$, $z_D=(D_2,-D_1)^\top$, $g=(1,1)^\top$ and
$$
 L=\det M=(tT+C_0)/\Delta,\qquad
 \beta=U-(s/t)V.
$$
The useful integer identities are
$$
 x=(\Delta z_D+s y)/t,\qquad M=(g L h+b_0 D)/t,
 \qquad Dw=2T,\qquad L h w=2T(t-(b_0)_1).
$$
Thus $L$ divides $2C_0(t-(b_0)_1)$ by eliminating $T$. Moreover $\Delta$ divides
$$
 J=\gcd_{i=1,2}\big(t(t c_i-s e_i)-(tU_i-sV_i)C_0\big)
$$
by the same two-row minors as in the preceding proof.

## Why $E<20$ is impossible for $\alpha<1$

Suppose $E\le19$. Then $7\le |t|\le13$. The finite checks in this step are supplied by [an integer enumeration](check_positive_small.py).

If $\Delta\to\infty$, then $|D_i|\le\alpha |t|/6+o(1)$. At least one coordinate of $D$ has magnitude at least 2 since $Dw=2T$ and $|w_i|<T$. Thus $|t|=13$. Among the 76 eight-coordinate error tuples with $E\le19$ and $|t|=13$ every $J$ is nonzero, excluding this case.

Otherwise fix $\Delta,x,y$ on a subsequence, with $y\ge0$ by coordinate signs. Then $L$ grows, so $C_0=0$. Also $w'=y$ and $e=0$ by the limiting invertibility of $H/T$. Thus $l=2c$. We need $\|y\|_1\ge7$ and $\|y\|_\infty<|t|/2$. In particular $|t|\ge9$ and $y_i\ge1$. The four low integer errors with squared sum at most 19, $C_0=0$ and $|t|\ge9$ give 26 tuples, all with $|t|$ in $\{9,10,12\}$. For $|t|=12$ they all have $(b_0)_1/t=-1/2$.

We bound $\Delta$ independently of $\alpha<1$. With $H_2^*=\lim H_2/T$,
$$
 D=(t/6)H_2^*+(s-7t/6)h/\Delta .
$$
If $|t|\le11$, the bound $\|D\|_\infty\ge2$ implies $\Delta\le565$ using $|s|\le6$ and $\|h\|_\infty\le5$. For $|t|=12$, integrality of $P=T h/\Delta-D/2$ forces both entries of $D$ even since the denominators of $T h/\Delta$ are odd eventually. If $\|D\|_\infty\le2$, the equation $Dy=\pm12$ would require a coordinate of $y$, its sum or its absolute difference to be 6. This is impossible since $1\le y_i\le5$ and the sum is at least 7. Thus $\|D\|_\infty\ge4$, and the same displayed identity gives $\Delta\le50$.

For each surviving low tuple take all $c$ with $\|a\|^2+\|f\|^2+5\|c\|^2\le19$, giving 66 full tuples. Enumerate $1\le\Delta\le565$, the indicated $y$, the integers $x_2$ with $|7y_2-6x_2|<\Delta$, and $x_1=(\Delta+x_2 y_1)/y_2$ integral. Require every limiting matrix entry after division by $T$ to have magnitude strictly less than 1. For the exact low second word use
$$
 w=\frac{2(t-(b_0)_1)(t x-s y)+2Tt y}{t^2}.
$$
Simultaneous integrality of $M,H,w$ can be tested over the residues of $4^d$ modulo $\Delta t^2$ starting at $d=12$ and stopping at repetition. No candidate survives. This proves the claimed lower bound.

## A finite procedure for each rational ratio

The following procedure is for eventual values and can be very large. The [checker](check_positive_small.py) covers the preceding $E<20$ exclusion and explicit construction. The general procedure here is a proof of finiteness.

Enumerate every integer error tuple with $E\le E_{\max}$ consistent with the displayed inequalities, then enumerate fixed integer vectors $y,D$ with $Dy=t$. For these vectors it suffices to use the ceilings of these two quantities as the respective bounds on their infinity norms.
$$
 \alpha\big(|t|/2+|t-(b_0)_1|\big),\qquad
 \alpha\big(|s-t U_2/V_2|+|t/V_2|\big).
$$
Indeed in $w=A x+B y$ the exact low equations give $A\to2(t-(b_0)_1)/t$, $B/T\to2/t$. The second bound follows by writing $D$ in the basis $P,H_2$, whose coefficients times $T$ tend to $s-tU_2/V_2,t/V_2$. Taking ceilings suffices eventually by integrality and finiteness of the possible errors.

Whenever $J\ne0$, enumerate the positive divisors $\Delta$ of $J$. If $J=0$ and $C_0\ne0$, enumerate the signed divisors $L$ of $2C_0(t-(b_0)_1)$. In either case a fixed factor determines the other as a rational linear function of $T$. The identities above determine $x,M$, then $H=[TU+c\ TV+e][x\ y]^{-1}$ and the unique exact second words by inversion. The relevant determinants are nonzero eventually. Test the actual book entries for integrality and the prescribed caps, checking the original equations. All tests involve rational functions of $T$. A nonpolynomial rational function with rational coefficients cannot be integral for arbitrarily large integer $T$ since polynomial division gives a rational polynomial of bounded denominator plus a nonzero remainder tending to zero. Polynomial integrality is a residue condition on $T$. Signs of rational functions are eventually fixed by leading terms. This gives a finite periodic test because powers of four modulo any fixed integer eventually repeat.

It remains to handle $J=C_0=0$. Then $t c=s e$ and
$$
 H=\big(\beta L h+(TV+e)D\big)/t.
$$
Write $e=\eta\beta+\xi V$ in the fixed independent basis $\beta,V$. Exact high output gives
$$
 (T+\xi)Dw'=tT,\qquad L h w'=-\eta Dw'.
$$
The first equation forces $Dw'=t$ and $\xi=0$ eventually by integrality. If $\eta\ne0$, $L$ divides the fixed nonzero rational $-\eta t$ in the sense that $-\eta t/L$ is an integer. This leaves finitely many fixed factors to test as before. Otherwise $e=c=0$, $w'=y$, and
$$
 w=\frac{2(t-(b_0)_1)\Delta}{t^2}z_D+\frac{2T}{t}y .
$$

Now $\Delta |L|=|t|T$. Write $|t|=o2^r$ with $o$ odd. Enumerate factorizations $o=o_1 o_2$ into positive integers. The remaining choices are
$$
 \Delta=o_1 2^j,\qquad |L|=o_2 2^{2d+r-j},
 \qquad 0\le j\le2d+r,\qquad \operatorname{sign}(L)=\operatorname{sign}(t).
$$
Each book entry is a rational linear combination of $T,1$ and at most one of $\Delta,|L|$. Clear fixed denominators for all integrality and cap tests. Congruences depend only on the residues of $T,\Delta,|L|$ modulo a fixed integer. In a cap inequality, substituting $T=\Delta |L|/|t|$ gives a sign test of the form $A\Delta |L|+B X+C'$ with $X$ one factor. If both factors are sufficiently large the sign is fixed, including exact zero. For integer coefficients each factor larger than $1+|B|+|C'|$ suffices. Smaller fixed factors are handled by the preceding fixed-factor tests.

Finally powers of two modulo the congruence modulus have a finite transient and period. Handle the finitely many choices where either exponent is below the transient or below a bound ensuring the cap signs have stabilized as fixed factors. In the remaining interval of $j$, all tests depend only on $d,j$ modulo a fixed period. For each sufficiently large $d$ the interval contains every residue of $j$. Taking a common period over the finite list and minimizing $E$ in each residue class of $d$ finishes the procedure. This covers both endpoint conventions by keeping the original weak or strict signs in the cap tests.

## Replay

Compare the [transcript](check_positive_small.txt) from this directory with

    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B check_positive_small.py | cmp - check_positive_small.txt

The constructive $E=20$ check uses $d=5,\ldots,40$. No assertion about the first exponent of validity is needed.
