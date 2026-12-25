# Fixed-point books on the four positive draws

The [one-bit positive-vector example](positive-vectors.md) has two distinct storage costs. Its three indices cost **three bits per draw**. Its two shared matrices and four private columns contain 16 numbers. A common signed register of width $b$ costs **$16b$ bits once** for the entries, with the format known to both sides. Products, sums and losses below use exact arithmetic. There is no rounding after a multiply, clipping, overflow, change of books during a run or charge here for representing an encoder's randomization probabilities.

With an optimal split of a common two's-complement register and exact second output, the least first loss is eventually
$$
 2^{-2b}\begin{cases}8&b\text{ odd},\\4&b\text{ even}.\end{cases}
$$
The same values hold for separate and joint encoders, with and without coins. Dropping the most negative endpoint changes the two constants to 10 and 8. A second distinction appears at the **joint budget cutoff**. There, with the split optimized, the deterministic minimum has order $2^{-2b}$ and the stochastic minimum has order $2^{-4b}$.

## Model and results

Use the [same four equiprobable draws and encoder contract](positive-vectors.md#contract). In order $L_1,L_2,H_1,H_2$ the first targets are $(1,1),(2,2),(4,7),(11,20)$. The second targets are $2z,2z,3z,3z$ with $z=(1,2)^\top$. Write $D_t$ for the mean squared Euclidean error of product $t$. We minimize $D_1$ at $D_2\le B$. In particular, local tables can choose the row by type, the first word by subscript and the second word by type. The exact tables away from the joint cutoff use this local choice.

Write $R=2^d$, $T=R^2$ and store each number as an integer divided by $R$. A product has denominator $T$. With $m,d\ge0$ integer and fractional bits besides the sign, let
$$
 b=1+m+d,\qquad K=2^{b-1},\qquad \alpha=K/T=2^{m-d}.
$$
Two's complement allows integers $[-K,K-1]$. The symmetric format allows $[-K+1,K-1]$. For proofs we also use the inclusive relaxation $[-K,K]$. A simultaneous sign flip of a column of both matrices and that coordinate of every private word preserves products. This matters at the two's-complement endpoint.

### Zero second loss at other amplitude caps

For a fixed real $\alpha\ge1$ one can instead ask for the inclusive entry cap $A=\alpha R$ or the strict cap $|\text{entry}|<\alpha R$. These allow integer magnitudes at most or strictly less than $\alpha T$. The following are **eventual exact** values of $E=4T^2\min D_1$ at $B=0$.

| $\alpha$ | Inclusive | Strict |
| --- | ---: | ---: |
| $1$ | 8 | 10 |
| $1<\alpha<7/4$ | 4 | 4 |
| $7/4$ | 2 | 4 |
| $7/4<\alpha<2$ | 2 | 2 |
| $2$ | 1 | 2 |
| $\alpha>2$ | 1 | 1 |

The inclusive endpoints in the table are attainable with the positive endpoint removed when $\alpha T$ is integral. The table treats $\alpha$ as fixed. The threshold in $T$ can depend on $\alpha$.

### Exact budgets up to any fixed distance below the joint cutoff

Let $C=1565/7252$, the [real joint cutoff](positive-vectors.md#four-draws-and-an-extra-word). Fix $0<\delta<C$. For all sufficiently large $b$, **uniformly over $0\le B\le C-\delta$**, an optimal register uses
$$
 m=\lceil(b-1)/2\rceil,\qquad d=\lfloor(b-1)/2\rfloor.
$$
The next tables give $2^{2b}\min D_1=\alpha^2 E$ for this optimum over splits. They also hold for the displayed split on its own. The endpoint conventions apply to every local or joint class, including shared coins and stochastic joint decisions.

For even $b$ we have $\alpha=2$. Two's complement gives **4** throughout. The symmetric format gives **8** for $B<1/(2T^2)$ and **4** thereafter.

For odd $b$ we have $\alpha=1$. Use $Q=2T^2 B$ and set
$$
 s_0=(T+32)\bmod 5\in\{1,3\},\qquad j=\operatorname{nearestInteger}\big(17(T+1)/61\big),
$$
$$
 Q_4=2\left(\frac{2T-96+3s_0}{5}\right)^2,\qquad
 Q_7=8+(5j-T-1)^2+(6j-2T-2)^2 .
$$

| Two's complement | $2^{2b}\min D_1$ | Symmetric | $2^{2b}\min D_1$ |
| --- | ---: | --- | ---: |
| $0\le Q<9$ | 8 | $0\le Q<2$ | 10 |
| $9\le Q<Q_4$ | 7 | $2\le Q<Q_7$ | 8 |
| | | $Q_7\le Q<Q_4$ | 7 |
| $Q\ge Q_4$ | 4 | $Q\ge Q_4$ | 4 |

Here $Q_7/(2T^2)$ tends to $8/61$ from above and $Q_4/(2T^2)$ tends to $4/25$ from below. The inclusive relaxation at odd $b$ changes the switch at 9 to 8. Local encoders at **the displayed split** obey the same tables for all $0\le B\le C$ for sufficiently large $b$.

### The joint cutoff with an optimized register

For either register format and joint encoding, uniformly for $0\le B\le C$, the orders with $K=2^{b-1}$ are

| Decisions | Least $D_1$ |
| --- | --- |
| Deterministic | $\Theta(K^{-2})$ |
| Stochastic | $\Theta(\min\{K^{-2}, C-B+K^{-4}\})$ |

If the joint encoder uses at most $s_b$ independent fair bits per draw, the stochastic row becomes
$$
 \Theta\big(\min\{K^{-2}, C-B+K^{-4}+2^{-s_b}\}\big).
$$
These random bits are local to the encoder. Only the three indices are transmitted. At $B=C$, $4(b-1)$ fair bits suffice to retain the unrestricted stochastic order. With at most $2(b-1)$ fair bits the deterministic order applies.

The smallest budget giving **exact first output** is $C+\Theta(K^{-2})$ in both joint classes. At any fixed $B>C$ the joint minimum therefore eventually vanishes. The local exact-first cutoff is 1 for all sufficiently large widths.

## Integer reduction

It suffices to argue along arbitrary sequences of increasing precisions. We use the [assignment proof](positive-vectors.md#what-changing-assignments-can-do) and [uniform cap estimate](positive-uniform.md#statement) for the real books. If $D_1\to0$, the four distinct first labels exhaust the four cells. Each label has one close cell, which minimizes its first error, and every other choice costs a fixed positive amount. Thus the total probability of a wrong first cell is $O(D_1)$. On the designated row for each draw, take a nearest second word. The resulting deterministic second loss is at most $B/(1-O(D_1))$. Locality forces a pure table with both lows in the same row. A mixed table has invertible limiting first matrices, so a subsequence converging to one requires $\liminf B\ge C$ by the mixed least-squares bound. This excludes mixed tables uniformly on $0\le B\le C-\delta$.

Use integer books $M,H$ for the low and high rows, first words $x,2x+y$, ordered by the low labels, and low and high second words $w,w'$. The letters here denote the stored integers. Write $g=(1,1)^\top$, $n=(-1,1)^\top$. For the four first residuals in units $1/T$ put
$$
 Mx=Tg+a,\quad My=b_0=f-2a,\qquad
 Hx=TU+c,\quad Hy=TV+e,\quad e=l-2c .
$$
Normally $U=(4,7)^\top,V=(3,6)^\top$. Reversing the high slots gives $U=(11,20)^\top,V=(-18,-33)^\top$. The nearest first loss has numerator
$$
 E=\|a\|^2+\|f\|^2+\|c\|^2+\|l\|^2
$$
over $4T^2$. Thus $D_1\ge E/(4T^2)$. For a fixed cap ratio the constructions below keep $E$ bounded, so for a lower bound we can pass to a subsequence with fixed integer errors and ordering.

Write $P$ for the first row of $M$, $D$ for the second row minus the first, $s=n^\top a$, $t=n^\top b_0$, $m_0=|t|$ and $C_0=a_1 t-(b_0)_1s$. The first words are independent eventually since the high target matrix is invertible. Expressing $D$ in the basis $P,H_2$ by their values on $x,y$ gives
$$
 D=O(T^{-1})P+\big(t/(T V_2)+O(T^{-2})\big)H_2 .
$$
For a nearest low second word, $Mw/T$ is bounded and $\nu=Dw/T$ obeys $\nu\ge 2(1-\sqrt{B})-o(1)$ by projection onto $n$ and the two low draws. The missing product satisfies $|H_2 w|\le2\alpha^2 T^2$. Consequently
$$
 \frac{|V_2|(1-\sqrt B)}{\alpha^2}-o(1)\ \le\ m_0\ \le\ \sqrt{10E}. \tag{1}
$$
This excludes the reverse ordering in every lower-bound case below. For $\alpha=1,E\le9$ and $\alpha=2,E\le1$ use $B\le C$. For $1<\alpha<2,E\le3$ use $B=0$.

The same identity shows $H_2w/T$ diverges in magnitude. Hence the high row has a different nearest word $w'$. If $Mw'/T$ stays bounded its transverse component tends to zero. Both designated second distances are at most $\sqrt{2C}+o(1)$, and the targets are $\sqrt5$ apart. Each target has distance at least $\sqrt2$ from the line through $g$. It follows that for pure tables, eventually the nearest second predictions even allowing a change of row are the designated ones. Both nearest losses can be realized together by the deterministic local table, including when nearest words are tied. Thus **random choices cannot interpolate the switches**. The least second loss for such books has numerator
$$
 \|Mw-2Tz\|^2+\|Hw'-3Tz\|^2
$$
over $2T^2$.

We record a useful boundedness fact. Solving for $w$ in the basis $x,y$ using $P,D$ gives a bounded coefficient on $x$ and coefficient $T\nu/t+O(1)$ on $y$. Since $w,x=O(T)$ and $\nu$ is bounded below by a positive constant, $y$ is bounded. Pass to a fixed $y$. Write $\Delta=\det[x\ y]$, $h=(y_2,-y_1)$, $k=(-x_2,x_1)$. Any row with values $u,v$ on $x,y$ is $(u h+v k)/\Delta$. In particular
$$
 D=(s h+t k)/\Delta.
$$
This row is bounded, by the preceding basis identity and the cap. If $|\Delta|$ stays bounded then $x$ is bounded too. We can fix $x,y$, flip coordinates and permute them to obtain $y\ge0,\Delta>0$. These changes may relax two's complement to an inclusive interval in a lower bound. In this case
$$
 \|y\|_1\ge 6/\alpha,\qquad
 \|y\|_\infty\le\frac{\alpha m_0}{2(1-\sqrt B)-o(1)},\qquad
 H/T\longrightarrow [U\ V][x\ y]^{-1}. \tag{2}
$$
The first bound uses $Hy$. For the second, the term in $x$ drops out of $w/T$. Whenever the second loss tends to zero, invertibility and integrality give $w'=y$ eventually. In the other case $|\Delta|\to\infty$, the identity for $D$ gives $|D_i|\le\alpha m_0/6+o(1)$.

## Constructing the books

The table specifies integer words and first errors. Use the normal order, $w'=y$ and recover $M,H$ by the row formula above. A zero denotes the zero vector. All entries are integral for large $d$. The last column is the second-loss numerator over $2T^2$.

| Cap or format | $E$ | $x$ | $y$ | $a$ | $f$ | $c$ | $l$ | $w$ | Numerator |
| --- | ---: | --- | --- | --- | --- | --- | --- | --- | ---: |
| $T-1$ | 10 | $(7,3)$ | $(4,4)$ | $(-1,1)$ | $(2,-2)$ | 0 | 0 | $(24-T,12-T)$ | 0 |
| Two's complement $K=T$ | 8 | $(14,-2)$ | $(4,4)$ | $(-2,2)$ | 0 | 0 | 0 | $(48-T,-T)$ | 0 |
| $T-1$ | 8 | $(14,-2)$ | $(4,4)$ | $(-2,2)$ | 0 | 0 | 0 | $(49-T,1-T)$ | 2 |
| Two's complement $K=T$ | 7 | $(4-T/2,T/2-1)$ | $(-8,2)$ | $(-2,1)$ | 0 | $(1,1)$ | 0 | $(T-1,T)$ | 9 |
| $T-1$ | 7 | $(4-T/4,T/4-1)$ | $(-8,2)$ | $(-1,2)$ | 0 | $(-1,-1)$ | 0 | $(T-1,j)$ | $Q_7$ |
| $T-1$ | 4 | $(9,-1)$ | $(5,3)$ | $(-1,1)$ | $(1,-1)$ | 0 | 0 | $(s_0-T,(3(s_0-T)-96)/5)$ | $Q_4$ |
| $T+5$ | 4 | $(4,3)$ | $(3,3)$ | $(-1,1)$ | $(1,-1)$ | 0 | 0 | $(15-T,12-T)$ | 0 |
| $7T/4$ | 2 | $(7,-1)$ | $(2,2)$ | $(-1,1)$ | 0 | 0 | 0 | $(24-T,-T)$ | 0 |
| Two's complement $K=2T$ | 1 | $(7,-1)$ | $(2,2)$ | $(-1,0)$ | 0 | 0 | 0 | $(32-2T,-2T)$ | 0 |
| $2T-1$ | 1 | $(7,-1)$ | $(2,2)$ | $(-1,0)$ | 0 | 0 | 0 | $(33-2T,1-2T)$ | 1 |

Numeric caps in the table are inclusive integer magnitudes. Flip the second hidden coordinate in the two's-complement $E=7$ row. Its two extremal second coordinates then both equal $-T$. With the inclusive relaxation take $w=(T,T)$ instead for numerator 8. The $E=2$ row has a positive entry $7T/4$ and permits flipping that column. The cap checks follow by substitution. For instance, in the last three rows the high entries are $T(11,13)/16$ and $T(5,7)/4$. For $E=1$ the low rows are $(T/8,1-T/8)$ and $(T/8,-T/8)$. Their values at $(32-2T,-2T)$ are $2T$ and $4T$. Moving that word by $(1,1)$ adds exactly one to the first coordinate and frees the negative endpoint. This is the first even-width switch.

## Converse for the odd-width table

Here $\alpha=1$. We give the finite parts of the proof as small exact enumerations. The [checker](check_positive_fixed.py) implements the ranges and rejection tests below using integers only. All limiting arguments concern arbitrary subsequences. In particular the proof does not assume that one fixed determinant represents a growing sequence of books.

### Bounded determinants with $E\le7$

By (1) and (2), $m_0\le8$, $\|y\|_\infty<m_0$, $\|y\|_1\ge6$. A zero coordinate would force both entries of $b_0$ to be multiples of a number at least 6, impossible since $0<\|b_0\|^2\le5E\le35$. Thus $4\le m_0\le8$ and $1\le y_i\le m_0-1$.

Every two-row minor of the arrays of values on $x,y$ is divisible by $\Delta$. In particular this holds for $tT+C_0$ and for
$$
 (tU_i-sV_i)T+t c_i-s e_i\quad(i=1,2).
$$
Eliminating $T$ shows $\Delta$ divides the nonnegative integer
$$
 J=\gcd_{i=1,2}\left(t(t c_i-s e_i)-(tU_i-sV_i)C_0\right).
$$
The 2,684 tuples of eight integer errors with $E\le7,\ m_0\ge4$ have $J\le67$, and $J=0$ only for $m_0\le6$. Even if $J=0$ there is a small bound. From the limiting second row $H_2^*=\lim H_2/T$,
$$
 D=\tfrac t6 H_2^*+(s-7t/6)h/\Delta .
$$
Here $|s|\le3$. If $\Delta>212$ and $m_0\le5$, the coordinates of $D$ have magnitude strictly below 1, contradicting $Dy=t$. At $m_0=6$ their magnitudes are below 2, forcing $D=\pm(1,1)$ with matching sign since $0<y_i<6$. Then $H_2^*=(1,1)+(7-6s/t)h/\Delta$ exceeds the cap in one entry. This proves $\Delta\le212$.

For reproducibility, loop over these errors, $y$ and the positive divisors of $J$ up to 212, allowing every such integer when $J=0$. The bound $|7y_2-6x_2|\le\Delta$ limits $x_2$, and $x_1=(\Delta+x_2y_1)/y_2$ must be integral. For each of the eight matrix entries $(LT+S)/\Delta$, require $|L|\le\Delta$ and $LS\le0$ in case of equality. Require simultaneous divisibility for at least one residue of $T=4^d$ modulo $\Delta$. Starting with $4^4$ and stopping at a repeated residue includes every sufficiently late residue. These necessary tests give exactly the following survivors, allowing the relaxed inclusive cap.

| $E$ | $m_0$ | $y$ | $\Delta$ | Count |
| ---: | ---: | --- | ---: | ---: |
| 4 | 6 | $(5,3)$ | 32 | 2 |
| 6 | 6 | $(5,3)$ | 32 | 8 |
| 7 | 7 | $(5,1)$ | 67 | 2 |
| 7 | 7 | $(5,6)$ | 67 | 2 |
| 7 | 7 | $(6,1)$ | 67 | 2 |

The last two rows need limiting budget at least $(1-7/12)^2=25/144>4/25$ by (2). The $(5,1)$ row has $e_2=0$, so $H_2y=6T$ requires both entries at $T$ after normalization. It cannot occur for the symmetric cap. It needs limiting budget at least $(1-7/10)^2>0$ with the endpoint. In that range a cheaper or equal first numerator is already available from the two's-complement $E=7$ construction.

For the first two rows $x=(9,-1)$ and the low outputs of any second word have mean $(3w_1-5w_2)/32$ across coordinates and half-difference $\pm w_2/T$. To compete with the $E=4$ construction the mean must eventually be 3. Indeed $|3w_1-5w_2|=O(1)$ for a bounded prediction, so $|w_2|/T\le3/5+o(1)$ and the half-difference alone costs at least $4/25-o(1)$ in mean second loss. A different mean would add at least $1/32^2$. When the mean is 3, the maximal $|w_2|$ is obtained by taking the smallest allowed $w_1$ satisfying $3w_1-5w_2=96$. This is $w_1=-T+s_0$ even with the inclusive cap. The positive end gives smaller magnitude. Hence the exact least second numerator at $E\le6$ is $Q_4$ whenever the bounded case is relevant. The high residual can only add cost.

### Determinants tending to infinity with $E\le7$

Here $|D_i|\le1$ eventually, and the required transverse prediction exceeds 1 by a fixed margin since $C<1/4$. Flip coordinates so $D=(1,1)$. The two entries of $w/T$ are then bounded below by a positive constant. We have $m_0\ge6$, and $J=0$ forces $m_0=6$. The same finite loop in the checker gives the following possibilities for $J=0$ at $m_0=6$, up to simultaneous negation of the four error vectors.

| $a$ | $f$ | High errors |
| --- | --- | --- |
| $(1,-1)$ | $-a$ | $l=-c$, $\|c\|^2\le1$ |
| $(k,k-3)$, $k=1,2$ | 0 | $l=0$, $|c_i|\le1$ |

In both cases $C_0=0$ and $t c_i=s e_i$. Thus
$$
 H_i=\frac{T V_i+e_i}{t}D+
 (U_i-V_i s/t)\big(P-(b_0)_1 D/t\big). \tag{3}
$$
In the first row of the table, $(b_0)_1/t=-1/2$ and the last multipliers are 5 and 9. At least one high row has $e_i=0$, giving nonintegral half entries in (3).

In the second row of the table put $\sigma=t/6$, so $a=\sigma(k,k-3)$, $f=0$. The second physical row is
$$
 H_2=\sigma T D+10P+(10k-\sigma c_2)D/3 .
$$
If $\sigma=1$ both entries of $P$ are negative by the cap, which precludes the required positive first coordinate of $Mw/T$. Thus $\sigma=-1$. The cap now gives $P\ge0$ coordinatewise. Integrality first gives $c_2=-1$ for $k=1$, $c_2=1$ for $k=2$. Substituting in
$$
 H_1=-T D/2+11P/2+(11k+2c_1)D/6
$$
forces $c_1=c_2$ and both entries of $P$ odd for $k=1$ or even for $k=2$. In particular $E=7$. These facts also show that $P$ stays bounded since both coordinates of $w/T$ are bounded below and $Pw/T$ stays bounded.

Order $P=(u,v)$ with $u<v$, which is possible by independence of $P,D$. Put $r=v-u$. The second column of the first book is $(-2T/r,2T/r)$ and $x_2=(T-k-3u)/r$. Thus $r$ divides $2T$, and $r\ge2$ with $r\ge4$ for the symmetric format.

For two's complement a budget tending to zero requires $w/T\to(1,1)$ and $u+v=2$, giving $(u,v)=(0,2)$ and $k=2$. For this pair the first book contains the second column $(-T,T)$. Whatever signs restore two's complement, the first coordinate cannot take both $-T$ and $T$. The exact low word $(T,T)$ therefore costs at least one unit of squared error after the necessary change. The high residual at $y$ is $(-2,-2)$. No different high word reduces its squared norm of 8. Indeed $H^{-1}=O(1)$ by the two rows above, with determinant of order $T$ for a fixed distinct pair. A competing word differs from $y$ by a bounded integer vector, which must sum to zero since $H_2/T\to-D$. Differences along $(1,-1)$ change the high prediction numerator by multiples of $(-11,-20)$. This proves the switch at 9, or 8 when both endpoints are allowed.

For the symmetric format, $u=0$ would require $k=2$ and $r\mid T-2$ with $4\mid r$, impossible. Hence $u\ge1,v\ge5$. For $w_1/T\le1$, projecting the low error onto the line perpendicular to $(v,v+1)$ gives
$$
 D_2\ge\frac{(u+v-2)^2}{2(v^2+(v+1)^2)} .
$$
Indeed the determinant of the second column with the target minus the first column times $w_1/T$ has absolute value at least $u+v-2$. The unique minimum is $8/61$ at $(u,v)=(1,5)$. The bound increases with $u$ for fixed $v$ and with $v\ge5$ at $u=1$. Every other pair has a fixed gap. For this pair the high residual at $y$ is $(2,2)$, and the same difference argument now gives multiples of $(-22,-40)$. The high squared minimum is 8. The best low word uses $w_1=T-1$. In the projection bound the numerator before squaring is $4+4(1-w_1/T)$, so losing one more unit of $w_1$ costs order $1/T$, whereas rounding the optimal second coordinate costs at most $61/(8T^2)$. With $w_1=T-1$ the nearest second coordinate is $j$ from the statement. This proves the switch at $Q_7$.

### The last two units of second error under the symmetric cap

To finish the odd-width table, suppose $E\le9$ and the second numerator is at most 1. Write $Mw-2Tz=(p,q)^\top$. Then $Dw=2T+q-p\ge2T-1$. Unbounded determinants would give $|D_i|\le1$ since $m_0\le9$, contradicting the bound $2(T-1)$. In the bounded case $w'=y$, and $H_2 y\ge6T-1$ forces $\|y\|_1\ge7$ under the symmetric cap. Hence $m_0\ge8$ by (2).

Solving for $h w$ gives
$$
 h w=\Delta\frac{2T(t-(b_0)_1)+tp-(b_0)_1(q-p)}{Tt+C_0}.
$$
This convergent integer must eventually equal its limit. Therefore
$$
 t\big(tp-(b_0)_1(q-p)\big)=2(t-(b_0)_1)C_0.
$$
For the four low errors of squared sum at most 9 with $m_0\ge8$ and $p^2+q^2\le1$, the only solutions are $a=\pm(2,-2)$, $f=0$, $p=q=0$. This short integer loop is also in the checker. At most one unit of first error remains for the high draws. Since $\|e\|^2\le1$, we get $c=0$. Put $p_0=x+y/2$. From $M p_0=Tg$ and $My=b_0$ one obtains $w=3p_0\pm(T/4)y$. Integrality forces $y$ even, so $y=(4,4)$. Now $e$ is divisible by four and vanishes.

Both entries of $H_2/T$ are strictly between $1/2$ and 1 since their sum is $3/2$. The strict cap on $w$ forces both entries of $p_0$ nonzero with the same sign, and $H_2p_0=10T$ makes them positive. Write $p_0=(p_*+r,p_*)$, $r>0$, after a permutation. The two rows of $M$ sum individually to $1,-1$ in some order. Their values on $p_0$ give $r\mid2T$ and $r\mid T\pm p_*$. Since $r$ is fixed it is a power of two dividing $T$ eventually, so $p_*=a_* r$ with $a_*\ge1$ integral. This would require
$$
 10/r=3a_*/2+(H_2)_1/T,\qquad 1/2<(H_2)_1/T<1 .
$$
Only $r=1,2,4$ could fit, and none gives a value in the open interval. This excludes $E=8,9$ below the switch at 2.

## Converse for wider amplitude ranges

At zero second loss, $E=0$ is impossible by the [real cutoff](positive-vectors.md#the-budget-law). Consider $1<\alpha<2$ and a proposed $E\le3$. Then $2\le m_0\le5$. If $\Delta$ is bounded we have $w'=y$, hence $e=0$. Nonzero $c$ would already cost 5 since $l=2c$. The integer limit for $hw$ above, now with $p=q=0$, implies $C_0=0$ or $(b_0)_1=t$. The latter would mean $b_0=(t,2t)$, requiring $E\ge t^2\ge4$. Thus $a,f$ are collinear. Squared sum 3 is impossible for collinear two-coordinate integer vectors since one would have two unit entries and the other just one.

At squared sum 1 we have $m_0\le2$, so $\|y\|_\infty\le1$ by (2), violating the required one-norm. At squared sum 2 and $m_0\le2$ the same argument applies. For $m_0=3$ we have $b_0$ supported on a single coordinate of magnitude 3, and $\|y\|_\infty\le2$. Both entries of $y$ would need to be 2 by (2), violating divisibility of $My$. This leaves $m_0=4$, $a=\pm(1,-1)$ and $f=0$.

Again put $p_0=x+y/2$. We have $w=3p_0\pm(T/2)y$, so $y$ is even and (2) forces $y=(2,2)$. The rows of $M$ sum to $1,-1$ in some order. As before write $p_0=(p_*+r,p_*)$ with $r>0$, $r$ a power of two and $p_*=a_*r$ with $a_*$ integral, now possibly nonpositive. The two entries of $H_2/T$ sum to 3, and the first is $10/r-3a_*$. At least one entry has magnitude at least $7/4$. Indeed smaller magnitudes would place the first in $(5/4,7/4)$, excluded at $r=1,2,4,8$ by substitution and at $r\ge16$ by $10/r\le5/8$. The endpoint requires the exact limiting high entries since $c=e=0$.

If $|\Delta|\to\infty$, $|D_i|\le\alpha m_0/6+o(1)$ forces $m_0\ge4$ and a nonzero coordinate $\pm1$. We need $J=0$. When the high errors vanish this forces $C_0=0$ and the only possibility at $m_0\ge4$ is the preceding $a=\pm(1,-1), f=0$. With any high error the low errors cost at most 2, again requiring that same pair. In either case $J=0$ gives $l=0$, and (3) gives
$$
 H_1=(3T-2c_1)D/t+(11/2)(P+D/2).
$$
A coordinate $D_i=\pm1$ makes this nonintegral for $t=\pm4$.

At $\alpha=2$ with the symmetric cap we must rule out $E=1$ at zero second loss. Now $m_0=2$, $f=0$, $a$ a signed coordinate vector. Unbounded determinants are impossible by the bound on $D$. From $H_2y=6T$ and (2), $y=(2,2)$. The row sums of $M$ are zero and $\pm1$ in some order. We still have $Mp_0=Tg$ and $H_2p_0=10T$. Solving gives $w=\lambda p_0\pm T y$ with $\lambda\in\{2,4\}$. The strict cap forces both entries of $p_0$ positive since both entries of $H_2$ are positive. The same divisibility argument gives
$$
 10/r=3a_*+(H_2)_1/T,\qquad a_*\ge1,\quad 1<(H_2)_1/T<2 .
$$
Only $r=1,2$ could fit, and neither works. Positive second numerator is at least 1 by the simultaneous nearest choices, proving the even-width switch and completing the zero-budget amplitude table.

## Why these splits are optimal

For fixed width, $A=K/R=\sqrt{\alpha K}$ is the inclusive real cap and $2^{2b}D_1\ge\alpha^2 E$. On $B\le C-\delta$, every competing sequence must have $D_1\to0$, $A\to\infty$ and $E\ge1$. Bounded $A$ is excluded by compactness and the real cutoff. A larger $\alpha$ than the proposed split is at least 4 for odd $b$ and 8 for even $b$, already too costly.

A smaller $\alpha$ is at most $1/4$ for odd $b$ and $1/2$ for even $b$. The [uniform real lower bound](positive-uniform.md#statement) gives
$$
 2^{2b}D_1\ge(1-o(1))\frac{18}{5\alpha^2}(1-\sqrt B)^2 .
$$
For odd $b$ this exceeds 10 even at $B=C$. For even $b$ it exceeds 4 there, and exceeds 8 whenever $B\to0$. The latter includes the only range in which the proposed even split costs 8. This proves optimality uniformly on the indicated interval.

## The mixed transition with a finite register

Allow **any** split again. The balanced pure constructions give $O(K^{-2})$ throughout. We derive the lower bounds when $B\le C$. The next observation exploits a fixed rational relation between the rows of the first targets.

Let $P^*$ be the $4\times2$ stack of first targets at any designated table, $U_*$ the stack of the two actual integer matrices, and $V_*$ the actual integer first book. If $\sqrt{D_1}$ is smaller than a sufficiently small constant times $1/K$, then
$$
 U_*V_*/T=P^*+O(\sqrt{D_1}) .
$$
Select one invertible two-by-two target block, indicated by a subscript $r$. Both blocks work in a mixed table, and the high block works in a pure table. The inverse $V_*^{-1}=(U_r V_*)^{-1}U_r$ has norm $O(K/T)$. With the fixed rational matrix $L=P^*(P_r^*)^{-1}$ this gives
$$
 U_*-L U_r=O(K\sqrt{D_1}).
$$
Every coordinate on the left has bounded denominator, independent of the split. Hence $U_*=L U_r$ exactly once the constant is small enough. There are only finitely many tables. All designated second predictions therefore factor through their exact first target tables using common transformed second words $(P_r^*)^{-1}U_r w_j/T$.

In a pure table this forces both rows of the low matrix to coincide, so the designated second loss is at least 1. This contradicts $B\le C$ and the $O(D_1)$ probability of mistakes. In a mixed table the deterministic nearest second loss is at least $C$ by the real mixed minimum. It is strictly above $C$ since the loss is an integer divided by $4T^2$ and $C=1565/(4\cdot1813)$ has an odd denominator factor. In fact the gap is at least $1/(7252T^2)$.

Deterministic decisions must use the designated cells once $D_1$ is sufficiently small. This proves their $\Omega(K^{-2})$ lower bound. For stochastic decisions the same nearest comparison gives
$$
 B\ge(1-O(D_1))\big(C+1/(7252T^2)\big).
$$
Since $T\le K^2$, this proves $D_1\gtrsim C-B+K^{-4}$ whenever $D_1$ is smaller than the specified constant times $K^{-2}$, giving the claimed minimum of the two bounds.

### A joint random switch

Use the [optimal mixed table and words](positive-vectors.md#four-draws-and-an-extra-word)
$$
 P_A=\begin{pmatrix}1&11\\1&20\end{pmatrix},\qquad
 P_B=\begin{pmatrix}4&2\\7&2\end{pmatrix},\qquad
 u=(1410,270)^\top/1813,\quad v=(2510,1445)^\top/5439 .
$$
Use $u$ for $L_1,H_1$ and $v$ for $L_2,H_2$. Take $m=5$, $d=b-6$, and $k_0=R\bmod5439$. Store integer matrices $(R+k_0)P_i$, first columns $(R-k_0)e_j$ and second columns $(R-k_0)u,(R-k_0)v$. These fit both formats for large $R$ since $k_0$ is bounded and $K=32R$. The factor on every product is $1-k_0^2/T$. Thus $D_1=O(T^{-2})$. The second loss is $C+O(T^{-2})$ because the first derivative in a common scaling of the optimal second words vanishes by their normal equations.

On $L_1$ only, switch with probability $p$ from the first column in row $A$ and second word $u$ to the second column in row $B$ and word $v$. At scale 1 this saves
$$
 \|P_Au-2z\|^2-\|P_Bv-2z\|^2=109400/3286969>0
$$
in conditional second loss. The saving stays bounded away from zero as $T\to\infty$. For $C-B\le K^{-2}$ take $p$ equal to four times the needed mean saving divided by the current conditional saving. This is $O(C-B+K^{-4})$ and eventually at most 1. The extra first cost is $O(p)$, giving the matching upper bound. For larger gaps use the pure code. This step uses the allowed stochastic kernel and the same three index bits.

With at most $s_b$ fair bits all conditional probabilities are multiples of $2^{-s_b}$. Round $p$ upward to that grid. The extra first cost is $O(2^{-s_b})$, and the second loss can only decrease. Use the pure construction whenever cheaper. Conversely, below the deterministic lower bound some draw must use a wrong first cell with positive probability. Otherwise taking nearest second words on the designated cells yields a feasible deterministic joint code. A wrong cell costs a fixed positive amount times at least $2^{-s_b}/4$. Combining this with the unrestricted lower bound gives the stated order uniformly in $s_b$.

### Exact first output

When $D_1=0$, designated cells are mandatory. For joint decisions near the cutoff the table is mixed. For each fixed second assignment attaining the real minimum, let $u_j^*$ denote its unique used optimal normalized words. They are rational by the normal equations. The exact first predictions force the achieved normalized second words to be $V_*^{-1}w_j$. At least one used $w_j-V_*u_j^*$ is nonzero since $C$ cannot be a dyadic loss. Its norm is bounded below by a constant by rationality and the finite assignment list. The corresponding normalized word error is at least a constant times $1/K$. The positive definite least-squares quadratic on the used words then adds $\Omega(K^{-2})$ to $C$. Nonminimizing assignments have a fixed gap. This argument also applies to a stochastic encoder by taking nearest second choices.

Conversely at $m=5$ use integer matrices $R P_i$, first book $R I$, and round $R u,R v$ coordinatewise. The normal equations bound the excess by $O(R^{-2})=O(K^{-2})$. For the local cutoff use the two first-target matrices as actual real words, first book $I$, and second words $3e_1,(-2,1)^\top$. They give exact first outputs and second loss 1. The local real lower bound excludes smaller budgets.

## Scope and replay

The estimates concern these four draws and one common fixed-point format. They leave open the best unequal allocation across the sixteen entries, and the optimal local split for fixed budgets strictly between $C$ and 1. They also leave the leading constant of the optimized stochastic transition at $C$ open. A natural next question is whether allowing different fixed-point scales for the two matrix words changes the endpoint orders at equal total storage.

Run in this directory and compare the [transcript](check_positive_fixed.txt) using

    OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3.11 -B check_positive_fixed.py | cmp - check_positive_fixed.txt

The [script](check_positive_fixed.py) supplies the two finite enumerations used in the proof. It also checks integer constructions for $d=5,\ldots,40$ and the mixed switch by exact arithmetic. The general statements use the arguments above.
