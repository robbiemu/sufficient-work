# Which combinations have a second predictable bit?

The [four-row parity law](chords.md) determines one bit of every four-row common positive count from signs and triple counts. The next bit of a **sum** can be forced too. The shared arithmetic is a relation on configurations of projective points. The [seven-row example](boxes.md) was the first case we found. Here is a general law, including a second example with a different tournament. A [converse at fixed precision](freedom.md) describes its scope.

## The relation

Take $q\equiv3\pmod4$ a prime power and $n=q+1$. Take distinct finite labels in any chosen order, then append the mark $\infty$. For each increasing quadruple $Q=(a,b,c,d)$ set
$$
 u_Q=\frac{(d-a)(c-b)}{(c-a)(d-b)},\qquad
 \delta_Q=\#E_{u_Q}(\mathbb F_q),\qquad E_u:\ y^2=x(x-1)(x-u)
$$
with the point at infinity included. Ratios use the limiting convention. Define $l_{ij}$ for $i$ before $j$ to be $[\chi(j-i)=-1]$, zero if $j=\infty$. Write
$$
 r=l_{ad}+l_{bc}-l_{ac}-l_{bd},\qquad
 s=l_{ab}+l_{cd}-l_{ac}-l_{bd},\qquad
 \beta=\begin{cases}-1&r,s\text{ both even},\\+1&\text{otherwise}.\end{cases}
$$
Thus $(-1)^r=\chi(u_Q)$ and $(-1)^s=\chi(1-u_Q)$. Call $Q$ critical if $r,s$ are both odd. This is independent of order, since $u\mapsto1-u,1/u$ preserve it. For $d=\infty$ it means a cyclic triangle of finite labels. For four finite labels it means a directed triangle with a fourth vertex beating or losing to all three. These statements follow by substitution, or by checking the four tournament types.

Let $Z=\sum z_Q Q$ be an integral 3-cycle on the simplex of these marks. Take the alternating boundary by deleting one position with signs $+,-,+,-$, and require the total coefficient of every ordered face to be zero. Write $\langle f\rangle=\sum_Q z_Q f_Q$. Then

$$
 \boxed{\quad z_Q\text{ even for every noncritical }Q\quad\Longrightarrow\quad
 \langle\beta\delta\rangle\equiv 2n\langle rs-2r\rangle\pmod{64}.\quad} \tag{1}
$$

The cycle can have repeated and negative terms. No simultaneous isogeny, size of a fiber or degree hypothesis enters.

### Use as a binary test

Pick any family of critical finite quartets in which every **transitive** triple occurs evenly. Add the face $(T,\infty)$ for every cyclic triple $T$ occurring oddly. This gives a cycle modulo two, since the boundary of a boundary vanishes. Cone it to any mark, lift the coned chain with integer coefficients and take its integral boundary. This produces an admissible $Z$ with the prescribed odd coefficients.

For fixed signs, triple counts determine every $\delta_{T,\infty}$ and the parity law gives all $N(Q)$ modulo two. Each finite $\delta_Q$ is a signed $16N(Q)$ plus terms determined by signs, triples and $n$, by the [character sums](../joint-search/arithmetic.md#the-parameters-of-the-curves). Thus in (1) all even coefficients can be evaluated from those data. The odd finite terms determine one binary sum of the next bits of $N(Q)$. Knowing the triples modulo eight suffices, since their counts enter the Walsh expansions with multiplier eight. The formula works with any integral lift as above.

## Proof

### One common arithmetic matrix

Work over the ordered configuration space of the finite labels over $\mathbb Z[1/2]$. Use the Legendre torsion of order 64 at all $u_Q$ and the square roots of the positive-order finite differences $j-i$. These give finite étale covers. As in the [comparison argument](boxes.md#work-with-a-common-frobenius), normality lets us lift the finite-field Frobenius to the generic fiber over $\mathbb Q$. Fix a tangential basepoint
$$
             a_i=t^{k+1-i}\quad(1\le i\le k),\qquad t\to0^+ .
$$
Here the series define a point over $\mathbb Q((t))$ in the open space. Take the lift of the constant-field automorphism fixing the compatible positive fractional powers of $t$ and acting on coefficients of Puiseux series. It fixes the chosen square roots of all the differences, each a monomial times a unit of constant term one.

Every $u_Q$ lies in the real interval $(0,1)$ and **tends to one**. Indeed $1-u_Q=(b-a)(d-c)/((c-a)(d-b))$ is a positive power of $t$ times a unit of constant term one, also when $d=\infty$. Substituting this series for $v=1-u$ sends every positive fractional power of $v$ to a fractional monomial times a rational unit of leading coefficient one. This intertwines the coefficient actions. Therefore the arithmetic matrix is the same in every factor, using the real interval to identify the bases.

Use the homology basis of [the two Legendre loops](boxes.md#work-with-a-common-frobenius), with the vanishing cycle at one second. In this basis the arithmetic matrix is
$$
              D=\begin{pmatrix}1&0\\8t_0&q\end{pmatrix}
              \pmod {64},\qquad t_0\equiv n/4\pmod2.
$$
Here is a check extending the cusp argument in the [supplied note](verification.md). The node at one has slopes $\pm1$, hence split multiplicative reduction. By [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf#page=5) the Tate parameter is $v^2(1+O(v))/256$ from its $j$-expansion. Take the positive real $64$th root first, $\zeta_{64}$ second. The root is $v^{1/32}2^{-1/8}$ times a rational unit with leading term one. Its multiplier is an eighth root of unity, whose fourth power is the sign on $\sqrt2=\zeta_8+\zeta_8^{-1}$, namely $(-1)^{n/4}$. The sign follows from the cyclotomic exponent $q$ modulo eight. This gives the displayed matrix in the Tate basis. In both bases complex conjugation is $\operatorname{diag}(1,-1)$, by the real and imaginary lifted intervals. Hence a basis change has off-diagonals divisible by 32 and odd diagonal entries. These off-diagonals commute with the diagonal part modulo 64 and do not affect the added lower entry. The change can multiply $t_0$ by an odd unit. All coordinates use one and the same comparison on the $v$-line.

Dividing the original lift by this coefficient action gives a geometric element. Represent its action on the finite joint cover by a single complex loop. A loop representative exists by comparison, with the tangential base transported along the positive ray. Use $l_{ij}$ temporarily for the **integer** winding numbers of the differences along this loop. Their parities agree with the stated bits. The two windings on the parameter line are exactly $r,s$ from the formula above. Write $P_Q$ for the geometric matrix, so that
$$
                    \delta_Q\equiv \det(I-P_QD)\pmod {64}
$$
by the determinant-degree formula.

### The five-term identity before taking traces

Collect the projected word, modulo triple commutators of the free group, as $M^rN^sC^h$ for
$$
 M=\begin{pmatrix}1&2\\0&1\end{pmatrix},\quad
 N=\begin{pmatrix}1&0\\-2&1\end{pmatrix},\quad
 C=[M,N]=\begin{pmatrix}13&8\\8&5\end{pmatrix}.
$$
Put $L=rs+2h$. Under multiplication its error of additivity is $rs'-sr'$. The important point is an **integral** identity
$$
               \langle L\rangle=0,\qquad
               \langle rs'-sr'\rangle=0. \tag{2}
$$
For the second identity take arbitrary two lists of edge windings. For five increasing indices the alternating sum of $r\wedge s$ is zero by expanding the two linear forms. Indeed it is a coboundary on ordered triples. With $x=l_{ab},y=l_{ac},z=l_{bc}$ use the alternating form $x\wedge y-x\wedge z+y\wedge z$ and note that its coboundary is $-r\wedge s$ with this convention. This suffices on every cycle.

For the first identity it suffices to test the boundary of an increasing five-tuple, since coning fills every cycle in a simplex. The alternating sum of $L$ is now additive on loops. Normalize the first, fourth and fifth points to $0,1,\infty$ respectively. The others become $0<c<d<1$ at the basepoint and the parameter maps throughout the loop are the five deletion maps. A convenient list is
$$
       u_1=c,\quad u_2=d,\quad u_3=c/d,\quad
       u_4=(1-d)/(1-c),\quad u_5=u_3u_4 .
$$
In deletion order the parameters are $u_4,1-u_2,1-u_1,1-u_3,1-u_5$. Replacing $u$ by $1-u$ interchanges the two based meridians and negates $L$. The following loops in the normalized space all have $L=0$ in each parameter. Approach each degeneration inside the real chamber, take a small positive circle and retrace. Zero denotes a trivial projection.

| Degeneration | $u_1$ | $u_2$ | $u_3$ | $u_4$ | $u_5$ |
|---|---|---|---|---|---|
| $c=0$ | $M$ | 0 | $M$ | 0 | $M$ |
| $d=1$ | 0 | $N$ | 0 | $M$ | $M$ |
| $c=d$ | 0 | 0 | $N$ | $N$ | $N$ |
| $c,d\to0$, fixed ratio | $M$ | $M$ | 0 | $N$ | 0 |
| $c,d\to1$, fixed complementary ratio | $N$ | $N$ | $N$ | 0 | 0 |

This is the loop calculation of the supplied note. These classes span integral first homology. The complement removes five complex lines in the affine plane, whose meridians generate by filling disks transverse to the lines. Windings in $c,1-d,d-c,d,1-c$ of the five loops have determinant one. Thus the additive sum vanishes integrally. The argument uses the based words on the parameter lines before evaluating any torsion matrices.

### The extra bit

Put $\Delta(A)=\det(I-A)$ and $J=\operatorname{diag}(1,-1)$. We may replace $P$ by its collected word in computing $\Delta(PD)$ modulo 32, and modulo 64 in critical coordinates. Indeed all triple commutators lie in the normal closure of $[C,M],[C,N]$. By the [two commutator calculations](boxes.md#the-word-calculation), the error on the left is $I+16B$ where $B$ modulo two is in the span of $I+E_{12},I+E_{21}$, with $E_{ij}$ the matrix units. Its determinant is one, so $16\operatorname{tr}B$ vanishes modulo 64. For the collected product times $D$ write $I+2A$. Modulo two the trace of $A$ is one and its two off-diagonals are $r,s$ modulo two. The remaining trace change $32\operatorname{tr}(BA)$ vanishes modulo 64 when both are odd. The determinant is unchanged.

For the collected word expand $C^h$ using $(C-I)^2\equiv16I$ and $(C-I)^3\equiv0$ modulo 64. This gives
$$
 \Delta(PJ)\equiv4rs-8h+16h(3rs-r-s)\pmod{64}.
$$
When $r,s$ are odd, $3rs-r-s\equiv1\bmod4$, giving exactly $4L$ modulo 64. In every case $\beta\Delta(PJ)\equiv4L\bmod32$ by splitting off the case of both windings even. Also
$$
 \Delta(PD)-\Delta(PJ)=n(1-P_{22})-8t_0P_{12}
                 \equiv -4nh-16t_0r\pmod{64},
$$
since $P_{22}\equiv1+4h\bmod16$ and $P_{12}\equiv2r\bmod8$. The correction is divisible by 16. Thus after multiplication by $z_Q$ we may drop $\beta$ on this correction even at noncritical coordinates. Using (2),
$$
             \langle\beta\delta\rangle
                \equiv 2n\langle rs\rangle-16t_0\langle r\rangle
                      \pmod{64}.
$$

### Why only the edge signs remain

For any integer list of windings, $\langle rs\rangle$ is even. Indeed modulo two this quadratic expression is linear by (2), and its diagonal terms are $\langle l_{ac}+l_{bd}\rangle$, zero by evaluating the coboundary of $(a,b,c)\mapsto l_{ac}$. For our $Z$ this implies $\langle r\rangle$ even since $s$ is odd at every odd coefficient. Consequently $16t_0$ can be replaced by $4n$ in the displayed sum.

Finally change the winding list by twice any integer list, with associated forms $r',s'$. The change in $2n\langle rs-2r\rangle$ is
$$
                 8n\langle r'(s-1)+r's'\rangle
$$
by (2). This is divisible by 64 since $4\mid n$, the first term has even weighted coefficients and the second sum is even as just shown. Substituting the zero-one sign bits proves (1).

## A different seven-row constraint

Suppose the seven rows have the same tournament as the residues modulo seven. Index them by $i\in\mathbb Z/7$, with out-neighbors $i+1,i+2,i+4$. Let $T_i^+=(i+1,i+2,i+4)$ and $T_i^-=(i-1,i-4,i-2)$, both in cyclic order. Put $Q_i^\pm=(i,T_i^\pm)$. Then
$$
 \boxed{\ \sum_{i,\pm} N(Q_i^\pm)\equiv
   \sum_{T\ \mathrm{transitive}}N(T)+\sum_i N(T_i^+)+\frac{n}{4}
       \pmod4 .\ } \tag{3}
$$
The arithmetic is in the field of the actual labels. Only their tournament uses the indexing modulo seven.

Use the oriented chain
$$
 Z=\sum_{i,e=\pm1}e\big((i,T_i^e)-(\infty,T_i^e)\big).
$$
Every transitive triple occurs once under its source and once above its sink, with opposite boundary signs. The cyclic faces cancel by construction. This suffices since any remaining boundary would be supported on triples containing infinity, and taking another boundary would detect each of them on its finite edge. All terms are critical. Sorting in order $0,\dots,6,\infty$ gives
$$
       \langle 1\rangle=2,\quad\langle rs\rangle=-2,\quad
       \langle r\rangle=-6
$$
by substitution. In particular the right side of (1) is $20n\equiv4n\bmod64$.

On critical quadruples $\delta-n$ is alternating. Each of $u\mapsto1-u,1/u$ negates the character sum, and the cross-ratio action has even kernel. Hence in the original unsorted order the weighted sum of $\delta-n$ is $2n$ modulo 64. By the [source and sink formulas](boxes.md#the-elliptic-statement) it equals
$$
             \sum_{i,e}\big(-W(Q_i^e)+e W(T_i^e)\big).
$$
Expanding in positive counts gives $16(-\sum N(Q_i^e)+\sum_{T\ \mathrm{transitive}}N(T)+\sum_i N(T_i^+))-42n$. Dividing the resulting congruence by 16 gives (3).

For the actual labels $(0,1,10,2,23,18,34)$ in $\mathbb F_{43}$, the [replay](parity.py) finds that the sum on the left of (3) is 50. On the right the sums are 117 and 38, with $n/4=11$. The difference $50-117-38-11=-116$ vanishes modulo four and fails modulo eight. The [classification](seven.md) shows precisely when such a constraint can first occur.
