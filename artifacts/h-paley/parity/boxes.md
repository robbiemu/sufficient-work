# A second bit shared across seven rows

The parity of one four-row intersection can be predicted from the tournament and triple counts. Its value modulo four can vary even when all those data agree. There is nevertheless a second bit for certain **sums** of four-row intersections. This note develops that statement using the Legendre monodromy method of the [supplied parity note](verification.md). Neither the pruning conjecture nor identification is assumed.

## A test on a panel

Use the [restored Paley convention](chords.md) over any finite field of order $q\equiv3\bmod4$. Choose three disjoint ordered pairs $B=(b_0,b_1)$, $C=(c_0,c_1)$, $D=(d_0,d_1)$ with every edge directed
$$
                     B\longrightarrow C\longrightarrow D\longrightarrow B.
$$
Let $a$ be another label. Write $\nabla f=\sum_{i,j,k=0}^1(-1)^{i+j+k}f(b_i,c_j,d_k)$ and use $N$ for common positive counts, including the border. Then
$$
 \boxed{\quad
  \nabla N(a,b,c,d)\equiv
  \begin{cases}
       \nabla N(b,c,d) & a\text{ beats all six},\\
       0 & a\text{ loses to all six}
  \end{cases}
       \pmod4 .\quad} \tag{1}
$$
For two such sources, subtraction gives a fourfold alternating difference divisible by four on eight rows. The same holds for two sinks. The pairs need no prescribed internal orientation.

## The elliptic statement

Over a finite field of order $q\equiv3\bmod4$, take four pairs $A,B,C,D$ of projective points. Points from different pairs must be different. For a choice of one point from each pair put
$$
   u=\frac{(a-d)(b-c)}{(a-c)(b-d)},\qquad
   E_u:\ y^2=x(x-1)(x-u),\qquad
   \delta(u)=\#E_u(\mathbb F_q).
$$
Use the usual limiting value for a projective infinity. Let $\mathscr D$ be the fourfold alternating sum over the 16 choices. We claim
$$
 \chi(u)=\chi(1-u)=-1\text{ on all 16 choices}
        \quad\Longrightarrow\quad
                    \mathscr D\delta(u)\equiv0\pmod {64}. \tag{2}
$$

Here is how (2) gives (1). Use $A=(\infty,a)$. Write $n=q+1$, $W(b,c,d)$ for the sum of the three restored signs multiplied column by column, and $W(a,b,c,d)$ similarly. For the infinity choice one has
$$
       \delta(u)=n+4-W(b,c,d).
$$
Indeed $v=1/u=(d-b)/(c-b)$ is the normalized parameter of a cyclic triple, so both $v,1-v$ are nonsquares. The three diagonal corrections and the border give $W=4+\delta(v)-n$. Inversion negates the ordinary character sum since $\chi(v)=-1$.

For finite $a$ put $e=\chi(b-a)=\chi(c-a)=\chi(d-a)$. Translate $a$ to zero and divide by $b-a$. The new $c',d'$ have character signs $X=Y=1,\ U=\chi(1-c')=-e,\ V=\chi(1-d')=e,\ T=\chi(d'-c')=e$. The inverse parameter $v=c'(1-d')/[d'(1-c')]$ again has both signs negative. In the normalized quartic the ordinary sum including infinity is $-YU(\delta(v)-n)=e(\delta(v)-n)$ and the diagonal correction is $4$. Scaling back leaves the ordinary sum unchanged and multiplies the correction by $e$. Thus
$$
       \delta(u)=n+4-e W(a,b,c,d).
$$
The correction formulas follow by inversion about the first root as in [the four-row calculation](../joint-search/arithmetic.md#the-parameters-of-the-curves). Now (2) gives $\nabla(W(a,b,c,d)-e W(b,c,d))\equiv0\bmod64$. Indicator expansion gives $8N(b,c,d)=n+W(b,c,d)$ and $16N(a,b,c,d)=n+\sum W_{\rm triple}+W(a,b,c,d)$. The three triples containing $a$ vanish in the alternating sum. Dividing the remaining congruence by 16 gives (1).

## Work with a common Frobenius

Let $X$ be the open part of $(\mathbb P^1)^8$ over $\mathbb Z[1/2]$ forbidding collisions between different pairs. Within a pair the two points may coincide. The 16 parameters take values off $0,1,\infty$. Mark the torsion $E_u[64]$ and the two square roots of $u$ and $1-u$ in each coordinate. These give finite étale covers. Use a rational basepoint with the four pairs collapsed at $0,1,2,3$ respectively. All 16 fibers there have identical bases.

By [normality](https://stacks.math.columbia.edu/tag/0BQM), the map $\pi_1(X_{\mathbb Q})\to\pi_1(X)$ is onto, since the map from the generic point factors through it. Lift the arithmetic Frobenius at the chosen finite-field tuple to $\sigma$ in the former group. There is a basepoint-preserving morphism $f$ replacing each pair by two copies of its first member. The actions of $f_*\sigma$ are identical in every coordinate, with common matrix $F$ equal to that of the first coordinate of $\sigma$. This follows by composing the 16 parameter maps with $f$.

The quotient $\sigma(f_*\sigma)^{-1}$ is [geometric](https://stacks.math.columbia.edu/tag/0BTX). Its image in our finite cover can be represented by one complex loop, by [comparison and Riemann existence](https://www.jmilne.org/math/CourseNotes/LEC.pdf#page=27). We may use the dense affine chart where all eight labels are finite, again by normality. If the projected geometric words act by $P$, the matrices of interest are $P F$. Each of the two square-root characters is constant at the finite-field tuple, so every projected word has even winding at zero and at one. This comparison needs no explicit arithmetic lift at a cusp.

As in the [Legendre family](https://www.math.columbia.edu/~chaoli/docs/PureMotives.html), a basis from the lifts of $[0,u]$ and $[u,1]$ at the real basepoint $0<u<1$ gives the two meridians
$$
        M=\begin{pmatrix}1&2\\0&1\end{pmatrix},\qquad
        N=\begin{pmatrix}1&0\\-2&1\end{pmatrix}.
$$
The lifts meet once with orientation chosen for these signs. Near either collision set $(z,v)=(x,u)$ or $(x-1,u-1)$ and divide $y$ by a local square root of the nonvanishing linear factor to get $Y$. Then $(z-v/2-Y)(z-v/2+Y)=v^2/4$, giving two twists about the vanishing cycle. The action on homology gives the action on torsion by division in the complex torus.

We use $\det F=q$, $F\equiv I\bmod2$ and $\delta=\det(I-F)$ modulo 64 from [the determinant-degree formula](https://jmilne.org/math/Books/EC2.pdf#page=76), since $1-\mathrm{Frob}$ is separable. For a parameter with both signs negative, $\delta\equiv4\bmod8$ by the cyclic triple formula. Thus $F=I+2A$ where $\operatorname{tr} A=1$ and $\det A=1$ over $\mathbb F_2$. In particular both off-diagonals of $A$ are odd and $\operatorname{tr}F=0\bmod4$.

## The word calculation

For a word in the two meridians collect it modulo triple commutators in the form
$$
   M^rN^s C_0^h,\qquad C_0=[M,N]=\begin{pmatrix}13&8\\8&5\end{pmatrix}.
$$
Here $[L,R]=LRL^{-1}R^{-1}$. Work with the free word before matrix reduction. Its winding numbers are $r,s$ and the multiplication rule for the third coordinate is $h+h'-sr'$. In particular $L=rs+2h$ adds with error $rs'-sr'$.

Triple commutators are invisible to the needed trace when $r,s$ are even. Indeed
$$
 [C_0,M]\equiv I+16\begin{pmatrix}1&1\\0&1\end{pmatrix},\qquad
 [C_0,N]\equiv I+16\begin{pmatrix}1&0\\1&1\end{pmatrix}\pmod{32}.
$$
Their normal closure contains every triple commutator since making $C_0$ central makes the group of class at most two. Conjugation by a word does not change either residue, since all words are identity modulo two. Every element of the closure is $I+16B$ with $B\bmod2$ in the span of these two matrices. Its determinant is one, so $16\operatorname{tr} B=0\bmod64$. Also $\operatorname{tr}(BA)=0\bmod2$ by the properties of $A$. Since the collected word is identity modulo four, multiplying it by such a factor leaves $\operatorname{tr}(P F)$ unchanged modulo 64.

Put $\alpha=12F_{11}+4F_{22}+8(F_{12}+F_{21})\equiv8\bmod16$. Direct multiplication, using $(C_0-I)^2\equiv16I$ and $(C_0-I)^3\equiv0\bmod64$, gives
$$
 \operatorname{tr}(PF)-\operatorname{tr} F
 \equiv 2rF_{21}-2sF_{12}-4rsF_{11}+\alpha h \pmod {64}.       \tag{3}
$$
Indeed the quadratic term in $h$ vanishes since the trace of $M^rN^sF$ is divisible by four. Terms in $rh,sh$ have coefficients $8(2F_{11}+F_{21})$ and $-8(2F_{22}+3F_{12})$, both divisible by 32. The $rsh$ term vanishes since $rs$ is divisible by four and both off-diagonals of $F$ are even.

## Why the alternating sum cancels

For a loop in the affine chart let $l_{ab}$ denote the winding number of $a-b$, with the appropriate choice of one mark from each pair. Then
$$
 r=l_{ad}+l_{bc}-l_{ac}-l_{bd},\qquad
 s=l_{ab}+l_{cd}-l_{ac}-l_{bd}.
$$
In particular $\mathscr D r=\mathscr D s=0$. In $\mathscr D(rs'-sr')$ only products on disjoint pairs of indices can survive, and these cancel because the only disjoint products are from $ac,bd$ in the common part of the two expressions. Thus $\mathscr D L$ is a homomorphism on loops.

The abelianization is generated by small meridians about the cross-pair collisions. One way to see this is to fill a loop by a disk in affine space, transverse to the collision hyperplanes and missing their pairwise intersections. Puncturing the disk at the crossing points expresses the class in terms of the meridians. For a meridian at $a_i=b_j$, move only the two involved labels, keeping the other two pairs collapsed. A choice not containing both labels projects to a null loop. All choices containing them give the same based word, with alternating sum zero. The other hyperplanes work identically. We have proved the exact integer identity
$$
                     2\mathscr D h=-\mathscr D(rs).
$$

Write $\partial_{ac} l_{ac}=l_{a_0c_0}-l_{a_1c_0}-l_{a_0c_1}+l_{a_1c_1}$ and similarly for $bd$. Expanding the product gives
$$
               \mathscr D(rs)=2(\partial_{ac}l_{ac})(\partial_{bd}l_{bd}).
$$
Both factors in parentheses are even since $r$ is even in every coordinate and $\partial_{ac}r=-\partial_{ac}l_{ac}$, with the analogous formula at $bd$. Thus $\mathscr D(rs)$ is divisible by eight. Taking the alternating sum in (3) leaves
$$
        (-4F_{11}-\alpha/2)\,\mathscr D(rs)\equiv0\bmod64
$$
since the first factor is divisible by eight. All determinants are $q$, so the point-count difference vanishes too. This proves (2).

## Limits of the modulus

At 47 take the ordered pairs $(\infty,11),(0,6),(1,18),(19,35)$. The alternating differences on the three finite pairs are $-1$ for the triple intersection and $3$ for the four-row intersection with 11. The curve sum in (2) is 64. Thus neither modulus can be doubled. At 43 the four finite pairs $(3,34),(0,4),(1,14),(7,12)$ give fourfold difference 4. At 29 the pairs $(\infty,3),(0,6),(1,22),(17,21)$ meet the two nonsquare tests but give curve difference 32, outside the field hypothesis. The [direct checks](parity.py) use rational point counts for all sixteen choices.

Even the exact labeled triple intersections and tournament of one quartet do not generally give $N(B)\bmod4$. At 127 fix $0,1,2$. With fourth label 14 or 45 those data agree, with four-way intersections 5 and 7. At 79 the same occurs over $0,1,3$ with 18 or 42 and four-way intersections 6 and 4.
