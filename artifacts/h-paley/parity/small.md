# The smallest signed families in all five projections

Here $p\ge7$ is prime, $p=3\bmod4$, and the five signs and all five exact moments are prescribed as in [the partition into five parts](border.md#statement). An edge means a distinct normalized pair. Suppose a nonempty subfamily has minimum degree two at all five projections.

* At most eight edges is impossible.
* Nine edges force one configuration described below. It is necessarily nonuniform and can occur at most once per prime up to reordering positions and renormalizing. It occurs at 151.
* Ten edges force all ten edges of that subfamily into one unordered projective orbit. By [the symmetry argument](symmetry.md) this is the dihedral case of ten arrangements. It occurs at 743, where the complete history has fifteen edges before pruning.

Consequently **any family in which every edge has a partner with 15 distinct invariants at all five projections has at least eleven edges**, even with no modular separation beyond distinctness. The classification combines short field arguments with a finite calculation independent of $p$.

## Two restrictions for every minimum degree

Write the five projected coordinates as
$$
           x,\quad y,\quad u=y/x,\quad v=(y-1)/(x-1),\quad w=v/u .
$$
Any two projections determine the edge by normalizing their three common marks. We may reorder projections arbitrarily by relabeling the five positions and renormalizing. Each coordinate undergoes a fixed anharmonic transformation. Common signs and equality of moments are preserved. For a nonsquare determinant, use [transport with diagonal corrections](orbits/orbit.md#transport-with-the-diagonal-retained), since both the diagonal corrections and the transport signs are fixed. All values at one projection have common character and so do their differences from 1.

Let the minimum degree be $r\ge2$. Each occupied projection uses at least $r+1$ labels. Indeed it uses at least $r$ by simplicity of every pair projection. If the $x$ part uses exactly $r$, every $y$ occurs with all $x$ and so do every $u,v$. Thus for distinct $x,x'$ in the part, the $y$ set is invariant under both
$$
 z\mapsto az,\quad z\mapsto 1+b(z-1),
 \qquad a=x'/x,\quad b=(x'-1)/(x-1).
$$
Their commutator is translation by $(a-1)(1-b)\ne0$. Over the prime field this forces all labels, impossible since 0 and 1 are forbidden.

For $r\ge3$ **at least two parts use at least $r+2$ labels**. Thus there are at least $r(r+2)$ edges, before imposing any separation. Here are the details. Suppose four parts $X,Y,U,V$ each have $n=r+1$ labels, in the displayed order. For each $x\in X$ at least $n-1$ elements of $xU$ belong to $Y$. Thus for $h\in H=X/X$, $|U\cap hU|\ge n-2$ by intersecting two such translates. Summing gives
$$
                  |H|\le1+\frac{n(n-1)}{n-2}.
$$
For $n\ge5$ by integrality this is at most $n+2<3n/2$. It follows that $H$ is a subgroup. For $h=a/b$ with $a,b\in X$, intersect $X/a$ and $X/b$ inside $H$, giving $|X\cap hX|\ge2n-|H|>n/2$. Any two such intersections meet, yielding quotient closure.

For $n=4$ the same argument works if $|H|=5$. Only $|H|=7$ remains, since $H$ lies in the odd-order squares and is inversion invariant. At seven every nonidentity difference of $U$ occurs exactly twice in multiplicative notation and $U/U=H$. In this situation $H$ is a subgroup of order seven. To see this write the group additively. Pair the six unordered pairs of $U$ by difference up to sign. If one pairing is disjoint, the four elements form a parallelogram $\{0,a,b,a+b\}$ after translation. The two diagonals must have equal differences up to sign, impossible in odd order. Thus each pairing is a two-edge path. Its center is the midpoint of its endpoints. The three centers are distinct since the paths use disjoint edges. The fourth point is an endpoint in all three paths. Translating it to zero, doubling permutes the other three with no fixed point, so they are $a,2a,4a$ with $7a=0$. This proves the assertion. But then $XU$ lies in a seven-element coset and has size eight. Indeed any two different translates $xU$ intersect in exactly two places. Inside $Y$ each must occupy exactly three labels and each misses a different one. The four extra labels outside $Y$ must then all be distinct.

This proves $X/X$ is a subgroup of order at most $n+2$ for all $n\ge4$. The same holds for $(X-1)/(X-1)$ by using $V$. The shifted coset test below rules this out.

## Shifted cosets

Suppose $n\ge4$ distinct elements satisfy $X^h=A,(X-1)^k=B$ with $n\le h,k\le n+2$ odd and $h,k\mid(p-1)/2$. Interchange the two by $X\mapsto1-X$ if needed so $h\ge k$. Divide the two monic polynomials by the monic product of the $n$ common linear factors, obtaining $P,Q$ of degrees at most two. Then
$$
                P(X)(X-1)^k-Q(X)X^h = BP(X)-AQ(X).
$$
For $h\ge7$ the coefficients of degrees $3,4,5$ of $P(X)(X-1)^k$ must vanish. Their matrix on coefficients of $P$ in increasing order has determinant up to sign $\binom{k}{3}\binom{k+1}{3}\binom{k+2}{3}/40$, nonzero since $p>k+2$. For $h=k=5$ use degrees $2,3$ on $P$ of degree at most one, with determinant of absolute value 50. Both are impossible.

A further case for the ten-edge calculation concerns $n=5,h=k=9$. The five distinct values in a common ninth-power fiber imply $9\mid p-1$ and $p\ge19$. Now $P,Q$ have degree four. In degrees $5,6,7,8$ the matrix on the lower four coefficients of $P$ has determinant $1646568=2^3 3^5 7\cdot11^2$. Using monicity, the coefficient vectors of $P,Q$ and $BP-AQ$ in increasing order must be
$$
  (1,5/2,45/14,5/2,1),\quad
  (143/14,-143/7,117/7,-13/2,1),\quad
  (-1,13/2,-117/7,143/7,-143/14).
$$
Multiply $P$ by $(X-1)^9$ to check the last two. The determinant of their three columns in degrees $0,1,2$ is $300105/392$, with numerator $3^5\cdot5\cdot13\cdot19$. Thus $p=19$. At 19 only the character pair $(\chi(X),\chi(X-1))=(-,+)$ permits five values, by checking $2,\ldots,18$. These are the critical quartets. At most two of the five projections can be critical by [the orientation classification](symmetry.md#two-types-of-orientation-data). Hence three parts with that ninth-power property are impossible.

## The finite proof

Run `python3 -B classify.py` in this directory. The rows of its combinatorial arrays are the hyperedges, indexed from zero. Partition the rows in each of the five parts by equal coordinate. Two different partitions never pair the same two rows. Each has at least three blocks by the translation argument, each block has at least two rows, and a block is no larger than the number of blocks of any other part. In particular at least six rows are needed.

The program orders the five shapes (multisets of block sizes) and fixes one partition of the first shape up to arbitrary permutation of rows. It tests the second partition up to the stabilizer of the first. It then tries all sets of three further partitions of shapes at least as late as the second, with the following reductions.

1. For every triple of parts one may use the coordinates $x,y,y/x$ on that triple, after fixed changes of the individual coordinates. If a weighting of rows by $0,\pm1$ has all block sums zero in two parts and just two nonzero sums $\pm1$ or $\pm2$ of opposite sign in the third, multiply the identity $xu=y$ to these integer powers. Two different block values in the third part have ratio whose first or second power is 1. The ratio is a square, of odd order, which is impossible. The program stores all such balanced weightings up to global sign by bit masks. It checks all ten triples.
2. For the five parts together take each block's coordinate and also the coordinate minus one, in each case divided by the corresponding value on row zero. Regard their ratios as elements of the multiplicative group of squares, written additively. No logarithm needs to be computed. There is one formal variable for each noninitial block in each of the ten lists. The five relations per row in `FORMS` are just
$$
   xu=y,\quad (x-1)v=y-1,\quad uw=v,\quad x(u-1)=(x-1)(v-1),\quad
   y(w-1)=v-1,
$$
divided by the same identities at row zero. Integer row operations give an echelon system, allowing division by 2 in this odd-order group. In `forced`, replacing a target $v$ by $bv-aP$ for a known zero relation $P$ is valid when $b$ is a signed power of two. A zero remainder proves the target. No converse is used. Two equal values in one part give a contradiction. At ten rows the further subgroup tests look for a five-block part in which every variable for that part and its shift is killed by 3, 5 or 7, or three five-block parts killed by 9. Order 3 cannot contain five values. The other cases follow from shifted cosets above, since five values force the relevant divisor of $p-1$.
3. One ten-row test forces a square $t=y_1/y_0\ne1$ (subscripts denote rows), with
$$
    x_2/x_0=t^{-4},\quad (x_2-1)/(x_0-1)=t^{-2},\quad
    x_4/x_0=t^{-1},\quad (x_4-1)/(x_0-1)=t^{-3}.
$$
The first pair gives $x_0=-t^2$ since $t^2\ne1$. The second gives $(t-1)(t(t+1)^2+1)=0$, impossible because $-1$ is nonsquare.
4. In the last ten-row case every block is a pair. The program proves they are all pairs within one projective orbit as follows. Fix their four shared marks and write $m,m'$ for the two extensions. Use $D_a=[m,a]/[m',a]$ where brackets here mean determinants of projective representatives. Only ratios of $D$ values matter. For a moving quartet $(a,b,c,d)$ the coordinate and coordinate minus one are products on the numerator pairings $db,ca$ and $ab,cd$ respectively divided by the product on $cb,da$, up to fixed signs. Taking the ratio between the two rows leaves $D_s/D_r$ where $s,r$ are partners of the moving position in the numerator and denominator. This computes all such ratios, using one intermediate mark if necessary. The program forces $D_a D_d=D_b D_c$ for some four distinct anchors at every pair. Sending $m,m'$ to $0,\infty$ makes the $D$ proportional to anchor coordinates. Thus $z\mapsto ad/z$ preserves the anchors and exchanges $m,m'$. All paired edges are projectively equivalent. The graph of pairs is connected because each row has five distinct neighbors among ten rows. This proves the one-orbit conclusion.

Here are the counts after the choice of pair representatives, allowing possible overcounting of whole systems. For sizes six through ten, the respective numbers of initial pairs are $1,1,5,6,20$, and the numbers reaching the simultaneous test are $0,0,0,10,673$. All ten nine-row systems are equivalent to `NINE` up to row permutations and part permutations. At ten rows 599 have forced equality, the subgroup contradictions at $3,5,7,9$ account for $29,5,28,10$, the nonsquare test accounts for one, and one forces a single projective orbit.

## The nine-edge alternative

Let $a=X_0,b=Y_0$, where the four distinct values of each of $x,y$ are indexed by the block order in NINE. The pairs of indices on the nine rows are
$$
  (0,0),(0,1),(1,0),(1,2),(2,1),(2,3),(3,1),(3,2),(3,3).
$$
There must be a square $t\ne1$ with
$$
 \begin{split}
 t^4+t^3+2t^2+2t+1&=0,\qquad
 a=-t(t+1),\qquad b=-t^2,\qquad \beta=-(t+1)/t^2,\\
 X&=a(1,t^{-4},t^{-5},t^{-3}),\qquad
 Y=b(1,t^{-1},t^{-4},t^{-3}).
 \end{split}
$$

Indeed write $B=Y_1/b$, $C=X_2/a$, $D=X_3/a$, $F=X_1/a$. The $u$ blocks in NINE give $Y_2/b=F$, $Y_3/b=D$, $B=F/D$, $1/F=B/C$, $D/C=B/D$. Therefore $D=B^3,F=B^4,C=B^5$. Take $t=1/B$. Now $w_2=w_5=w_7$ with subscripts denoting **rows** gives $v_2/v_5=t^2$ and $v_5/v_7=t^3$. Since $v_0=v_7$ and $v_3=v_5$, we have $(Y_2-1)/(Y_0-1)=t^{-2}$ and thus $b=-t^2$. Also $(X_1-1)/(a-1)=t^{-5}$ and $(X_3-1)/(a-1)=t^{-2}$. The latter gives $a=-t(t+1)$ and the former gives the quartic.

In particular $Y_2=1/Y_0$. Rows 2 and 3 are the only partners at $X_1$, and their quartets on $\infty,0,1,y$ have the same $j$. This suffices to rule out the separated test.

For the exact history there is the following additional **if and only if**, with $S$ the ordinary Legendre sum.
$$
                 S(-t)=S(-t^2)=0,\qquad S(a)=S(\beta).
$$
To verify it, reduce by the quartic. It gives $\beta^2-\beta+1=0$ and $t^3(1+t^2)=t+1$. Hence $\chi(\beta)=-1,\chi(\beta-1)=1$. We have $X_3=\beta$ and $X_3-1=(a-1)t^{-2}$. Therefore $\chi(a)=-1,\chi(a-1)=1,\chi(t+1)=1$. In each of $X,Y$ the four entries are distinct. A nontrivial order dividing 3 or 5 is impossible by the quartic and the order is odd. The $X$ values are
$$
            a,\ 1-1/a,\ 1/(1-a),\ \beta .
$$
The $Y$ values consist of $-t^2,-t$ and their reciprocals. Each has both $Y,Y-1$ nonsquares. In block order, $u,v,w$ take respectively the values
$$
 \begin{split}
 u &: Y_1/(Y_1-1),\quad 1/(1-Y_1),\quad Y_0/(Y_0-1),\quad 1/(1-Y_0),\\
 v &: 1/X_0,\quad 1/X_3,\quad 1/X_2,\quad 1/X_1,\\
 w &: Y_2,\quad Y_0,\quad Y_3,\quad Y_1.
 \end{split}
$$
Thus all nine rows have signs $(-,+,-,-,+)$ and the required partitions. At fixed signs equality of the five histories is equivalent to equality of the five ordinary sums separately by the change-of-frame and diagonal formulas. Use $S(1-r)=-S(r)$ and $S(1/r)=\chi(r) S(r)$. The $Y$ reciprocals force both indicated zeros, which also suffice at $u,w$. The first three $X$ sums agree, and the $v$ sums negate the $X$ sums.

In order of omitted positions $(\infty,0,1,x,y)$ the restored moments in this frame are
$$
                       (0,4-S(a),0,0,4+S(a)).
$$
The two critical deletions are at $0,y$. Their diagonal corrections are both 4, since $x-1$ is square and both corresponding finite triples are cyclic. The remaining slots have no correction. The sum of those two slots is 8, so the history is nonuniform even in any original frame. Indeed zero moments in another frame could give only two zeros or two eights in these critical slots, according to the common determinant sign.

Finally, the all-positive four-way count is $(p+9)/16$ so $p=7\bmod16$. For the finite tournament on $0,1,x,y$ the parity weights in [the parity law](chords.md) are $(0,1,0,1)$. The corresponding two triple counts are $(p+1)/8$ and $(p+1+4+S(a))/8$. Parity gives
$$
                      2 S(\beta)\equiv p+1 \pmod{32}.
$$
There is at most one possible $\beta$ since the two roots are $1-\beta$ and $\beta$ with opposite sums and $p+1=8\bmod16$. They are distinct, so $p=1\bmod3$ and hence $p=7\bmod48$. The equation $\beta t^2+t+1=0$ has at most one solution $t$ in the squares, since the product of the two roots is the nonsquare $1/\beta$. This proves uniqueness up to reordering and renormalization.

Run `python3 -B check_examples.py` to check the quartic parametrization directly on 78 square values of $t$ satisfying the quartic at eligible primes below 2000. Exactly $(151,68)$ gives one common exact history, including row $(140,57)$ with restored vector $(0,8,0,0,0)$. The ten arrangements of $(743,3,478)$ give $(24,-24,24,-24,24)$. This finite diagnostic does not test larger families. For example the 18-edge family at 3299 from the projection census is outside the classification.
