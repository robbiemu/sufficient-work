# Several point counts constrain the same labels

Consider [ordered panels](width.md) in the prime Paley core. Write $Q$ for the nonzero squares and $\chi$ for the quadratic character, zero at 0. The lookup $I(u)=T(0,1,u)$ counts common positive columns and its largest level has size $L=\widetilde O(\sqrt q)$. This last bound uses the Hasse interval and Lenstra's weighted class-count theorem, with the [hypotheses and constants spelled out here](../decoder.md#a-uniform-bound-on-the-first-lists).

## The parameters of the curves

For distinct $0,1,u$ write $S(u)=\sum_j\chi(j(j-1)(j-u))$. The corresponding elliptic curve has $q+1+S(u)$ points. There is a diagonal correction
$$
     8I(u)=q-7+S(u)+4[\chi(u)=-1,\ \chi(u-1)=1].
$$
Indeed for the dephased signs $g(v)=\chi(v)-[v=0]$, the cubic moment is $8I(u)-q+6$. Restoring the character zeros adds the three pair products at the diagonal. Their sum is $1$ unless the induced tournament is cyclic, when it is $-3$.

Now take $(0,1,a,z)$ in that order. Apart from reversing the relevant pair when its difference is nonsquare, the new three parameters are
$$
                 z,\qquad z/a,\qquad (z-1)/(a-1).
$$
Reversal replaces a parameter by one minus itself. Thus at fixed $a$ the [three-anchor list](../local-counts.md) is exactly an intersection of three level sets after specified affine changes. They are linked by the shared parameter $z$. No independence is assumed.

The signed fourth moment provides another elliptic sum on the **same two variables**. Put $d=z-a$, $x=(1-a)z/d$. From [quartic inversion](packed.md#testing-a-quartic), inverting about $z$ and ordering the other three roots as $0,1,a$, one gets
$$
 \begin{aligned}
 G(0,1,a,z)={}&-1+\chi(d)S(x)
    +\chi(a)\chi(z)-\chi(a-1)\chi(z-1)\\
    &+\chi(d)\big(\chi(a)\chi(a-1)-\chi(z)\chi(z-1)\big).
 \end{aligned}
$$
Equivalently $x$ is the image of $a$ under $j\mapsto z(j-1)/(j-z)$, which sends $1,0,z$ to $0,1,\infty$. More explicitly the parameter in the linked formula for $(0,1,z,a)$ is $1-x$. Since $S(1-x)=-S(x)$ and the coefficient there is $-\chi(d)$, the product has the sign above. Including the original count $I(a)$, the four-row history involves all five four-element subsets of the projective points $\{\infty,0,1,a,z\}$, each giving the branch points of an elliptic double cover. This statement uses only the change of variables and the displayed corrections.

## Two pencils of lines

Fix an observed triple history on four labels. In the orientation $(0,1)$ make a bipartite graph of its solutions $(a,z)$. The first two counts put $a,z$ in sets $A,Z$ of sizes at most $L$. The next two imply
$$
 z/a\in U,\qquad (z-1)/(a-1)\in V,
 \qquad |U|,|V|\le 2L,
$$
by adjoining the reflected level sets to allow either orientation. Any additional test can only delete edges. Write $d_a$ for a degree on the first side.

Take any ordered pair of neighbors $z,z'$ of $a$, including repetitions. Then
$$
       u=a/z,\qquad v=(a-1)/(z'-1)
$$
is a point of $U^{-1}\times V^{-1}$ on the line
$$
                         zu-(z'-1)v=1 .
$$
There are at most $4L^2$ points and $L^2$ lines. The constant 1 makes the line determine $z,z'$, and its incidence with $(u,v)$ recovers $a$. Thus $\sum_a d_a^2$ is bounded by the incidence count. This uses the construction of [Roche-Newton and Warren, Lemma 1, pp. 6–7](https://arxiv.org/pdf/1805.09188#page=6) with a finite-field incidence bound.

* Using [Lewko, Theorem 1, equation (3), preprint v3](https://arxiv.org/pdf/2609.27023v3#page=2), $m$ points and $n$ lines have at most $3(mn)^{2/3}+m+n$ incidences when $mn\le q^3$. Here $mn\le4L^4=\widetilde O(q^2)$, sufficient for all large $q$. Hence $K_2\le\widetilde O(q^{4/3})$ in the [second moment notation](width.md#measure-a-second-moment-directly-on-the-eight-observed-rows). By Cauchy–Schwarz, the number of edges is at most $\sqrt{L\sum_a d_a^2}=\widetilde O(q^{11/12})$. Both orientations cost only a factor two.
* Independently of that preprint, [Stevens and de Zeeuw, Theorem 4](https://arxiv.org/pdf/1609.06284v4#page=3) permits $a_0\le b_0$, $a_0 b_0^2\le n^3$ and $a_0 n\ll q^2$. Pad the grid to $a_0=b_0=2L$ and the distinct lines to $n=4L^2$ for large primes. Then $a_0 n=\widetilde O(q^{3/2})$. Their bound $O(a_0^{3/4}b_0^{1/2}n^{3/4}+n)$ gives $O(L^{11/4})$ on the second moment and $\widetilde O(q^{15/16})$ edges.

This gives a power saving on **joint** four-row width without bounding the maximum individual three-anchor degree below $L$. Applying the same construction one more time shows the limitation. Each of $m_4$ viable pairs $(a,b)$ gives a distinct line $au-(b-1)v=1$. Each fifth label $z$ gives one incidence on it with $(u,v)=(z/a,(z-1)/(b-1))$ in another prescribed grid of size at most $4L^2$. With $m_4=\widetilde O(q^{11/12})$ this gives only $\widetilde O(q^{23/18})$ candidates. The information lost by enlarging the allowed point set to a grid matters. A bound $m_4=\widetilde O(\sqrt q)$ would instead give $\widetilde O(q)$ at five.

## What actually grows?

The [exact census](joint2.cpp) groups both $a$ and $z$ by $I$, then counts all remaining coordinates together. It takes each maximum separately. Width means the number of compatible ordered four-tuples in the orientation $(0,1)$. The largest degree $d_a$ is $\rho$ for triples alone. $K_2$ is the largest sum of squared degrees for one specified four-row history, including the prescribed first triple. The other orientation merely interchanges the two cross counts.

| Core $q$ | $\rho$ | Width | $K_2$ | Max degree through four | Width through four | $K_2$ through four |
|---:|---:|---:|---:|---:|---:|---:|
| 31 | 5 | 26 | 102 | 5 | 20 | 58 |
| 127 | 5 | 72 | 198 | 5 | 36 | 72 |
| 463 | 6 | 144 | 486 | 5 | 65 | 156 |
| 2039 | 7 | 244 | 602 | 5 | 106 | 214 |
| 4091 | 7 | 276 | 596 | 4 | 96 | 156 |
| 8191 | 6 | 192 | 582 | 4 | 132 | 456 |
| 131071 | 6 | 370 | 534 | 4 | 38 | 72 |

At 8191 the history with all four $T$ values 1023 and $G=-1$ attains both through-four maxima 132 and 456. Consequently its 132 extensions contribute $(456-132)/2=162$ child pairs in this orientation. The symmetric history in the other orientation contributes the same again, giving exactly the largest $B_3=324$ in the [independent swap census](ties.md). At 131071 the through-four width maximum is 38, but its $K_2$ maximum is attained, for example, at $(16387,16383,16383,16383,-1)$ and the largest possible $B_3$ has fallen to 48. A growing first list does not force the number of simultaneous continuations to grow.

The final table row covers all $131069\cdot131068$ ordered pairs $(a,z)$ with $0,1,a,z$ distinct. The census is quadratic and is **not** a preprocessing step of the decoder. On a particular input, a prescribed $K(t,v)$ is available by testing only the two corresponding lists, at most $L^2$ pairs. The theoretical estimate $K_2=\widetilde O(q^{4/3})$ remains far above the $\widetilde O(\sqrt q)$ sufficient for the eight-row argument. See the [sign criterion](sign.md) for an alternative that does not assume a bound on $K_2$.
