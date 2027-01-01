# Bits of the last intersection on any number of rows

There is a dimension-independent extension of [the five-row calculation](five.md). It concerns **one last common-positive count**, with the remaining counts held to arbitrary finite binary precision. The sign tournament can be prescribed too.

## Result

Let $k\ge5$, $m\ge1$ be fixed. Take a prime power $q\equiv3\bmod4$. Use $k-1$ arbitrary distinct fixed finite anchors and one new finite label $z$. For each subset $S$ of these $k$ positions of size at least three keep the [restored count](arithmetic.md#five-curves-and-four-rows) $N(S)$ modulo $2^{k+m-|S|}$. Prescribe all signs against $z$. Condition on any **attainable** prescription on the proper subsets, with the specified signs.

Over all sufficiently large such fields, uniformly in the anchors and the prescription,

1. for every attainable last parity, all $2^{m-1}$ choices of the higher bits of $N(\text{all})$ occur,
2. if $k\ge6$ and the orientation is **not transitive**, both last parities occur.

Within either conclusion the choices have asymptotically equal sizes. In the first conclusion this comparison is made separately at each given parity. The five-row case has the two [exceptional types](five.md#two-laws). The second argument below stops at transitive tournaments. It does not assert that the parity must be forced there.

One may also fix every lower count to *any fixed number* of bits before testing the final one. Refine each realized choice if needed by taking larger $m$. There is no uniformity here at exact integer precision. These changes are made on classes of Frobenius elements, then realized by actual labels.

## Simultaneous matrices at level four

Use all the monic hyperelliptic curves of (4) in [the five-row calculation](five.md#one-arithmetic-action-on-sixteen-curves) on these positions, with the same formulas (4) and (5). The genus for a subset of size $s$ is $h=\lfloor(s-1)/2\rfloor$. On the punctured line for $z$ take the joint torsion cover through $2^{k+m}$ and the square roots of the moving pair differences. Its geometric group has order at most
$$
          D=2^{k-1+(k+m-1)\sum_S h_S(2h_S+1)},
$$
summing over moving factors. This again follows from rational two-torsion and the symplectic Lie algebra. With one rational branch point designated infinity, the differences from the other $2h+1$ ramification points have just the one relation from $y$. A further relation would reduce to one supported on at most $h$ finite points. Functions with poles only at infinity of order at most $h$ are polynomials in $x$ and cannot vanish simply at a branch point. There are thus $2^{2h}$ classes. The cover is tame. Use the [same weighted estimate](freedom.md#from-the-frobenius-coset-to-actual-points) with $d=k$ omitted points, so any nonempty conjugation-invariant part of the coset has relative error at most $((2+kD)\sqrt q+kD)/(q+1)$ from its uniform count. This tends to zero, and we may use the integer count identities on all coset elements.

The following explicit argument suffices for the matrices modulo four. It avoids any higher precision computation of the arithmetic lift.

* Over the generic ordered configuration adjoin $i=\sqrt{-1}$ and the square roots of all increasing pair differences. They split the four-torsion on **every** factor. Indeed for odd degree write $f=(x-a)\prod_{j=1}^{2h}(x-b_j)$ and $d_j^2=a-b_j$. Split $\prod(d_j+t)=P(t^2)+t Q(t^2)$ into its even and odd parts. Multiplying by the expression at $-t$ with $t^2=a-x$ gives
$$
         f=(x-a)P(a-x)^2+(a-x)^2 Q(a-x)^2 .
$$
Thus the divisor of $y-(a-x)Q(a-x)$ is $W_a+2D_a-(2h+1)\infty$ where $W_a$ is the ramification point at $a$. Indeed the norm has a simple root at $a$ since $P(0)\ne0$. Other zeros are off branch points, by separability of $f$, and have even orders. The pole order of the subtracted polynomial is at most $2h$. This gives a rational half of the class $[W_a-\infty]$, and the classes above generate two-torsion. For even degree send a branch point $a$ to infinity by $u=1/(x-a)$ and $v=yu^{h+1}$. The new leading coefficient is a product of differences and all new root differences are signed quotients of such products, hence squares in this extension.
* Use the [normality and comparison argument](arithmetic.md#the-arithmetic-translate) on the whole configuration over $\mathbb Z[1/2]$. Accordingly the action at level four on the line in positive characteristic is determined by these same signs and the action on $i$. Take a real chamber with $z$ last and the remaining labels in arbitrary fixed order. Complex conjugation gives the action when all increasing differences are squares, since $q\equiv3\bmod4$. On the lifted interval $\gamma_j$ it acts by $(-1)^{s-j}$, from the sign of the monic polynomial on the interval. To change an increasing difference sign multiply by the corresponding full twist. On every factor containing the two endpoints this is $I+2vv^*$ modulo four, where $v$ is the sum of the intervening interval lifts and $v^*=\langle v,\cdot\rangle$. Otherwise it is identity. These are the [interval calculations](five.md#geometric-generators) in arbitrary genus. In even degree the last interval equals minus the sum of the preceding odd-indexed intervals, by the chain pairing.
* Let $X_i$ be geometric inertia generators for the collisions of $z$ with the other labels. They change precisely the corresponding sign. On a factor missing either endpoint they are identity at **all** levels since the family extends smoothly there. On each other factor they have just the stated full-twist matrix modulo four. Nesting commutators thus localizes a change to factors containing the union of the endpoints.

Write $F=I+2A$ for the arithmetic matrix on one such factor. It has symplectic multiplier $q$. We use the adjoint $M^\dagger$ for the alternating pairing, so $F^\dagger F=qI$ and $A+A^\dagger=I\bmod2$.

## The bracket calculation

For a factor with ordered marks $1,\ldots,n,z$ put $v_i=\gamma_i+\cdots+\gamma_n$. These directions have pairings one modulo two for distinct labels by telescoping. Put
$$
          U_{ij}=\langle v_i,A^2 v_j\rangle\bmod2 .
$$
The off-diagonal entries form another tournament, since
$A^2+(A^2)^\dagger=I\bmod2$. For distinct indices $a,b,\ldots,j$ take the left-nested group commutator $H$ on the corresponding $X$ in this order, starting with $[X_a,X_b]=X_aX_bX_a^{-1}X_b^{-1}$, of length $c\ge3$ and ending with $X_j$. Then
$$
 \boxed{\quad \operatorname{tr}((H-I)F)
     \equiv 2^{c+2}\big([c=3]+U_{ja}+U_{jb}\big)
                                   \pmod{2^{c+3}} .\quad}            \tag{1}
$$
Only the first two and last directions matter once $c$ is given. The calculation is used at levels with $k+m\ge c+3$, or on 2-adic lifts. Such lifts are also available by taking the actual geometric elements and a lift in the arithmetic coset before projecting to a finite cover.

Here is a proof. For vectors write $u\vee v=u v^*+v u^*$. We may replace each $X_i$ by $I+2v_i v_i^*$ for (1). The [precision proof for the five-row calculation](five.md#precision-of-the-last-two-operations) works for $c\ge3$ in every dimension. Indeed the leading term of a commutator is the Lie bracket and a change by multiples of four enters one level later as a sum of brackets with one input replaced. The trace pairing of each of these with $A$ vanishes modulo two since the first input of the final bracket is itself a bracket. Determinant one takes care of the scalar term.

For the length-$r$ prefix $H_r=I+2^r L_r$ one has
$$
        L_2\equiv v_a\vee v_b,\qquad
        L_r\equiv(v_a+v_b)\vee v_{\text{last}}\quad(r\ge3)
                         \pmod2 .                                     \tag{2}
$$
This follows by taking successive Lie brackets with $v v^*$, using the pairings above. In fact for $r\ge3$ and $v$ the direction just added,
$$
                      L_r\equiv (L_{r-1}v)\vee v\pmod4.               \tag{3}
$$
To see it use the bracket numerator and multiply on the right by $H_{r-1}^{-1}(I-2vv^*)$. The first factor is identity modulo four. The correction from the second vanishes because $(vv^*) L_{r-1}(vv^*)$ is zero modulo two by (2). Also $L_{r-1}$ lies in the symplectic Lie algebra modulo four since $r-1\ge2$. This gives (3).

Put $u=L_{c-1}v_j$ and $v=v_j$. By determinant one $\operatorname{tr}L_c\equiv0\bmod8$. Thus in $\operatorname{tr}(L_c F)$ modulo eight we may replace $L_c$ by $u\vee v$ since it is traceless and agrees modulo four. The result is
$$
       v^*(F-F^\dagger)u,\qquad
       F-F^\dagger=F-qF^{-1}\equiv(1-q)I+4A^2\pmod8.
$$
Now $u\equiv v_a+v_b\bmod2$. For $c=3$, writing $R_i=v_i v_i^*$, expansion gives
$$
 L_2\equiv\langle v_a,v_b\rangle(v_a\vee v_b)
                   +2(R_a+R_b)\pmod4.
$$
Hence $\langle v,u\rangle\equiv2\bmod4$ by the three odd pairings, since the two square terms multiplied by two cancel. For $c\ge4$ use (3) one step earlier with penultimate direction $w$. The pairing is a signed product of $2$, $\langle w,v\rangle$ and $\langle L_{c-2} w,v\rangle$ modulo four. The last factor is even by (2), including $c=4$. Since $1-q\equiv2\bmod4$, this proves (1).

## All bits above parity

Use all $k-1$ inertia generators once with $z$ their common mark. Only the full factor changes. In any tournament on at least three vertices some row has two different off-diagonal entries, since among three constant rows two would agree. Choose such $j,a,b$ in $U$ and fill the middle with the remaining directions. Formula (1) gives a trace change of valuation $k+1$, independent of all higher bits. By (5) of [the five-row calculation](five.md#one-arithmetic-action-on-sixteen-curves) it changes bit one of the last count and preserves the lower data exactly. Squaring the word raises the valuation by one at each step as the matrix increment starts at $2^{k-1}$ with $2(k-1)\ge k+3$. Use this when $m\ge2$, stopping at bit $m-1$.

For each bit the same left multiplication on the coset interchanges the choices with all earlier data fixed, since the signs determine $U$ and all commutators preserve the signs. The finite-field estimate proves the first assertion.

## The parity test is local

Omit just one anchor $p$. Use length $c=k-2$ words covering every other anchor. Only two traces can change, those on the full set and the deletion of $p$. For distinct anchors $i,j$ other than $p$ set
$$
           D_{ij}(p)=U_{ij}(\text{all})+U_{ij}(\text{without }p)
                        \quad\text{in }\mathbb F_2 .
$$
If the off-diagonal values are not constant, some row has two different entries by symmetry. Thus (1) supplies a word with **unequal** trace changes in units of $2^k$, modulo $2^{k+1}$. For $k\ge6$ the deletion trace can be changed by a unit by the tournament argument on the deletion. Also the full trace can be changed by a unit by the same argument on the corresponding submatrix of the full $U$. Thus the two trace functionals on words are different and both nonzero. Their binary span is the plane. The increments add since $2c\ge c+3$, giving a word or product with a unit on the full set and zero on the deletion.

This changes the last parity alone at this precision. Recover any prescribed higher bits on the deletion by successive squares of a word changing the deletion trace by a unit. Since $2c\ge c+4$ for $k\ge6$, the first square doubles the leading change and preserves the two traces modulo $2^{k+1}$ and the later squares do too. These repairs affect no other proper subset. For counting, fix first all other proper data and the deletion count through bit one. Set the full parity next, then all higher deletion bits and finally all higher full bits. At each step the multiplication interchanges the two choices, giving equal counts on the coset.

To test constancy we now show $D_{ij}(p)$ depends **only on $i,j,p,z$**. All calculations in the rest of the proof are binary. Put $\ell_{ij}=[\chi(a_j-a_i)=-1]$, $r_i=\ell_{iz}$, $R=\sum r_i$ on the $n$ anchors under consideration. Let $J_0$ have off-diagonal entries one and diagonal zero. Form $B_{ij}=\langle v_i,A v_j\rangle$ and $T=B+R J_0$. Then
$$
    T_{ij}=1+\ell_{ij}+r_i+r_j\quad(i\ne j),\qquad
    T_{ii}=\sum_{j\ne i} \ell_{ji}+R+r_i.                             \tag{4}
$$
For the all-positive increasing chamber, the action above gives $B_{ij}=[i<j]$ off diagonal and $B_{ii}=n-i\bmod2$ by summing the chain pairing against the negative intervals. Changing a pair sign between anchors adds the outer square of the support vector of that pair, since the direction is $v_i+v_j$ modulo two. Changing $r_i$ adds the outer square of the vector supported off $i$. Summing these changes gives (4).

The $v_i$ span, with pairing matrix $J_0$. As $J_0^3=J_0$, contraction in these coordinates gives $U=B J_0 B$. Indeed if $V$ has columns $v_i$, the identity $V J_0 V^*=I$ follows by pairing between spanning vectors, with $V^*$ the matrix of their linear forms. The row and column sums of $T$ are $(n-1)r_i$ and $(n-1)(1+r_i)$, respectively. Also $J_0^2$ acts as the identity on both sides of $B$ and $T$. Thus for $i\ne j$
$$
            U_{ij}=(T^2)_{ij}+(n-1)r_i(1+r_j)+R.
$$
On deleting $p$ the off-diagonal entries of $T$ stay put and each remaining diagonal entry changes by $\ell_{pi}+r_p$. Subtract the two formulas to obtain
$$
     D_{ij}(p)=r_p+T_{ip}T_{pj}
              +T_{ij}(\ell_{pi}+\ell_{pj})+r_i(1+r_j).                \tag{5}
$$
This gives the stated locality.


In fact write $C(i,j,h)$ for the bit indicating a directed triangle. It equals the sum of pairwise products of $\ell_{ij},\ell_{jh},\ell_{hi}$ plus their sum plus one in the binary field. Substitution in (5) gives
$$
        D_{ij}(p)=r_p+C(p,i,j)+C(p,i,z)+C(p,j,z).
$$
Suppose every $D(p)$ is constant off the diagonal. For fixed $p$ put edge labels $e_{ij}=C(p,i,j)$ on all positions other than $p$, including $z$. Every triangle through $z$ has the same sum of edge labels. The other triangles have that sum too by adding three triangles through $z$. For $k\ge6$ at least three neighbors of $p$ lie on the same side of it, either all incoming or all outgoing. Their triangle has three zero edge labels. Thus all triangle sums vanish. Each side has only zero edge labels within it, so all cross edges have the same label.

If any directed triangle exists, choose an anchor $p$ on it. All cross edges at $p$ now have label one. Thus every outgoing neighbor beats every incoming neighbor, and each neighbor lies on some directed triangle with $p$. On a side with at least three neighbors pick two anchors $x\to y$, possible even excluding $z$. On the outgoing side, $p\to x\to y$ is transitive, contradicting the all-cyclic cross edges at $x$. On the incoming side, $x\to y\to p$ similarly contradicts the cross edges at $y$. Thus only a transitive tournament can have every $D(p)$ constant. This proves the second assertion.

The [replay](higher.py) checks this test on all 32768 six-vertex orientations, with exactly 720 transitive orders. On five positions the constancy check gives the 160 exceptional orientations of [the five-row theorem](five.md#two-laws). It also compares (1) and (5) with integral matrices through eleven positions.
