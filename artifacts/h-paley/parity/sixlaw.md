# Parity on six transitive rows

Take a prime power $q\equiv3\bmod4$, six distinct finite labels in increasing tournament order, and the restored common-positive counts of [five.md](five.md). Write $g=(q+1)/4$ and $t_{ijk}=N(ijk)\bmod2$ for $i<j<k$. Let $L$ be the space of binary profiles of the form
$$
                       t_{ijk}=u_{ik}+v_j.                              \tag{1}
$$
It has dimension 13 inside the space of dimension 20. The ten outer-pair indicators and four middle-position indicators have just their all-ones relation, since the outer pair $16$ sees every possible middle position.

## Global law and converse

For $t\in L$ one has
$$
      \boxed{N(123456)=g+t_{126}+t_{236}+t_{346}+t_{456}\pmod2.}          \tag{2}
$$
In particular six balanced transitive rows force $128\mid q+1$. Indeed $64\mid q+1$ first, so the right side is zero and $(q+1)/64$ must be even.

For every $t\notin L$, choose a position $z$ depending only on $t$. Given **any five fixed anchors** in the other positions and any attainable transitive proper counts of this profile at fixed finite binary precision, both final parities occur for all sufficiently large fields. Their sizes are asymptotically equal, uniformly in the anchors and the prescribed data. Thus with the six labels free, (1) is the precise criterion for a forced final parity in this sense. Higher final bits are free by [higher.md](higher.md).

As a check, at $q=127$ the transitive tuples $(0,1,18,50,100,122)$ and $(0,1,16,17,42,104)$ have the same parity strings in lexicographic subset order,
$$
 \begin{array}{c|c}
 3&11101000011010010001\\
 4&011101000101111\\
 5&110111
 \end{array}
$$
but one and two common pluses. These numbers follow by intersecting the translates of the nonzero squares, then adding one.

## The extra class for a specified moving position

For position $z$ define $r_z$ by listing the triples with bit one.

| $z$ | $r_z$ |
|---|---|
| 1 | 145 |
| 2 | 256 |
| 3 | 134, 135, 245 |
| 4 | 245, 246, 356 |
| 5 | 135, 145 |
| 6 | 246, 256 |

For this **specified** $z$, freedom holds outside $L+\langle r_z\rangle$. On $r_z+L$ the following difference formula applies. Keep the same five actual anchors and take two choices of the moving label with the same transitive profile $t$. Let $\Delta$ denote the difference in any count.

Take $a=6$ for odd $z$ and $a=1$ for even $z$. Remove $a,z$ from the order, splitting the remaining four labels into the first two and last two. For each choice of $i$ from the first pair and $j$ from the last pair take the quartet $\{a,z,i,j\}$ in $\mathcal Q$. If $z$ is even take the four corresponding triples $\{z,i,j\}$ in $\mathcal T$, and otherwise let $\mathcal T$ be empty. Then
$$
 \boxed{\Delta N(123456)=\sum_{Q\in\mathcal Q}\frac{\Delta N(Q)}{2}
              +\sum_{T\in\mathcal T}\frac{\Delta N(T)}{2}\pmod2.}          \tag{3}
$$
The divisions are integral by the common triple profile and four-row parity. Thus proper counts through their second bits force the final parity with these anchors. Equation (3) leaves an additive constant depending on the actual anchors and the profile. It need not hold if the anchors change.

In contrast, keeping only proper parities in this extra class allows either final parity for large fields. A length-three star on any one quartet in $\mathcal Q$ with nonzero leading trace toggles its second bit and preserves all triples and other quartets. Fifth parities stay fixed by [the transitive fifth law](five.md). Equation (3) then toggles the final parity, using the same finite-field realization as below.

A small boundary example occurs at $q=211$ with anchors $(0,1,6,59,65)$ and $z$ in position six. The labels 84 and 179 have identical proper parities. In lexicographic order of $(i,j)$ the four quartet counts are $(13,13,13,15)$ and $(13,13,15,11)$, the four triple counts $(26,24,26,28)$ and $(26,28,26,24)$. Half the difference of the total of these eight counts is odd. The final counts are 5 and 4.

The [direct test](six-panels.py) takes $0,1$ as the first two labels and iterates common positive finite columns for each later label. Each choice gives a transitive tuple, and each transitive tuple occurs up to square-affine change. To check (3) it renormalizes the first two **fixed** positions, so that the tuple of the other three fixed labels and the twenty triple parities is a key independent of the moving label. Within each key it compares every other entry to the first, sufficient by subtraction. Across all eligible primes through 307 there are 2,328,782 tuples, 10,669 in (1), and 87,276 incidences in the extra classes counting the moving position. The 264 comparisons include 72 changes of last parity. The test covers all six positions.

Changing a different position can defeat (3). At $q=227$ use $(0,1,90,76,160,10)$ and $(0,1,90,76,160,77)$. The common profile belongs to $r_4+L$. For $z=4$ the selected quartets have counts $(16,15,13,13)$ in both panels. The triples have counts $(32,31,27,27)$ and $(32,27,27,27)$, agreeing modulo four. The last counts are 4 and 5. The actual change was at position six.

## The joint coefficient and geometric actions

The proof uses the arithmetic and topological comparison of [five.md](five.md#one-arithmetic-action-on-sixteen-curves), including the interval matrices and its Tate and separating-node computations. For a subset $S$ of size $s\ge3$ take the same monic double cover, with curve trace $\operatorname{tr}F_S$. For transitive signs the root correction vanishes, giving
$$
             2^{|R|}N(R)=q+1-\sum_{S\subseteq R,\ |S|\ge3}\operatorname{tr} F_S .
                                                                        \tag{4}
$$
Work modulo 128. Let $P$ be the group of simultaneous geometric tuples generated by full twists $G_{ij}$, acting by $I+2v v^*$ with $v$ the intervening interval sum and $v^*=\langle v,\cdot\rangle$. Missing an endpoint gives identity. Retain the pair signs as additional coordinates. Every Frobenius under consideration has form $K B$ with $K\in P$ fixing all signs.

Here are the details of the coefficient lift for the six-label calculation, also when comparing two possible labels among seven. Normalize the first and last real marks to 0 and 1 and place the intervening ones at successive products of small independent positive scales, so the ratios of successive nonzero marks are precisely the scales. One can also retain translation and positive overall scale as independent parameters, with the square root of the scale fixed. Every increasing difference is a monomial times a unit with leading coefficient one. Use the coefficient lift in the common Puiseux branches on this polydisc, as in [five.md](five.md#a-coefficient-lift-near-a-separating-node). In particular one can take limits in different orders on the different factors because the same power substitution makes the branches single-valued on the punctured polydisc.

In every cubic or quartic subsequence the Legendre parameter tends to zero with leading coefficient one. Write
$$
       D=\begin{pmatrix}-q&\beta\\0&-1\end{pmatrix},\qquad 8\mid\beta.
$$
The same Tate argument gives $D$ on cubics and $-D$ on quartics with common $\beta$ at this precision. Indeed the positive leading coefficient is unchanged, and the interval-to-Tate comparison from complex conjugation now has off-diagonals divisible by 64. For $s=5,6$ first separate the first three selected marks, by shrinking the ratio after their last mark, writing the scale as a square. The inner cubic acquires the product of the negatives of the remaining marks as twist, of sign $(-1)^{s-3}$. The outer factor after division by $x^2$ in the equation has $s-2$ roots, the first now zero. The argument with one separating node is unchanged. In the split basis $\gamma_1,\gamma_2,\gamma_3+\gamma_1,\gamma_4$ these two components give two copies of $(-1)^{s-3}D$. Thus in the interval basis for every $s\le6$ the diagonal is $(-1)^s(q,1,q,1,\ldots)$ and the only other entries are $-(-1)^s\beta$ at odd row, even column strictly above the diagonal in one-based indexing. Write this as
$$
                 B=C+gD_1+(\beta/8)D_2
$$
with $C$ complex conjugation and $D_1,D_2$ divisible by four and eight respectively. The verifier implements this expression in `basis`.

To compare two possible choices in position $z$, apply this construction once to all seven marks. The two choices have the same signs against every anchor, so they can be placed consecutively, ordered by their mutual sign. Deleting one or the other gives identical coefficient tuples after reindexing, and two projections of **one** geometric pure braid. The projections have the same image on forgetting the moving position. Their ratio is therefore a word in the star $X_i=G_{iz}$, with endpoints put in increasing order. Indeed forgetting one mark has punctured-plane fiber. The full twists along arcs from the omitted mark to the other marks on a common side give its meridians. One may move either endpoint inside a thin disk about the arc, since the two-strand pure braid there is determined by winding. This argument also works at an internal position of the order. It identifies the ratio needed for (3) without a comparison of entire geometric image groups across characteristics.

## Discarding fourth and higher commutators

Let $\gamma_d P$ be the lower central series, generated modulo its next term by length-$d$ left-nested commutators of the $G$'s. This generation follows inductively from the commutator product identities. The finite matrix image is nilpotent, since it is a finite 2-group.

Each such word $H=I+2^d M_d$ has $\operatorname{tr}((H-I)F)$ divisible by $2^{d+2}$ for $d\ge3$. Indeed the leading matrix $M_d$ is the corresponding Lie bracket modulo two. It is alternating after multiplication by the symplectic form, so its trace pairing with a symplectic Lie element vanishes in the binary field. For $F=I+2A$, $A+A^\dagger=I\bmod2$ by the multiplier. Thus $\operatorname{tr}(M_d A)=0\bmod2$ by cycling the final bracket to put a symplectic Lie element against its bracket prefix. Also $\operatorname{tr}M_d=0\bmod 2^d$ by determinant one. These are the trace calculations of [five.md](five.md#precision-of-the-last-two-operations).

For $d=4$ the sum of trace increments over all $S$ is zero modulo 128. Here is a direct check for all possible input edges, including repetitions. Write their directions as $x,y,u,v$, and work only on subsets containing their endpoints. As in [higher.md](higher.md#the-bracket-calculation), with $a\vee b=a b^*+b a^*$,
$$
 M_2=\langle x,y\rangle x\vee y\bmod2,\quad
 M_3=(M_2u)\vee u\bmod4,\quad M_4=(M_3v)\vee v\bmod4.
$$
The two latter congruences use only the alternating leading bracket. Replacing $F$ by $C$ costs nothing at this precision. In fact $F-C=4D'$ where $D'+(D')^\dagger$ is scalar modulo two, so $\operatorname{tr}(M_4 D')=0\bmod2$ by the same cycling argument. Using $C^\dagger=-C$ and the determinant to discard the scalar trace term, the increment divided by 64 modulo two becomes
$$
       \langle v,u\rangle\langle v,M_2u\rangle
           + \langle v,A M_3v\rangle ,\qquad A=(C-I)/2.                 \tag{5}
$$
Indeed the first term is $\langle v,M_3v\rangle/2$ modulo two.

Represent an edge $ij$ in binary endpoint coordinates by $e_i+e_j$. Pairing is dot product. The bilinear form $\langle x,A y\rangle$ on even endpoint vectors is represented by the matrix with entries $[i<j]$ off the diagonal and $1+\#\{\text{later marks in }S\}$ on the diagonal. This follows by testing consecutive edge vectors $\gamma_i$ against the alternating signs of $C$. The representation works also in even size after passing to the quotient by the radical.

If the edge graph is disconnected, both terms of (5) vanish, since each nonzero pairing chain requires the edges to be connected. Otherwise there are at most five endpoints. With at most four, (5) is affine in the membership bits of the omitted marks, so its sum over the supersets vanishes. With five endpoints the graph is a tree. For nonzero $M_3$ the prefix must be connected, so the last edge meets that prefix in just one endpoint. The vector $M_3 v$ is supported on the prefix and has zero dot product with $v$ by alternation. Thus their supports are disjoint and the diagonal of $A$ does not contribute. The two supersets give the same value. This proves the assertion.

Consequently $\gamma_4 P$ has no effect on any of the trace sums below, all of whose weights are odd. Mixed products against a sign-preserving increment are also invisible at this depth by the alternating leading matrix and the symplectic Lie trace test.

## Generators and finite verification of (2)

Write $E_p=G_p^2$ and $C_{p q}=[G_p,G_q]$ for distinct edges. In the class-two quotient modulo $\gamma_3 P$, collect all generators in a fixed order. The commutators are central and zero sign change means each generator exponent is even. Hence the sign kernel is generated there by the $E_p$ and $C_{p q}$.

On triples the effect of any such operator $I+4D'$ on the parity is $\operatorname{tr}(D'A)\bmod2$, by determinant one and (4). On a transitive triple $E_p$ changes it exactly when $p$ is the outer pair. A commutator changes the parity exactly on the triple of its three endpoints if incident, because the leading binary matrix on that triple is identity. Disjoint edges give zero. Higher commutators leave the parities fixed. The coefficient tuple itself has all triple parities $g\bmod2$.

For each triple $i<j<k$ choose $C_{ij,ik}$ as its canonical commutator. The preimage of $L$ in this sign kernel is generated modulo $\gamma_4 P$ by the following three lists.

* $A_2$ contains all 15 edge squares, and products of the canonical commutators for a fixed outer pair (ten products) or a fixed middle mark (four).
* $A_3$ contains commutators of disjoint edges, ratios of the other two commutators on each triple to its canonical choice, and squares of canonical commutators. Each is identity modulo eight. Indeed on every factor, incident pairs on the same triple give the same binary Lie bracket, and disjoint pairs have zero bracket.
* $C_3$ contains all $[[G_p,G_q],G_r]$ with $p<q$ and any $r$.

To see generation, replace the central commutators by their canonical choices using $A_3$. The remaining exponent parities must have profile in $L$, since both the edge squares and the constant triple profile belong to $L$. Remove them by $A_2$, then the even remainders by $A_3$. The remaining third commutators are covered by $C_3$. The finite image permits positive products.

For $B$ alone, the six-way count from (4) is $g$, by the trace sum $(-20+15-12+2)(q+1)$, and all triple counts are $g$. Thus (2) holds. For a product $H$ of the generators it suffices to check
$$
       \sum_S w_S\operatorname{tr}((H_S-I)B_S)=0\bmod128,\quad
       w_S=1+8[S\in\{126,236,346,456\}].                            \tag{6}
$$
Expand the product in increments. The three lists have valuations at least $2,3,3$ respectively. Terms of total valuation at least seven vanish. A $C_3$ term times any increment of valuation three also vanishes since its leading matrix is alternating against a symplectic Lie element. The routine `separable` checks the remaining terms, with repeats and both orders, for each of $C,D_1,D_2$ that can contribute. These are singles, pairs between $A_2$ and any list, pairs inside $A_3$, and triples inside $A_2$.

## The fixed-anchor difference check

To prove (3) start from a tuple $F$ with profile in $r_z+L$. It is $H J_z B$, where $H$ is a product from the three preceding lists up to fourth commutators, and $J_z$ is the product of the canonical commutators for $r_z$. By the seven-mark comparison the other tuple differs by a star word with zero sign and triple changes. Modulo fourth commutators that subgroup is generated by
$$
 Y_i = X_i^2 \prod_{\min(i,z)<j<\max(i,z)}[X_i,X_j],
 \qquad [X_i,X_j]^2,\qquad [[X_i,X_j],X_k] .
$$
Indeed the $Y_i$ have zero triple changes by the outer-pair rule. Collect in the class-two quotient of the star group. Remove the even generator powers using the $Y_i$. Each remaining commutator affects its own distinct moving triple, so its exponent must be even. This proves generation.

For one such star generator $U$, (4) reduces (3) to
$$
 \sum_S w_S\operatorname{tr}((U_S-I)H_S(J_z)_S B_S)=0\bmod128,\quad
 w_S=1+2\#\{Q\in\mathcal Q:S\subseteq Q\}+4[S\in\mathcal T].
$$
The routine `fixed` expands $H$ as before, with an initial increment of valuation at least two for $Y_i$ and at least three otherwise. It checks all surviving terms by the same degree bound and trace test. Every star generator preserves the profile, so the result adds along a product, proving (3).

## The converse check

For each $z$ and each quartet $Q$ containing it, take $a$ opposite $z$ in the cyclic order on $Q$, and $b,h$ the other two labels. Use $W=[[X_b,X_h],X_a]$. The routine `freedom` checks the following on the model generators.

1. Every trace increment vanishes modulo 64. This is checked on $C$. All corrections vanish modulo 64 by the alternating leading bracket against a symplectic Lie matrix, or against a Lie similitude by cycling the final bracket.
2. The sum of the trace increments divided by 64 modulo two is a linear test on the twenty triple parities. The constant sum vanishes separately on $C,D_1,D_2$. For the geometric correction it suffices to check one increment from an edge square or commutator, since two cost $3+2+2=7$ powers of two and third commutators drop out by the trace test. The routine takes the coefficients from the canonical commutators and checks the resulting test against all edge squares and all commutators. The tests annihilate the constant profile in $L$.
3. The ten tests for fixed $z$ have rank six and annihilate $L$ and $r_z\notin L$. Taken over all $z$ their rank is seven. Thus their kernels are exactly the two stated spaces.

For genuine moving-label inertia the [fixed-line comparison](transitive.md#the-exact-star-generators-are-available) gives the exact model generators after common transport. The internal-position meridians were explained above. In particular their images lie in $P$ at level 128. Within $P$ one can even use arbitrary geometric elements changing just their designated pair signs as in [the leading calculation](higher.md). Indeed in the full geometric group their length-three word differs from the model by an element of $\gamma_3(P)^2\gamma_4(P)$. Modulo $\gamma_4 P$ the length-three commutator is multilinear on the abelianization, and the inputs agree modulo squares and commutators. For a third commutator the individual trace increments are multiples of 32. Their sum is zero modulo 64 by (6) at $B$ and the same alternating trace test against any sign-kernel correction. Thus squaring preserves this sum modulo 128, since the quadratic term is invisible by the trace test. Together with the fourth-commutator argument this preserves both checks.

For the remaining argument use the **exact** star twists. The aggregate check for other representatives does not ensure the same support. For instance at $z=1$ replacing $G_{13}$ by $G_{13}G_{15}^2$ in $[[G_{12},G_{14}],G_{13}]$ gives a trace increment of 64 modulo 128 on $1245$ at $C$. With exact spokes, $A^2=A$ modulo two and the endpoint formula gives
$$
 U_{ja}+U_{jb}=[j<a]+[j<b]+[z<a]+[z<b].
$$
This tests whether $j$ is opposite $z$ on the four marks $a,b,j,z$ in cyclic order and is unchanged on supersets.

A nonzero test changes the final parity by (4). Only its quartet, the two containing quintets and the full set can be affected. Restore the quartet trace modulo 128 if necessary by squaring a length-three star on it with trace increment 32 modulo 64. Such a star uses a non-opposite last label by [higher.md, (1)](higher.md#the-bracket-calculation). It has that same increment on the four affected factors, by transitivity. The square changes all four by 64 modulo 128, preserving final parity. Restore each quintet trace by a length-four star with increment 64 on the quintet and the full set, again preserving the sum. Higher proper bits can be restored independently in order of subset size by successive squares. Every repair starts at uniform leading valuation, as in [higher.md](higher.md#all-bits-above-parity).

Equivalently set the lower traces through modulus 64 first, the final parity next, then the remaining bits in that order. Left multiplication interchanges the choices at each step, and the [same finite-field estimate](higher.md#simultaneous-matrices-at-level-four) realizes the nonempty classes with uniform relative error tending to zero. This proves the converse at any fixed finite binary precision. There is no claim about the feasibility of exact integer prescriptions.

## Replay

Run `python3 -B six-panels.py 307` for the column test. For the finite matrix verification run `python3 -B sixlaw_check.py` from this directory. The expected output is

```text
separable law 29 75 1029
extra fixed-anchor laws 6
transitive ranks 6 on each line, 7 overall
```
