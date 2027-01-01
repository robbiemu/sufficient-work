# Which five-row parities are forced?

Let $q$ be a prime power congruent to three modulo four, $n=q+1$ and $g=n/4$. Use five **distinct finite** labels $a_1,\ldots,a_5$. Orient $i\to j$ when $a_j-a_i$ is a square. Use the [restored rows](arithmetic.md#five-curves-and-four-rows), with the common positive column and the negative diagonal. Write $N(S)$ for the number of common pluses on $S$. In binary formulas write $ijk$ for $N(\{i,j,k\})\bmod2$.

## Two laws

There are precisely two tournament types for which fixing the signs and low bits of lower intersections forces the fifth parity, in the uniform sense below. Relabel for the displayed order.

* **Transitive.** If $i\to j$ whenever $i<j$, then
$$
 N(12345)\equiv
 (124+125+134+135)(135+145+235+245)+125+235+345\pmod2.             \tag{1}
$$
The [chord proof](fifth.md) also obtains this formula directly.
* **A directed triangle between two singletons.** Start with the same order but reverse the pairs $15$ and $24$. Thus 1 beats the cycle on $234$, the cycle beats 5, and 5 beats 1. Put
$$
 A=123+135+345,\quad B=134+145+245,\quad C=124+125+235 .
$$
Then
$$
 N(12345)\equiv g+AB+BC+CA\pmod2.                                   \tag{2}
$$

For either type, balance requires $64\mid n$. Indeed each of 32 cells would have size $m_0=n/32$ and every triple would have $4m_0$ common pluses. Both laws force $m_0$ even. At $q=3167$ the labels $(0,1,97,1478,2366)$ instead have **99 in every cell**, so this conclusion fails without the tournament condition. At $q=31$, $(0,1,5,2,10)$ and $(0,1,5,2,9)$ are both transitive, with respectively one and two common pluses. The product in (1) takes both values.

There is even a pair with **identical exact lower counts** and opposite fifth parities in a different tournament. At $q=131$ use anchors $0,1,7,41$ and add $86$ or $93$. Both give signs $(-,-,-,+)$ against these anchors. In lexicographic order on anchor subsets the six new triple counts are $(18,15,17,15,18,17)$ and the four new quartet counts are $(8,9,8,9)$. The five-way counts are **5 and 4**. See the [direct checks](five-panels.py).

## The converse, even with four anchors fixed

Fix $m\ge1$. Given **any** four distinct anchors, prescribe for a fifth label

1. the four signs against the anchors,
2. the six new triple counts modulo $2^{m+2}$,
3. the four new four-row counts modulo $2^{m+1}$,
4. the five-row count modulo $2^m$.

Use the anchors' actual data. For sufficiently large $q$ the only restrictions are the [four-row parity law](arithmetic.md#five-curves-and-four-rows) and (1) or (2) when applicable. Write $\epsilon=1$ in the two displayed types and zero otherwise. The number of fifth labels for each allowed prescription is
$$
    (q+1)2^{-(11m+16-\epsilon)}
            \left(1+O(2^{40m}/\sqrt q)\right).                       \tag{3}
$$
The implied constant is absolute. This gives a uniform asymptotic for $m\le(1/80-\eta)\log_2 q$ for fixed $\eta>0$. With all five labels free, first use the [four-label converse](freedom.md) at precision $m+1$ and then this theorem. One critical quartet by itself gives no cycle test since it contains transitive triples.

In particular the other ten tournament types admit **both** parities at any fixed lower precision. There are 120 labelings of (1) and 40 of (2) among 1024 orientations. To reproduce the type count, encode reversed pairs by bits in lexicographic order, low bit first. Taking the least mask under each of the 120 permutations gives
$0,2,4,5,8,9,10,11,12,40,41,76$. The exceptional masks are 0 and 40. This is a statement about residue classes. It allows neither steering exact counts to the center nor excluding a high degree core for exact histories.

## One arithmetic action on sixteen curves

For $S$ of size 3, 4 or 5 take the smooth completion of
$$
             C_S:\quad y^2=\prod_{i\in S}(x-a_i)
$$
and the action $F_S$ of arithmetic Frobenius on the 2-adic Tate module of its Jacobian. There are fifteen elliptic factors and one genus-two Jacobian. Its two-torsion is rational as well, since differences of ramification points generate it. Indeed with infinity a branch point the five differences from infinity have order two and their sum vanishes by the function $y$. No subset of one or two distinct finite roots gives zero, by the pole spaces at infinity through order two, so they give all sixteen classes. The elliptic factors have rational differences of branch points by the same description.

Let $W_S$ be the sum of the row product on all columns. The curve point-count formula gives
$$
 W_S=(|S|\bmod2)-\sum_{j\in S}\prod_{i\in S\setminus j}
                 \chi(a_j-a_i)-\operatorname{tr} F_S.                 \tag{4}
$$
Indeed one adds one or two points at infinity to the affine count, uses the negative diagonal at each root and adds the positive column. For $R$ of size at least three,
$$
           2^{|R|}N(R)=n+\sum_{S\subseteq R,\ |S|\ge3}W_S.             \tag{5}
$$
Only traces modulo 64 are needed for the fifth parity and modulo 16 for triple parity.

Use the configuration of the five ordered marks over $\mathbb Z[1/2]$, with pair differences inverted. Consider the $2^b$-th roots of unity, all square roots of the ten increasing-index differences and the simultaneous $2^b$-torsion for $b\ge6$. They give finite étale covers. As in the [arithmetic lift](arithmetic.md#the-arithmetic-translate), normality lets us lift a finite-field Frobenius to the generic fiber. Use its restriction $\sigma$ on the algebraic numbers for a coefficient lift below. The difference on the left is geometric, represented on these finite covers by **one** complex pure braid. In particular the twists and the basis choices in what follows must be simultaneous.

### Geometric generators

Order the real marks increasingly. In each subsequence take the lifts $\gamma_i$ of the successive finite intervals, oriented with $\langle\gamma_i,\gamma_{i+1}\rangle=1$. Nonneighbors are disjoint and neighbors meet once in the local square-root coordinate. The first $2h$ for genus $h$ give a basis since the alternating chain pairing $J$ has determinant one. On four finite marks $\gamma_3=-\gamma_1$ by the pairings. Use these same bases on torsion by division on the complex torus.

An adjacent half twist gives, up to direction, $I+\gamma_i\gamma_i^t J$. This follows from the [local node calculation](arithmetic.md#the-common-geometric-word), using separation squared as the smoothing parameter. Use meridians $G_{ij}$ for $i<j$ obtained by transporting the right endpoint past the intervening marks on a common side, twisting the pair fully, then undoing the transport. These [pure braid generators](https://bpb-us-e1.wpmucdn.com/sites.northeastern.edu/dist/0/2652/files/2023/04/bmono.pdf#page=13) also follow by forgetting the last point inductively, as the meridians to the last point generate the punctured-plane fiber. Choose the common side so extending the interval to the right adds the next $\gamma$ under conjugation, and choose the full turn or its inverse for the plus sign below. Forgetting marks deletes the corresponding intervals from the construction. If either endpoint is absent the loop contracts. Otherwise, for positions $l,r$ of the endpoints within the subsequence, the result is
$$
            G_{ij}=I+2v v^t J,\qquad v=\gamma_l+\cdots+\gamma_{r-1}.
$$
For example each further right swap uses the transvection taking the preceding final $\gamma$ to itself plus its neighbor. Of the square roots, just the one on $ij$ changes sign.

### A coefficient lift near a separating node

Use
$$
              (0,t^2u,t^2,s,1),\qquad t\to0,\quad s\to0,\quad u\to0
$$
in that order in the positive chamber. Equivalently take iterated Puiseux series, expanding in $t$ first. Let $\sigma$ act on algebraic coefficients, fixing compatible positive rational powers of the three variables. For the comparison put $t=s v$. The differences are then monomials times analytic units near $v=s=u=0$. The finite covers on a small punctured polydisc become trivial after a common power substitution, since its fundamental group is $\mathbb Z^3$. The branches have convergent Laurent expansions there. Indeed for integral generators one can clear poles in their monic equations by multiplying the generators by monomials and use boundedness and removability. These series already account for the entire finite fiber. Their coefficients are algebraic by finiteness of the formal branches under coefficient automorphisms over $\overline{\mathbb Q}$. Positive branches identify the coefficient action with the same real chamber for all factors. Every positive difference has leading monomial with coefficient one, so the chosen square roots are fixed.

For three finite roots append infinity. Send the ordered four branch points $a<b<c<d$ to $0,\lambda,1,\infty$. Here
$$
      \lambda=\frac{(b-a)(d-c)}{(c-a)(d-b)}
$$
tends to zero with leading coefficient one, using the limit formula for $d=\infty$. The real change of variable maps the first two intervals in order. The twist of the monic equation relative to Legendre is positive for the cubic and negative for the quartic. In fact with $K=(d-c)/(c-a)$ and $X=K(x-a)/(d-x)$ one has
$$
 X(X-\lambda)(X-1)=K(K+\lambda)(K+1)
                      (x-a)(x-b)(x-c)/(d-x)^3 .
$$
The twist class is thus represented by $-K(K+\lambda)(K+1)$ in the quartic case, and by $c-a$ in the cubic case. All the positive factors are products or quotients of positive differences. The orientation-normalized interval bases agree up to simultaneous sign after the twist.

As in the [Tate calculation](arithmetic.md#the-arithmetic-translate), Legendre at zero is the negative twist of a split Tate curve with parameter $\lambda^2/256$ times a rational unit of constant term one. At level 64 the multiplicative and parameter generators of the split curve give diagonal entries $q,1$ before twisting. Its parameter root has leading term $\lambda^{1/32}2^{-1/8}$. Thus the upper entry is divisible by eight, and modulo 16 it is $8g$ by the sign of $\sigma$ on $\sqrt2$. In the twisted basis complex conjugation has diagonal $1,-1$, as in the two interval basis. The transition therefore has off-diagonals divisible by 32 and odd diagonal entries. It preserves triangularity modulo 64 and the upper entry modulo 16. **The same** transition applies on every copy of the small positive Legendre parameter, by pulling back the interval basis and Tate sections from this one punctured interval. The coefficient action on the parameter root is common too, since each positive leading monomial has coefficient one. Hence there is a common $\beta\equiv8g\bmod16$ such that modulo 64 the coefficient lift is
$$
        B=\begin{pmatrix}-q&\beta\\0&-1\end{pmatrix}
         \quad\text{on cubics},\qquad -B\quad\text{on quartics}.
$$

On the genus-two curve the first degeneration is of compact type. With $x=t^2 X$, $Y=y/t^3$ in the inner chart and $y'=y/x$ in the outer, the components at $t=0$ are
$$
 Y^2=sX(X-u)(X-1),\qquad (y')^2=x(x-s)(x-1).
$$
Indeed join the base charts by $x(1/X)=t^2$ and normalize the double cover. At the join $(y/x)^2=x(1-u/X)(1-1/X)(x-s)(x-1)$. The last four factors form a unit. Étale locally after its square root, $x=\xi^2$, $1/X=\nu^2$, $\xi\nu=t$ give the normalization. There is one separating node and elsewhere the remaining branch sections are smooth and disjoint. The [relative Jacobian is an abelian scheme](https://webspace.science.uu.nl/~oort0109/TLSSfinal.pdf#page=6) and specializes to the product, since a gluing scalar at a separating point can be removed by rescaling one side. Its torsion is finite étale. On the complex fibers this specialization pinches the separating circle. Cycles supported away from the neck on each side give the two summands, as seen by choosing a smooth section on each side. On that component the map sending $x$ to the divisor class of $x$ minus this section specializes into its own Jacobian factor, since the divisor has degree zero on each component and is trivial on the other side. Use homology and division in the smooth family of Jacobians.

The first two intervals on the inner component give $\gamma_1,\gamma_2$. The two on the outer give $\gamma_3+\gamma_1,\gamma_4$. Indeed $\gamma_4$ stays on the outer component. The lift of the third interval, closed at the branch point of the outer component after pinching, projects orthogonally off the inner summand. Its pairings with $\gamma_1,\gamma_2$ give projection $\gamma_3+\gamma_1$. Orientations on each pair are fixed up to simultaneous sign. The twist by $s$ on the inner factor has fixed square root. Sending $s,u$ to zero now gives $B\oplus B$ in this split basis. This explains the change matrix in [the calculation](five.py). The same argument at higher precision gives the indicated matrices modulo four, which suffices later.

## Proving both forced laws by finite arithmetic

The following is a computer-assisted proof. The verifier `python3 -B five.py` uses integer matrices and every test is deterministic. We give the reduction to the finite checks.

After relabeling take mask 0 or 40. Start with the coefficient tuple, prepending a $G_{ij}$ for each reversed pair in lexicographic order to make $F^0$. Every remaining possibility has the form $K F^0$, with $K$ from a geometric word with even winding at each pair.

* **Generators.** The kernel of the signs is normally generated by the squares and pairwise commutators of the ten generators. Imposing these relations gives precisely the elementary abelian group on the ten signs. Modulo 32 it is generated as a subgroup by those words, their commutators with single generators and then one more round of such commutators. Indeed they start at $I$ modulo four and each round doubles the modulus, so the resulting subgroup is normal. Positive words suffice in the finite group. Working modulo 32 here loses no trace information modulo 64. Two geometric tuples equal modulo 32 differ by $I+32D$ with $D$ in the symplectic Lie algebra modulo two, hence trace zero modulo two. The matrices they multiply reduce to the identity modulo two.
* **Degree.** Write the retained generators as $I+4D_i$. In a product, modulo 64 only the constant, individual increments and ordered cross terms $16D_iD_j$ survive. For triple parity only the constant and individual increments matter, since its numerator is needed modulo 16. The check of the empty word and each singleton includes integrality of the indicated divisions, so every triple parity is affine in occurrences. The fifth numerator has singleton increments divisible by 32. Ordered pair checks give the same divisibility for each cross term. Its quotient modulo two is thus a polynomial of degree at most two in the bits selecting occurrences in any fixed word. Equations (1) and (2) on this word follow from the empty word, each singleton and every ordered pair including repeats. These tests determine all coefficients.
* **Residues.** Empty words require all $q=3,7,\ldots,63$ modulo 64 and both choices for $\beta$ modulo 32. A change of 32 in $\beta$ has zero trace effect modulo 64, since it contributes only off-diagonal entries in the appropriate basis before multiplying a matrix congruent to $I$ modulo two. All nonconstant increments need $F^0$ only modulo 16, so $q=3,7,11,15$ and $\beta=8(g\bmod2)$ suffice for them. For cross terms the two generators are needed only modulo 16 since each increment already has a factor four. Thus one ordered pair of representatives for each pair of classes suffices once all singleton tests pass.

The routine `laws` checks (4) and (5) against the two formulas this way. It uses 686 distinct joint matrices modulo 64, 56 classes modulo 16, and 3136 ordered pair checks per reduced arithmetic case and type. No inequality or distribution estimate on the traces is used here.

## Realizing all remaining bits

Vary $a_5=z$ over the line omitting the four anchors and infinity. Take the cover above at $b=m+5$. Including fixed factors does not affect the geometric group $G$. It is a 2-group, hence tamely ramified. The six moving cubic, four moving quartic and one genus-two factors give
$$
             |G|\le D=2^{4+40(b-1)}.
$$
The four sign bits account for the first four powers. At each step of the torsion tower the geometric kernel is bounded by the size of a symplectic Lie algebra modulo two, of dimension $h(2h+1)$ in genus $h$, since multiplying by the pairing matrix gives a symmetric matrix. The Weil pairing gives the common arithmetic multiplier $q$.

Apply the [finite-field estimate (2)](freedom.md#from-the-frobenius-coset-to-actual-points) with $d=5$. Assume $q+1>(2+5D)\sqrt q+5D$, so every member of the Frobenius coset occurs up to conjugation. Formulas (4) and (5) read all required bits. We will produce reversible changes on coset elements interchanging each successive free bit while fixing those previously set. The tests of signs and traces themselves are invariant under conjugation.

### The matrices needed on the line

Take a generator $X_i$ of geometric tame inertia at $z=a_i$ for $1\le i\le4$. Its only sign change is at $i5$, and it acts trivially on any factor missing that pair. In a **single** choice of bases,
$$
 X_i\equiv G_{i5}\pmod4,\qquad F\equiv F^0(q,\text{mask})\pmod4
$$
for any member $F$ of the arithmetic coset. Indeed map the line group into the full ordered configuration as above and lift there. For geometric elements the cyclotomic exponent of the coefficient lift is one at the given torsion level, so its action modulo four is identity, including on twists. For arithmetic elements the diagonal entries and twists are those computed above. On the geometric part the matrices $I+2D$ multiply additively modulo four, so just the ten sign bits determine the geometric action at this level. This argument requires no identification of entire geometric images in different characteristics.

Apply [the first five operations](freedom.md#prescribing-the-data) with center $z$ to set all signs and lower counts. The monic curves may be used there, as the twists multiply inertia by scalar signs, invisible to commutators. The eigenline test on arithmetic matrices is unchanged. One detail with **four** anchors is the incidence matrix in operation 4. Its rows are the critical moving quartets (degree sequence $0,2,2,2$ or $1,1,1,3$) and its columns the transitive moving triples. It has full row rank for every tournament. In `transitive_span` the numbers of orientations of ranks zero, one and two are 384, 256 and 384 respectively, exhausting all 1024 masks. Thus all four-row bits above parity can be set. For equal sizes of the resulting parts, at the rank step use independent columns as coordinates. Once signs are chosen the operations are identity modulo four, so all choices based on the matrices modulo four are constant on the relevant parts.

### Precision of the last two operations

Write $[X,Y]=XYX^{-1}Y^{-1}$ for group commutators. For a left-nested commutator $H$ of length $c=3$ or $4$ in the $X_i$ we claim that
$$
              \operatorname{tr}((H-I)F)\pmod{2^{c+3}}                 \tag{6}
$$
is determined by the given matrices modulo four and the multiplier modulo eight. For length four we only need this when $b\ge7$. The argument works in both genera.

Write $H=I+2^c L$. Modulo two $L$ is the corresponding iterated Lie bracket of $(X_i-I)/2$, by $[X,Y]-I=(XY-YX)X^{-1}Y^{-1}$. These inputs are in the symplectic Lie algebra. Over $\mathbb F_2$, a Lie bracket $[U,V]$ of two such elements has $J[U,V]$ alternating, as $JUV$ and $JVU$ are transposes. Thus $\operatorname{tr}([U,V]T)=0$ for any symplectic Lie element $T$, since $TJ^{-1}$ is symmetric. Changing $F$ by $4T$ with unchanged multiplier modulo eight gives just such a $T$ modulo two. This proves invariance under the arithmetic replacement.

Changing inputs by multiples of four changes the commutator by a ratio $I+2^{c+1}R$. Modulo two $R$ is a sum of length $c$ brackets with one input replaced by the corresponding difference divided by four, again symplectic Lie elements. To see this, substitute into the commutator identity above. The numerator changes at one higher power of two by the linear terms in the variations. The changes in the inverse factors cost two further powers against the original numerator. Iteration gives the assertion. The ratio has determinant one, so $\operatorname{tr}R\equiv0\bmod4$ even at the minimal precision $b=c+3$. Write $F=I+2A$. Modulo two $A+A^*=I$ for the symplectic adjoint, by $q\equiv3\bmod4$, so $[V,A]$ is symplectic Lie whenever $V$ is. Each summand of $R$ has form $[U,V]$ with $U$ itself a bracket, and
$$
          \operatorname{tr}([U,V]A)=\operatorname{tr}(U[V,A])=0
                          \quad\text{in }\mathbb F_2.
$$
Consequently the ratio gives zero trace change in (6), since the old commutator is identity modulo four. This proves the claim. The same trace argument with $L$ shows directly that a length-four commutator always has zero change modulo 64, even with repeated inputs.

### The fifth count

The routine `free` makes two tests with the model matrices in (6), using every mask and $q=3,7$ for the two multipliers modulo eight.

1. For each moving quartet use the three words $[[X_i,X_j],X_k]$ with distinct indices covering it, taking $i<j$. They act only on this quartet and the five-set. The two trace increments are each 0 or 32 modulo 64. They add under products since $8^2=64$. The binary span contains $(0,32)$ for **some** moving quartet exactly on the 864 masks outside (1) and (2). Use this word or product to flip the fifth parity by (5). It fixes all triple data and quartet counts modulo four. Repair higher quartet bits, if needed, by the length-four words of operation 5 in the lower calculation. They preserve the fifth parity by the last observation after (6) on every factor. These operations are bijections on the residue choices. More explicitly one can leave the higher quartet bits unset until after this flip and then set them successively.
2. For $m\ge2$ use $[[[X_i,X_j],X_k],X_l]$ covering all four anchors. These words act only on genus two. For every mask, among the 12 choices with $i<j$ one produces 64 modulo 128. Its change in the fifth count is two modulo four. Successive squares set every higher bit, since $H-I$ is divisible by 16, and the quadratic term when squaring is divisible by 256 at the first step and gains at least two more powers at every step. Thus the leading trace change doubles each time.

At each step multiplication bijects the two choices of the current bit, independently of subsequently assigned bits. For (1) and (2) the low bit is already fixed. The number of free bits is
$$
      4+6(m+2)+4m+(m-\epsilon)=11m+16-\epsilon .
$$
This proves (3) by the stated estimate. All universal and asymptotic arguments here are written proofs with the finite steps in [five.py](five.py). They are outside the four-row Lean development.
