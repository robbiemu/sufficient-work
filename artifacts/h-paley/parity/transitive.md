# The transitive case and the endpoints of a triple

Here is an additional parity test for the transitive case left by [the first higher-order calculation](higher.md). It uses only the parities of the triple intersections. It is sufficient for **freedom**. Failure to pass this test alone gives no formula for a forced bit.

Use the hypotheses and precisions of [that result](higher.md#result), $k\ge6$, and assume the order $1,\ldots,k$ is transitive with the varying mark $z=k$ **last**, so every later-minus-earlier difference is a square. Write $t_{i j h}$ for the parity of the restored common-positive count on those three marks, sorting the subscripts when necessary.

* For $k\ge7$ both parities of $N(\text{all})$ occur at every attainable lower prescription **unless** the triple parities have the form
$$
                t_{i j h}=Y_{i h}+Z_j\qquad (i<j<h).                \tag{1}
$$
Here $Y,Z$ are arbitrary binary functions. Thus the effect of varying the middle label with the ends fixed must be independent of those ends for the exception to apply.
* For $k=6$ the possible exception is a linear subspace of codimension six on the 20 bits, specified below. For example the single test $t_{146}+t_{156}+t_{346}+t_{356}=1$ suffices to get both parities.
* In both results all $2^m$ last residues have asymptotically equal counts outside the stated exception. With arbitrary fixed transitive anchors, among labels keeping $z$ last the asymptotic upper bound on the **exceptional fraction** is $2^{-4}$ at six and $2^{-(k-1)(k-4)/2}$ thereafter. If all $k$ marks vary within the transitive order, the bounds are $2^{-6}$ and $2^{-\binom{k}{3}+\binom{k}{2}-2}$, respectively.

At $q=127$, fix $(0,1,72,74,9)$ and put $z=17$ or $69$. The four triple counts in the displayed test are $(17,15,18,15)$ and $(17,17,18,17)$, so both tests give one. All proper intersection parities agree, yet the six-way counts are **4 and 3**. This does not fix higher bits of the proper counts. At $q=379$, $(0,1,23,290,21,150)$ and $(0,1,150,119,139,337)$ likewise have identical proper parities and six-way counts 6 and 11. Both pairs are transitive. See the [direct replay](transitive.py).

These are assertions for fixed $k,m$ in sufficiently large fields. They do not rule out individual exceptional configurations at unbounded orders. In particular a balanced panel has zero triple bits for $k\ge6$ and lies in the exceptional space.

## A word missing two anchors

Keep the notation of [the bracket calculation](higher.md#the-bracket-calculation). Omit two anchors $p<q'$ (the prime power is still denoted $q$). Write $T$ for the remaining $k-2$ marks including $z$. Use the left-nested word $H$ on the $c=k-3$ star generators indexed by $T$ minus $z$, each once. Start with $a,b$ in that order with $a<b$, end with $j$, and choose any intervening order. In this proof use the **exact geometric matrices** of the star twists. Their availability on the fixed-anchor line is proved below.

Only four factors see the word, indexed by $S=T,T+p,T+q',T+p+q'$. Write $\tau_S=\operatorname{tr}((H_S-I)F_S)$. Since in this chamber $A=(F-I)/2\bmod2$ is the projection onto the negative intervals, $A^2=A\bmod2$, and the previous bracket formula gives
$$
             \tau_S\equiv 2^{k-1}([c=3]+[a<j<b])\pmod{2^k}
$$
in **all four** factors. Take just words for which the displayed bit vanishes. Define
$$
           \Lambda=2^{-k}\sum_S \tau_S\bmod2 .
$$
This is exactly the change in the last parity by the [row expansion](five.md#one-arithmetic-action-on-sixteen-curves). The minus sign in front of traces is immaterial modulo two.

Below $[u\mid v,w]$ denotes the bit for $u$ strictly between $v,w$ in the order, and write $r=q'$. The local test is
$$
\begin{split}
 E(u,j)={}&[u<r]t_{puz}+[u<p]t_{ruz}\\
 &+[r\mid u,j]t_{puj}+[p\mid u,j]t_{ruj}\\
 &+[u\mid p,r]\,(t_{prz}+t_{prj})+[j\mid p,r]t_{pru},\\
 \Lambda={}&E(a,j)+E(b,j).                                 \tag{2}
\end{split}
$$
The right hand side uses just six marks, even in a larger panel. Its derivation occupies the rest of the proof after the following consequences.

### Preserving the lower counts

Suppose $\Lambda=1$. The changes on the four traces can be adjusted separately at bit $k$ except for their sum there.

1. Squaring a word on $T$ with the **other** leading bit adds a unit at bit $k$ on all four. Such a word exists by putting its last index between its first two or outside them as needed. The square of the matrix increment is invisible modulo $2^{k+1}$ since $2c\ge k+1$ except at $k=6$. At six the extra term has coefficient $\operatorname{tr}(L^2F)\bmod2$ for $H=I+2^c L$, which is zero since $F\equiv I$ and $\operatorname{tr}L\equiv0\bmod2$.
2. A word of length $k-2$ on either one-mark enlargement of $T$ with nonzero leading bit adds a unit there and on the full set only. These effects again have even total at this bit. All the words preserve triple parities, so (2) can be applied anywhere within the prescription.

Thus one can flip the last parity keeping the three lower traces fixed through bit $k$. Successive squares of the three adjustment words set every higher bit on the same proper factors, in increasing order of subset size, without changing the last parity. Their initial matrix increments are divisible by $2^{k-2}$ and $2(k-2)\ge k+2$. This proves the required precision for squaring. Use [the all-mark word](higher.md#all-bits-above-parity) for the final higher bits. For the count, first condition on the unaffected factors and on the three affected proper traces **strictly below** bit $k$, including the data determining all triple parities. On this part of the arithmetic coset, left multiplication by $H$ interchanges the two values of the last parity. The three individual trace changes at bit $k$ can depend on the source matrix. After fixing the last parity, the three even-sum adjustments translate the proper bits at $k$ independently and preserve that parity. Use those translations first, then prescribe higher bits on the proper factors and finally the last higher bits. The same weighted point estimate proves the assertion on counts.

### From six and seven positions to all sizes

At $k=6$ take all ten choices of $p,r$ with $j$ **between** $a,b$. At $k=7$ take all 120 choices of this pair and a triple $a,b,j$ with $j$ **outside** the interval, $a<b$. In each case the unused indices fill the middle of the word. The [binary elimination](transitive.py) gives ranks six and sixteen respectively. Restricting the columns to triples containing $z$ gives four and nine. At seven the tests annihilate (1). The dimension of the space (1) on $k$ labels is $\binom{k-1}2+k-3=\binom k2-2$, by choosing the values at the endpoints with at least one mark between, and the $k-2$ possible middle values, allowing a common additive constant. These are the only redundancies, by considering the endpoints $1,k$ first. Thus the sixteen independent equations give exactly (1) at seven.

With more marks the test is unchanged on every seven-set containing $z$, since further indices can be inserted into the middle of the word. If all tests vanish, on each seven-set containing $1,z$ choose $Z_j=t_{1jz}$ for its interior indices. Given any two possible middle marks for a common pair of ends, those six or fewer positions including $1,z$ fit into one such seven-set. Thus the same $Z_j$ work globally.

For the fraction statements, all triple parities are asymptotically uniform at fixed orientation by [the lower-bit realization argument](freedom.md#prescribing-the-data). For a fixed line, each new triple bit is adjusted by the commutator of its two star generators, independently of the other triples. For all marks varying one can also apply this argument successively to each new mark. The required signs are uniform at each stage by the independent inertia signs, with relative errors going to zero uniformly in the earlier choices. At $k\ge7$, given compatible data on the first $k-1$ marks, one has fixed $Z_2,\ldots,Z_{k-2}$ up to translation. The new data in (1) have at most $k-1$ free bits from $Y_{ik}$ and $Z_{k-1}$. Subtract from $\binom{k-1}2$ and use the ranks above for six. This proves all stated proportions.

## The exact star generators are available

One needs control beyond the precision used for [the leading term](higher.md). Here is why actual geometric words on the fixed line may be taken to be the interval words. Use all the finite covers of [that calculation](higher.md#simultaneous-matrices-at-level-four) at the required finite level. Include the fixed factors when taking the full ordered configuration. In characteristic zero the geometric image $H_0$ of the punctured line moving $z$ is generated by its $k-1$ pure star twists. This follows either from the punctured plane or by forgetting the last point. With the marks ordered as above the generators are
$$
                 X_i=I+2v_i v_i^*,\qquad
                 v_i=\gamma_i+\cdots+\gamma_n,\qquad
                 v_i^*=\langle v_i,\cdot\rangle ,
$$
on each factor containing $i,z$ with indices interpreted in the corresponding subsequence of $n+1$ marks. They are identity elsewhere.

To compare in characteristic $p_0$ lift the fixed anchors and a geometric base label to the [strict henselization](https://stacks.math.columbia.edu/tag/0ASK) of $\mathbb Z_{(p_0)}$, a discrete valuation ring with residue field $\overline{\mathbb F}_{p_0}$. On this base the punctures remain disjoint. The generic fiber surjects on the fundamental group of the open line over the ring by [normality](https://stacks.math.columbia.edu/tag/0BQM). By the [fundamental group sequence](https://stacks.math.columbia.edu/tag/0BTX) the generic group is generated by its geometric subgroup and the lift from the base field given by the chosen section. The latter maps trivially on the open line over the ring because the section extends to the strictly henselian base. Thus the geometric special image lies in $H_0$. Use the same section to compare the fibers, then a path in the ordered configuration to the real chamber in characteristic zero. Moving the fixed punctures along this path identifies the line images by the punctured-plane fibration. The same path is used for the arithmetic element on the full configuration.

Now $H_0$ is a finite 2-group generated by $k-1$ elements, with independent signs of the $k-1$ moving square roots. The special geometric image realizes every such sign vector by the simple collisions. Any proper subgroup of $H_0$ lies in an index-two subgroup and every index-two character factors through these signs since the chosen generators map to a basis. This gives equality, as required. This step concerns the image on the stated covers only.

## A simultaneous arithmetic reference modulo sixteen

Lift the arithmetic element on the full configuration as in [the five-row proof](five.md#one-arithmetic-action-on-sixteen-curves). The coefficients act by a common $\sigma$. Use the real chamber in increasing order with coordinates
$$
          a_1=0,\quad a_k=1,\quad
          a_j=\prod_{\ell=j}^{k-1} t_\ell^2 \quad(1<j<k)
$$
at small positive parameters, and fix compatible roots of the parameters. The coefficient action fixes the chosen square roots of all increasing differences, since they are monomials times units of leading coefficient one. The simultaneous point on torsion can be evaluated in **different orders of taking the limits** on different factors. Indeed as in [the separating comparison](five.md#a-coefficient-lift-near-a-separating-node) the finite cover becomes trivial on a punctured polydisc after common power substitutions. Its branches then have convergent Laurent expansions after clearing poles, so the same positive branch and coefficient action occur in each iterated expansion.

For each factor of size $s$ split off the first three roots by taking the parameter at the index of the third root to zero first, when $s\ge5$. In the inner chart the remaining factors give a twist of sign $(-1)^{s-3}$ times a square, since the remaining roots are positive monomial squares. The outer monic polynomial of size $s-2$ replaces the three colliding factors by $x$. More explicitly after $x=t^2X$, divide the inner $y$ by $t^3$ and the outer $y$ by $x$, where $t$ is this parameter. The local equation and separating specialization are exactly those in [the two-component calculation](five.md#a-coefficient-lift-near-a-separating-node). On the outer component the first interval is the orthogonal projection $\gamma_3+\gamma_1$ and all later intervals are unchanged. Repeat, stopping at a cubic or quartic. All final small Legendre parameters have positive leading coefficient one by the difference formulas. The Tate computation there shows that in the split pairs
$$
    (\gamma_1+\gamma_3+\cdots+\gamma_{2j-1},\gamma_{2j}),
               \qquad 1\le j\le\lfloor(s-1)/2\rfloor ,
$$
the coefficient reference $F^0_S$ has blocks modulo sixteen equal to
$(-1)^s\left(\begin{smallmatrix}q&b_j\\0&1\end{smallmatrix}\right)$,
with $8\mid b_j$. The value of $b_j$ will drop out. Let $C_S$ denote complex conjugation in this chamber. Thus
$$
      F^0_S\equiv(-1)^s\frac{q+1}{2}I+\frac{1-q}{2}C_S
                         +8 D_S \pmod{16},                           \tag{3}
$$
where $D_S$ modulo two is symplectic Lie, since the only remaining entries in the split pairs are upper off-diagonal. In particular $F^0_S\equiv C_S\bmod4$. All triple parities of this reference as read by the row formula are $g=(q+1)/4\bmod2$ since a cubic has trace $-q-1\bmod16$. The actual arithmetic tuple is $K F^0$ with $K$ a simultaneous geometric word with **even** winding on every pair.

## Computing the change at the next bit

Let $V$ have columns $v_i$ for all anchors of the factor. Denote by $V^*$ the matrix of their pairing rows. Use $e_i$ for coordinate vectors and $e_z=0$. The directions of the full twists are $V(e_i-e_l)$ for their two endpoints. By telescoping the interval pairing and using $C_S\gamma_i=(-1)^{s-i}\gamma_i$ one gets
$$
 J=V^*V,\quad J_{il}=\operatorname{sgn}(l-i),\qquad
 P_S=V^* C_S V=-\mathbf1\mathbf1^t+
                       \operatorname{diag}((-1)^{n-i}),               \tag{4}
$$
with $i$ here the rank in the subsequence, $n=s-1$. The restrictions of $J$ to any common indices are literally identical.

Write $H_S=I+2^c L_S$. There is an integer coefficient matrix $M$ on the active indices $T\setminus z$, the same for all four factors, with $L_S=V M V^*$, padding by zeros. Indeed expand the word formally using $(V B V^*)(V D V^*)=V B J D V^*$ and an adjoined identity. The identity for a commutator minus one in [the bracket proof](higher.md#the-bracket-calculation) gives divisibility by $2^c$ already in these coefficients. The same leading and next-order calculation in this algebra gives
$$
     M\equiv u e_j^t+e_j u^t\pmod4,\qquad u\equiv e_a+e_b\pmod2.        \tag{5}
$$
Explicitly, the first bracket has symmetric coefficients modulo four, reducing to $e_a e_b^t+e_b e_a^t$ modulo two. At the last step with new index $j$ and preceding coefficient matrix $M'$ take $u=M'J e_j$ modulo four. The inverse-factor correction vanishes because $e_j^t J M' J e_j$ is even. This also proves the induction for (5) when the star directions are dependent. Every diagonal coefficient of $M$ vanishes modulo four and the sum of its entries is zero modulo four.

### Reference contribution

One needs $\sum_S\operatorname{tr}(L_S F_S)$ modulo sixteen. In (3) the scalar contributions cancel between sizes since $\operatorname{tr}L_S$ is the same on all four factors. The terms $8D_S$ contribute zero by the trace pairing of a Lie bracket with a symplectic Lie element modulo two, as in [the precision argument](five.md#precision-of-the-last-two-operations). On the active indices the sum of the four $P_S$ is $-4\mathbf1\mathbf1^t$ plus a diagonal multiple of four. An inserted index later than the diagonal position cancels its alternating signs. By (5) contraction with $M$ gives zero modulo sixteen. Thus the total reference contribution vanishes.

### Geometric increments

It suffices to examine individual squares of pair twists and commutators of two twists. These normally generate the sign kernel. For $I+4Z$ such a generator the increment in the sum modulo sixteen is
$$
                    4\sum_S\operatorname{tr}(L_S Z_S C_S)
                       =4\sum_S\operatorname{tr}(M J N_S P_S)        \tag{6}
$$
where $Z_S=V N_S V^*$. Products add because $4^2=16$. The contraction is even on each factor since $Z_S$ is symplectic Lie modulo four and $L_S$ modulo two is a bracket. In fact changing $Z_S$ by any even difference between such matrices does not affect (6). Half the difference is symplectic Lie modulo two. This disposes of all conjugations since geometric matrices are identity modulo two. It also allows using any representative for the same reduction modulo two. For $M$ we may use
$$
           M_0=(e_a+e_b)e_j^t+e_j(e_a+e_b)^t
$$
in (6), since $(M-M_0)/2$ is alternating modulo two by (5) and $J N_S P_S$ is symmetric there.

A square on $i,l$ has $N_S=d d^t$ with $d=e_i-e_l$, or zero if the endpoints are absent. A commutator on disjoint pairs contributes nothing since the directions have even pairing. A commutator with three endpoints has $N_S$ modulo two the adjacency matrix of the triangle on these three, dropping the row and column at $z$ if present. Indeed the two directions have odd pairing and the bracket of their transvections gives this matrix. Use the integral representative $d f^t+f d^t$, with $d,f$ the coordinate differences from any one common endpoint to the other two. It gives a symplectic Lie element. Missing endpoints again give zero. To read the coefficient of each generator in $\Lambda$, sum the contractions on the right of (6), divide by two and reduce modulo two.

### Which endpoints contribute?

Here are details of the contraction. Write $h=e_a+e_b$, so $M_0\mathbf1=h$ modulo two.

* Without $p,r$ among the endpoints the sum vanishes by (4), since the restricted sum of $P_S$ is divisible by four.
* With $p$ alone among the two omitted anchors, sum over $T+p,T+p+r$. On the common indices the sum of $P_S$ divided by two reduces to $\mathbf1\mathbf1^t+\operatorname{diag}([i>r])$. In the other factors $N_S=0$. Use $J=I+\mathbf1\mathbf1^t$ modulo two. Squares contribute zero, since the support includes $p$ and the only possible other index has zero diagonal in $M_0$. A triangle $p,u,z$ contributes $h_u+[u>r]h_u=[u<r]h_u$. For a triangle $p,u,v$ not involving $z$, $N_S$ has zero row sums modulo two. Only the diagonal term remains, giving $(M_0)_{uv}([u>r]+[v>r])$. Thus $p,u,j$ for $u=a,b$ contributes $[r\mid u,j]$. Exchange $p,r$ for the other case.
* With both $p,r$ only the full factor occurs. A square on $p,r$ vanishes as their rows of $P_S$ agree on the active columns. For a triangle $p,r,z$ use $d=e_p,f=e_r$. On active columns $N_S P_S$ has constant column $-(e_p+e_r)$. Contracting gives $-\mathbf1^t M_0 J(e_p+e_r)$, which divided by two has parity $[a\mid p,r]+[b\mid p,r]$. For $p,r,u$ with $u\ne z$, use $d=e_p-e_u,f=e_r-e_u$. On active columns $N_S P_S$ has at most the column at $u$, equal up to sign to $e_p+e_r-2e_u$. For each $v\ne u$ active, the $v$ entry after applying $J$ and dividing by two is odd exactly when $v$ is between $p,r$. This gives $\sum_v(M_0)_{uv}[v\mid p,r]$.

These are precisely the coefficients in (2). To finish, in any triple the parity change under $I+4Z$ is $\operatorname{tr}(ZF^0)/2\bmod2$. For a pair of twists sharing an endpoint it is one just on the triple of their endpoints. On that factor $Z\equiv I\bmod2$, $\operatorname{tr}Z\equiv0\bmod4$ by determinant one, and $\operatorname{tr}((F^0-I)/2)$ is odd. For a square it is one just on triples with the squared pair as the outer two marks. This follows by pairing its interval sum against conjugation, giving zero on either adjacent interval and $\pm2$ on their sum. Conjugation of the generators does not change these parity increments, by the same even-difference argument and the tracelessness of a symplectic Lie element modulo two. Finally (2) annihilates every function of the two outer marks alone, including constants, checked on the 30 possible orders in [the replay](transitive.py). Thus it ignores the reference triple bits and all square increments. This proves (2) and completes the proof.
