# How much can fixed binary precision force?

There is a converse to the [cycle congruence](cycles.md). It concerns low bits of the **counts** for triples and quadruples, with all the row signs specified. It does not assign the exact counts. The distinction matters for the [pruning question](../joint-search/peeling.md).

## Results

Fix $k\ge4$ and $m\ge2$. Over every sufficiently large finite field $q\equiv3\bmod4$, prescribe on $k$ distinct finite labels

* an arbitrary labeled tournament,
* all restored triple intersections $N(T)$ modulo $2^{m+1}$, arbitrarily,
* all restored four-row intersections $N(B)$ modulo $2^m$.

These data occur **if and only if** the quadruples satisfy [four-row parity](chords.md) and [the cycle tests](cycles.md#use-as-a-binary-test). This accounts for every restriction at this precision, including any nonlinear ones. Only the second bit of critical quadruples needs the cycle tests. In particular no higher bit is forced, and in a transitive tournament all bits above parity can be prescribed independently.

A second result allows **any three distinct rows to be held fixed**, uniformly in their labels. For a fourth row $z$, prescribe its three signs, the three new triple residues modulo $2^{m+1}$, and the four-row residue modulo $2^m$. Only four-row parity is required here. Every admissible prescription occurs
$$
        \frac{q+1}{2^{4m+5}}\left(1+O(2^{12m}/\sqrt q)\right)     \tag{1}
$$
times, for sufficiently large $q$ compared with $2^{24m}$. Explicit bounds below also cover growing $m$. This is a statement about the same extension lists used in the search, reduced to finite binary precision.

### An implication for pruning

Even a high minimum degree and a fixed sign split cannot enforce exact balance by congruences at these precisions. Use the [same ordered anchors](../joint-search/peeling.md) $0,1$. Define a graph by fixing the five other signs and the residues of the four triple counts and the four-way count, subject to parity. Both sides are nonempty for large $q$ by the first result and square-affine normalization. Take all left labels consistent with their own two signs and triple residue, and likewise on the right. Every vertex has the degree (1), up to the stated error, by applying the second result in each direction. This applies even to noncentral profiles, for example a transitive pattern with odd triple counts when $32\mid q+1$. These graphs are dense for fixed $m$. Their exact refinements can be sparse.

## A common finite-field argument

### A line in the configuration space

For the first result use $a_i(t)=b_i t+b_i^2$ with distinct slopes $b_i$ having all sums $b_i+b_j$ for $i<j$ distinct. Choose greedily, at each step avoiding earlier slopes and values $b_j+b_l-b_i$ from earlier choices. The condition $q>k+k^3$ suffices. Thus each pair collides once, at a different finite parameter. For the second result hold the three anchors fixed and set $z=t$. Only the three pairs incident with $z$ collide. In both cases omit the collisions and infinity. Write $h$ for the number of moving pairs, $d=h+1$ for the number of omitted points and $f$ for the number of moving triples and quadruples together. These are
$$
 (h,f)=\left(\binom{k}{2},\binom{k}{3}+\binom{k}{4}\right)
     \quad\text{or}\quad(3,4).
$$

Over the open line take the joint splitting field of all moving square roots of pair differences and the torsion of order $2^b$, $b=m+4$, for one Legendre parameter for each moving triple and quadruple. Use the [increasing cross-ratios](cycles.md#the-relation), appending infinity to triples. No torsion of a fixed factor is needed. This cover is finite étale there. The Galois group is a 2-group since all Legendre two-torsion is rational and reduction from level $2^b$ to level two has 2-group kernel. In particular all ramification is tame. The geometric group $G$ has
$$
                  |G|\le D=2^{h+3(b-1)f}.
$$
Indeed the determinants on each torsion factor are cyclotomic, hence geometrically one. At each doubling of the modulus the kernel in determinant one has at most eight elements, from the trace-zero condition on the next matrix bit.

### From the Frobenius coset to actual points

Let $\mathcal F$ be the coset above the $q$-power map on constants. For any conjugation-invariant subset $U\subset\mathcal F$ the number of good rational parameters with Frobenius in $U$ differs from $(q+1)|U|/|G|$ by at most
$$
        \frac{|U|}{|G|}\left((2+dD)\sqrt q+dD\right).      \tag{2}
$$
Indeed [Kosters, Corollary 1](https://hrcak.srce.hr/file/274189#page=4) bounds the error for the weighted count for one element by $2g\sqrt q/|G|$, where $g$ is the genus of a geometric component. Removing the $d$ places costs at most $d$ per element. On the open line the weights sum to the ordinary indicator for a conjugation-invariant subset, since they are uniform on each Frobenius conjugacy class. [Tame Riemann–Hurwitz](https://stacks.math.columbia.edu/tag/0C1B) gives $2g\le 2+d|G|$. This proves (2). In particular assume
$$
             q+1>(2+dD)\sqrt q+dD.                         \tag{3}
$$
Then every member of the coset occurs up to conjugation. This permits using identities of the actual counts for any intermediate element of $\mathcal F$.

On a factor write $F=I+2A$ for such an element. Its determinant is $q$ and $\delta=\det(I-F)=1+q-\operatorname{tr}F$ modulo $2^b$. Modulo two,
$$
           \operatorname{tr}A=1,\qquad
           \det A=[\text{critical}].
$$
The first assertion follows by expanding $\det F$ modulo four. For the second, $\det A=\delta/4$. The [root corrections](../joint-search/arithmetic.md#the-parameters-of-the-curves) in $W=D_0+\tau(\delta-n)$ are $\pm4$ on critical factors and zero otherwise, with $n=q+1$. Also $W_T=8N(T)-n$ and $W_B=16N(B)-8\sum_{T\subset B,\ |T|=3}N(T)+3n$. Thus $\delta\equiv D_0\bmod8$ in either case. The signs of the twists $\tau$ depend only on the tournament. Once these signs are fixed, the triple counts are read modulo $2^{m+1}$ and then the quadruple counts modulo $2^m$ from the traces. In particular a trace change of valuation $j$ on a single triple changes its count at bit $j-3$ (units bit zero), and on a quadruple at bit $j-4$ if its triple data stay fixed.

### Local operations

Use a generator of geometric tame inertia at each collision. It reverses the corresponding square-root sign only. On a Legendre factor it acts trivially unless **both** colliding labels belong to that factor. When they do, the parameter goes to $0,1$ or $\infty$ with local degree one. Opposite edges of a four-set have the same cusp. Any two incident edges give different cusps.

For a local calculation we may permute the four marks to make two incident edges correspond to $0,1$. The six parameter changes are generated by $u\mapsto1-u$ and $u\mapsto1/u$. In the Legendre equation these give quadratic twists by $-1$ and $u$, respectively, by the linear changes of variable. Thus on geometric inertia one can change the basis and introduce scalar signs, invisible to commutators. On arithmetic elements a scalar sign changes a trace difference at most by sign and leaves the test via $\det A$ unchanged, since $\operatorname{tr}A=1$ modulo two.

For the two chosen edges we can now use, up to scalar signs, a common basis with
$$
   X=I+2r E_{12},\qquad Y=I-2s E_{21},\qquad r,s\text{ odd}.
$$
Here $E_{ij}$ are matrix units. To justify this in positive characteristic work locally over an algebraically closed residue field. At either cusp $j$ has a pole of order two and $c_4=16(1-u+u^2)$ is a unit. The reduction is split multiplicative. [Tate uniformization](https://people.math.harvard.edu/~ctm/home/text/others/tate/tate-unif/tate-unif.pdf#page=5) gives a transvection of strength twice a unit, since the Tate parameter has valuation two and its unit part has every $2$-power root. The primitive fixed directions are distinct modulo two. On a Tate curve the nontrivial two-torsion in the multiplicative subgroup reduces to the nonidentity smooth two-torsion point. At zero this is the surviving root $1$ and at one it is the surviving root $0$. The other two roots coalesce at the node. Transport does not change these identifications since the three sections are rational. Use the two directions as basis. The third cusp has the third direction, by permuting the roots. Opposite edges give equal directions modulo two.

### Three commutator calculations

For $H=I+2^aB$ of determinant one, $a\ge2$, the difference $\operatorname{tr}(HF)-\operatorname{tr}F$ satisfies
$$
        2^a\operatorname{tr}B+2^{a+1}\operatorname{tr}(BA)
                 \equiv 2^{a+1}\operatorname{tr}(BA)\pmod{2^{a+2}}.     \tag{4}
$$
Indeed $\operatorname{tr}B=-2^a\det B$ to the required precision. Squaring $H$ raises $a$ by one and keeps the same $B$ modulo two. We use (4) only when $a+2\le b$.

For $[X,Y]=XYX^{-1}Y^{-1}$ one computes
$$
 C=[X,Y]=\begin{pmatrix}
  1-4rs+16r^2s^2 & 8r^2s\\
  8rs^2 & 1+4rs
 \end{pmatrix}.
$$
This has $a=2$, $B=I$ modulo two. For a third inertia $Z$, strip off a scalar sign and write $Z=I+2R$ with $R$ modulo two one of the three nilpotents
$$
         E_{12},\quad E_{21},\quad I+E_{12}+E_{21}.
$$
These are the rank-one square-zero matrices in the three directions. Then
$$
       [C,Z]\equiv I+16(I+R)\pmod{32}.
$$
Indeed modulo 16, $C$ is scalar plus $8\left(\begin{smallmatrix}0&1\\1&1\end{smallmatrix}\right)$. Use $[C,Z]-I=(CZ-ZC)C^{-1}Z^{-1}$ and substitute the three matrices. Similarly
$$
        [[C,Z],V]\equiv I+32I\pmod{64}
$$
for an inertia $V$ in either of the other two directions, because distinct such nilpotents have bracket $I$ modulo two.

The trace test for the middle commutator is especially simple. In a basis beginning with the direction of $R$, the value $\operatorname{tr}((I+R)A)$ is one plus the lower-left entry of $A$, modulo two. Hence this operation changes the trace at bit five exactly when that direction is an eigenline of $A$ modulo two. Critical $A$ has no eigenline, by its characteristic polynomial. Noncritical $A$ has two eigenlines.

## Prescribing the data

The operations below multiply an element of $\mathcal F$ on the left by elements of $G$. Each nested commutator is trivial on any factor missing any of its participating edges, since at least one argument is identity there. All commutators preserve the signs.

1. Set the pair signs one at a time by the collision generators.
2. For each moving triple $T$, choose two incident moving edges covering it. The word $C$ on them affects only that triple and possibly quadruples containing it. By (4) its powers with exponents $1,2,4,\dots$ set successive bits of the triple count. Start by setting the three low bits of every moving triple.
3. On a noncritical moving quartet use three moving edges covering it to make $[C,Z]$ with the last direction an eigenline. On the full line we may use the three edges of a star with any center in the quartet. With three anchors fixed use the star at $z$. Its three edges give all three directions. Choosing the last edge this way is independent of the basis chosen for the other two. In fact the directions are the three labeled torsion sections, and a twist or basis change preserves the eigenline test. This word changes bit one of that quadruple count alone among the counts, by (4).
4. For a transitive moving triple $T$ use $C^4$ on its two chosen edges. It changes bit two of the triple count and changes the trace at bit five on **every** critical quartet containing $T$. On $T$ choose a second operation $[C,Z]$ with $Z$ one of the same two edges whose direction is an eigenline. They have different directions and two of three are eigenlines. This restores bit two of the triple count. Its trace effect on each critical quartet is zero modulo 64. Thus the net change of bit one on the critical quartets is exactly the incidence vector of $T$. Here the triple terms in the formula for $16N(B)$ are unchanged modulo 64. Any effect on noncritical quartets can be repaired by step 3.
5. Set all remaining triple bits by powers of $C$ with exponents $8,16,\dots$. These do not affect the data through bit one of quadruples. Finally use $[[C,Z],V]$ on each moving quartet independently, with a three-edge star and $V$ one of its first two edges. It changes the trace at bit six, and successive squares set all quadruple bits starting at bit two. Omit this last operation when $m=2$.

For the first result, consider the binary matrix with critical finite quartets as rows, transitive triples as columns and entries given by containment. Step 4 supplies its column space. Its orthogonal complement consists precisely of the families in the [cycle tests](cycles.md#use-as-a-binary-test). For two prescriptions agreeing on signs and the low three triple bits, the difference in each test is 32 times the corresponding sum of bit differences modulo 64. Thus the possible second bits fill the entire allowed affine space. All other steps are unrestricted once parity holds. This proves the first result.

For the fixed anchors, a critical quartet contains three transitive triples, at least two of them moving. Step 4 therefore supplies the single required bit. For (1) we also need equal sizes of the parts of $\mathcal F$ giving each prescription. At each sign or triple step left multiplication interchanges the two choices at the current bit while fixing prior data. The operation on the second bit is likewise reversible. Where the choice of word involves eigenlines, first partition the current part by all matrices modulo four. All the commutators used here are identity modulo four, so the same choice works throughout each piece and its inverse interchanges the two choices back. Higher bits use the same argument. The parity rule leaves $3+3(m+1)+(m-1)=4m+5$ free bits, so each prescription has proportion $2^{-4m-5}$. Apply (2) with $d=4$ and $D=2^{12m+39}$ to obtain (1).

The bound (3) is sufficient and deliberately coarse. In particular it gives the relative asymptotic uniformly for $m\le(1/24-\epsilon)\log_2 q$ with any fixed $0<\epsilon<1/24$, as $q$ grows. It gives no estimate near the precision needed to recover exact traces from the Hasse interval.
