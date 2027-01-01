# The transitive seventh parity on separable profiles

Use any six distinct fixed finite anchors and one moving label in a specified position $z$ of a transitive tournament on seven marks. Suppose all triple parities have the form $t_{ijk}=u_{ik}+v_j$, with $i<j<k$. This is the case where the single commutators covering all but two positions give no freedom. Nevertheless, **both final parities occur** given any attainable proper counts at fixed finite binary precision, uniformly for all sufficiently large $q\equiv3\bmod4$. Each parity has conditional proportion at least
$$
                         31/64-o(1).
$$
Combined with the single-commutator theorem outside the separable locus, this covers every transitive profile. The estimate here does not assert exact asymptotic equality.

The key is to multiply two length-three words, then compare their separate and joint effects. The individual responses may depend on the actual Frobenius. Their mixed difference only sees the tournament.

## A pair that suffices for existence

Index the other six marks $1,\ldots,6$ in cyclic order starting just after $z$ in the transitive order. Use the inertia generators $X_i$ of [higher.md](higher.md). Take
$$
        U=[[X_1,X_4],X_2],\qquad V=[[X_3,X_6],X_5].
$$
Each word uses a crossing of two pairs. The pair of first inputs separates $z$ from the last input in cyclic order. The two first-input pairs $14$ and $36$ also cross. For the four effects of doing neither, either or both, one obtains a mixed change of one in the last parity even after repairing the proper counts. Thus both values have to occur. The full family of twenty words gives the quantitative bound below.

## The twenty words

Return to the original increasing order. For every three-element set $I$ of anchors write $a$ for the mark opposite $z$ in the cyclic order of $\{z\}\cup I$, and $E_I=\{b,c\}=I\setminus\{a\}$. Write
$$
      U_I=[[X_b,X_c],X_a]=1+8L_I .
$$
The word acts only on supersets of $\{z\}\cup I$. Its trace increment is zero modulo 64 on every factor by [higher.md, (1)](higher.md#the-bracket-calculation). Indeed complex conjugation gives $A=(F-1)/2\bmod2$ with $A^2=A$, and the test there is one plus the crossing bit of $E_I$ with $\{z,a\}$.

Use binary endpoint coordinates as in [the six-row proof](sixlaw.md). On a containing factor put $x_I=e_b+e_c$, $y_I=e_z+e_a$. The leading bracket is
$$
                         L_I=x_I\vee y_I\bmod2,
$$
with $x\vee y=x y^*+y x^*$ for the symplectic pairing. The following mixed trace increment is therefore a multiple of 128 on every factor:
$$
       \operatorname{tr}((U_I-1)(U_J-1)F)
                    =64\operatorname{tr}(L_I L_J F).
$$
Indeed the leading bracket is alternating against a symplectic Lie element. To compute the quotient modulo two, we may replace both $L$'s by the displayed expressions formed with any integral lifts in the symplectic lattice. Each $L$ lies in the symplectic Lie algebra modulo four, so a replacement costs twice a symplectic Lie element paired with an alternating one. With this replacement, for $x,y$ from $I$ and $x',y'$ from $J$ the quotient equals
$$
  \langle x,x'\rangle\langle y,y'\rangle+
  \langle x,y'\rangle\langle y,x'\rangle+
       \operatorname{tr}\big((x\vee y)(x'\vee y')A\big)\pmod2 .           \tag{1}
$$
The first two terms come from half the trace of the product of the two Lie elements.

Let $B_{IJ}$ be the sum of (1) over all containing subsets. It is symmetric with zero diagonal. Its entries have the following simple description.

* For disjoint $I,J$ the only common endpoint is $z$ and only the full factor contributes. The first two terms vanish, and the last one is $\langle x',Ax\rangle$, the crossing bit of $E_I,E_J$.
* If $I,J$ have just one common anchor $r$, let $p$ be the omitted anchor. The two containing factors cancel except for the change of the diagonal in $\langle u,A v\rangle$. This change has entries $[i<p]$ by the [endpoint formula](sixlaw.md#discarding-fourth-and-higher-commutators). In expanding the final trace, the coefficient at endpoint $i$ is the dot product of row $i$ of $xy^t+yx^t$ with row $i$ of $x'y'^t+y'x'^t$. Only the two common endpoints $z,r$ can contribute. Each has coefficient one exactly if $r\in E_I\cap E_J$. Thus $B_{IJ}=1$ exactly if this holds and $p$ is between $z,r$.
* When at least two anchors are common, (1) is affine in the membership bits of at least two omitted marks, so the sum vanishes.

These formulas give rank ten at every position $z$ by binary elimination in `sevenlaw_check.py`. In particular the disjoint pair given above has $B_{IJ}=1$.

## Fixing all proper data

Use the [simultaneous torsion cover](higher.md) at level 256 or higher. Take $q$ large enough for every coset member to be realized up to conjugacy, so all count laws apply to intermediate elements. Fix any attainable proper traces modulo 256 and the signs. This corresponds by the transitive count identity to the proper counts modulo $2^{8-s}$ at size $s$. It suffices to analyze each such part of the coset.

For a starting element $F$ and a binary vector $w$ of length twenty, apply the product $U(w)$ of the selected $U_I$ in a fixed order. All triple data are unchanged. The resulting trace deficits on larger factors are multiples of 64, with their coefficients at 64 linear in $w$ by (1). Products of three increments vanish modulo 256. Choose the following repairs once per moving subset, using [higher.md](higher.md#the-bracket-calculation).

* On each quartet use the **square** of a length-three word with non-opposite last mark. Its increment is 64 modulo 128 there and on every superset. Squaring does double the trace increment at this precision, since the quadratic term is zero by the alternating trace test.
* On each quintet use a length-four word with crossing first pair and last spoke. Its increment is again 64 modulo 128 there and on every superset.
* On each sextet use a length-five word with crossing first pair and last spoke. Its increment is 128 modulo 256 there and on the full set.

These operators start at level 16 or higher and their leading matrices at level 16 are alternating. Thus their mixed trace increments against any $U_I$ vanish modulo 256. The same holds between any two repairs, by valuation alone. Their trace increments at this precision add and remain unchanged throughout this construction. Each repair acts only on its supersets.

First restore quartet and quintet traces through modulus 128 in increasing size order. The exponents used here are bits linear in $w$ because the leading changes are linear and the repairs are triangular in the subsets. Next use the squares of those repairs to restore modulus 256. Every such square has increment 128 on all supersets and hence zero total increment, since there are evenly many supersets in seven positions.

All sextet trace deficits are now divisible by 128. Indeed every sextet still has the same triple profile, which is separable on that sextet. Thus its restored count has unchanged parity by [the six-row law](sixlaw.md#global-law-and-converse), and all smaller traces are restored. Use the sextet repairs to restore modulus 256, again without total trace effect.

Consequently for fixed $F$ the final parity is a binary polynomial in $w$ of degree at most two, with polar form exactly $B$. To see this even if a single raw change is only a multiple of 64, sum the traces after the first linear repairs. For each unit vector the sum change is divisible by 128 by the integral count identity. A selected repair at 64 has an even number of affected factors, hence its total change is also divisible by 128. Thus these repairs add only linear bits in the total, and later repairs do not change the total. The mixed terms are precisely (1).

## Counting

For fixed $w$ this repaired map permutes the finite part with the specified proper traces and signs. Indeed if two outputs agree, the two inputs differ by left multiplication by a tuple equal to identity modulo 16 with alternating leading matrix at 16. This follows by undoing the repairs and conjugating by $U(w)$, which is identity modulo two. Therefore their raw trace deficits under $U(w)$ coincide modulo 256 by the alternating trace test. Each repair also has identical increment at both inputs by valuation. Since we use the same deterministic repair order and decide from those deficits, the two sequences of repairs coincide. Undoing them and $U(w)$ proves injectivity.

For a binary quadratic polynomial with polar rank ten, the absolute average of its sign is at most $2^{-5}$. Squaring the average and differencing over a displacement gives zero unless the displacement belongs to the radical, which has proportion $2^{-10}$. Average first over $w$ at fixed $F$, then use the permutations to recover the original average over $F$. Each parity therefore has proportion at least $(1-2^{-5})/2=31/64$ in this part.

For finer proper data, each additional bit on a moving factor of size $s$ can be set in order of size by powers of a word with trace valuation $s+1$ (for triples use the two-spoke commutator of valuation three). Once targeting bits of the traces above modulus 256, these operations preserve every trace through that modulus. For transitive signs the leading valuation is the same on every containing factor, by the same crossing test. They interchange the choices at the new bit and fix earlier data. Thus each refinement has the same proportion. Coarser data follow by union, and the [finite-field estimate](freedom.md#from-the-frobenius-coset-to-actual-points) transfers the bound to actual labels with the stated error.
