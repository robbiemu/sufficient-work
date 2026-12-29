# Mixed trace increments in every dimension

This is the complement to the [single-word calculation](transitive.md) with its [arbitrary-position version](anyz.md). It treats exactly the exceptional triple profiles
$$
                   t_{ijh}=Y_{ih}+Z_j,\qquad i<j<h .
$$
Fix $k\ge7$, a transitive orientation on the $k$ positions, and an arbitrary moving position $z$. For any fixed anchors in the remaining $k-1$ positions and any attainable proper counts at fixed binary precision in this profile, **both parities of the last count occur** for all sufficiently large fields $q\equiv3\bmod4$, uniformly in the anchors and the prescription. Combined with the single-word case this leaves no forced seventh or later parity for any transitive tournament.

We use two groups of changes whose mixed trace sum has high binary rank. Proper counts cost fewer dimensions than that rank. This proves occurrence without claiming equal frequencies.

## Balanced lengths

Write $d=k-1$, $h=\lfloor d/2\rfloor$, $\ell=\lceil d/2\rceil$. Use the [exact simultaneous star generators](transitive.md#the-exact-star-generators-are-available) $X_i$ at $z$, allowing [internal positions](anyz.md). The leading calculation of [higher.md](higher.md) applies. Exact representatives will also be used for the next bit when a word omits two marks. The discussion applies to each length $a=h,\ell$. Its elementary words are left-nested commutators using distinct spokes on a set $I$ of $a$ anchors. Call their first pair $X$ and last anchor $j$. Use only words with
$$
                    c(X,\{j,z\})=[a=3] ,
$$
where $c$ is the crossing bit in cyclic order. On every containing factor the word is $1+2^a M$, with leading binary matrix
$$
           M=x\vee y,\qquad x=\mathbf1_X,\quad y=e_j+e_z,
$$
in endpoint coordinates. Elsewhere the word is identity. Its trace increment vanishes modulo $2^{a+3}$ by the leading bracket calculation.

Take the simultaneous cover at level $2^{k+1}$ or higher. We require $q$ large enough for every coset member to occur up to conjugation, as in [higher.md](higher.md#simultaneous-matrices-at-level-four). In particular we may use integral count identities at all intermediate elements. For fixed starting tuple $F$, write
$$
    \delta_S(H)=\operatorname{tr}((H_S-1)F_S),\qquad
    \Delta N(R)=-2^{-|R|}\sum_{S\subseteq R,\ |S|\ge3}\delta_S(H).
$$
It suffices to preserve every proper trace modulo $2^k$. In fact changes at the next bit of any moving proper trace can be repaired with a word having increment $2^k\bmod 2^{k+1}$ on that factor and every superset, hence zero total change at this precision. The same successive-square argument as in [higher.md](higher.md) subsequently restores any fixed higher proper precision. We only need to repair factors containing the support of an elementary word, so all such factors have size at least four.

## Many combinations preserve the proper traces

Form a binary coordinate space $V_a$ on the length-$a$ elementary words. Say a word realizes a vector of $V_a$ if it is identity modulo $2^a$ and its normalized leading matrices modulo two are the specified linear combination of the $M$'s on every factor. Products add these leading matrices. The coordinates may be redundant. We count dimensions in the coordinate space.

Let $W_a$ be the **span** of vectors realized by words preserving every proper trace modulo $2^k$ at $F$. Put
$$
 b=\min(k,2a+1),\qquad
 D_a=\sum_{s=a+4}^{b-1}\binom d{s-1} + 2d[b=k-1].
$$
We claim $\operatorname{codim}W_a\le D_a$.

For any two of our realizations, the trace changes add modulo $2^b$. Their cross term begins with $2^{2a}$ times the trace of an alternating leading matrix against a symplectic Lie element modulo two, hence vanishes. Alternation here means after multiplication by the symplectic form. Recall this is a property of the leading bracket. We may multiply any realization by repairs that start strictly deeper than $2^a$ without changing its coordinate vector.

First target proper traces through modulus $2^b$, in order of subset size. Maintain a subspace of vectors, with chosen realizations for a basis and arbitrary products giving all combinations. The additivity just proved preserves all previously attained trace congruences. At each moving subset of size $s<b$, after restoring smaller traces, the count identity guarantees divisibility of $\delta_S$ by $2^s$. Setting its bit $s$ to zero costs at most one linear condition. Once this bit is zero all higher bits on $S$ can be repaired locally to the desired precision. Use a length-$(s-1)$ star covering $S$ with nonzero leading trace test and take successive powers of two. It has trace valuation $s+1$ on every containing factor, independently of the transitive extension. Its successive squares double the leading increment. At first length three, the possible quadratic term is zero by the alternating trace test against itself.

There is no linear cost through $s=a+3$.

* No factors of size below $a+1$ change. The increments on sizes $a+1$ and $a+2$ are multiples of $2^{a+3}$, so start repairs on the first size with the **square** of the local word and on the second with the unsquared local word. Both repairs start at matrix depth $a+1$.
* On a subset of size $a+3$ every participating elementary word omits two marks. Its total change over subfactors is zero modulo $2^{a+4}$ by the single-word test, since the triple profile is separable there. This also holds for $a=3$ by the six-position test. The repairs just used have zero total change at this precision since the bit at $a+3$ is the same on every containing factor and there are evenly many within the subset. Trace additivity applies since $b\ge a+4$.

All repairs from size $a+3$ onward start deeper than $a$. Thus by proceeding through size $b-1$ we pay at most the binomial sum above. This proves the claim when $b=k$.

The other possibility is $k=2h+2$ and $a=h$, so $b=k-1$. Choose realizations of a basis after this first stage, and form products in a fixed order, selecting each basis element by a bit. On each of the $d$ moving sets $R$ of size $k-1$, the parity change in $N(R)$ is a polynomial of degree at most two in the selection bits. Indeed each single sum is divisible by $2^{k-1}$ by integrality, the cross terms are multiples of $2^{2h+1}=2^{k-1}$ by the alternating trace test, and triple products vanish modulo $2^k$ by $3h\ge k$.

Impose zero on the $d$ polynomials. The indicator of the solutions is their product after adding one to each. It is one at the origin and has binary multilinear degree at most $2d$. In $m$ variables a nonzero polynomial of degree $r$ in multilinear form has at least $2^{m-r}$ nonzero values. Fix the variables outside a degree-$r$ monomial arbitrarily and sum over that monomial's variables to obtain one in the binary field. Thus the solutions span a space of codimension at most $2d$ in the first-stage space.

For each solution restore the smaller traces from modulus $2^{k-1}$ to $2^k$. Powers of the same repairs give increment $2^{k-1}$ on every containing factor modulo $2^k$, hence preserve the parity just imposed on each $R$ by even multiplicity. With these smaller traces restored the parity implies that the trace on $R$ itself is unchanged modulo $2^k$. This proves the codimension claim in all cases.

## A pairing on the two groups of words

For a length-$h$ realization $U$ and a length-$\ell$ realization $V$, set
$$
 \mathcal B(U,V)=2^{-k}\sum_S
                \operatorname{tr}((U_S-1)(V_S-1)F_S)\bmod2.
$$
Each trace here is divisible by $2^k$ since $h+\ell=k-1$ and the two leading matrices have zero trace pairing modulo two. The value is bilinear in the two coordinate vectors. Indeed the normalized increments lie in the symplectic Lie algebra modulo four. Changing either by twice a Lie element has zero effect, again by the alternating trace test, so we may use arbitrary integral Lie lifts of their binary expressions.

Here is the pairing on two elementary words, with anchor sets $I,J$, first pairs $X,X'$, and active binary vectors $x,y,x',y'$ as above. On a containing factor, put $A=(F_S-1)/2\bmod2$. Taking the Lie lifts $x\vee y, x'\vee y'$ in the symplectic lattice, the contribution equals
$$
 \langle x,x'\rangle\langle y,y'\rangle+
 \langle x,y'\rangle\langle y,x'\rangle+
 \operatorname{tr}\big((x\vee y)(x'\vee y')A\big).
$$
The first two terms are half the trace of the product before reduction modulo two. Use the endpoint coordinates of [the six-row proof](sixlaw.md#discarding-fourth-and-higher-commutators). All ordinary pairings are binary dot products. The pairing against $A$ is represented by a matrix with off-diagonal entries $[i<j]$ and diagonal entries one plus the number of later marks.

* For disjoint $I,J$, the only common endpoint is $z$ and the only containing factor is the full set. The contribution is $\langle x',A x\rangle=c(X,X')$.
* For a single common anchor $r$, there is one omitted anchor $p$. The two containing factors cancel except for the change $[i<p]$ in the diagonal of the pairing against $A$. In the expanded trace the coefficient at position $i$ is the dot product of the two rows at $i$ of $xy^t+yx^t$ and $x'y'^t+y'x'^t$. Only $z,r$ can contribute. Each has coefficient one exactly if $r\in X\cap X'$. Thus the result is one precisely when this holds and $p$ is strictly between $r$ and $z$.
* Otherwise there are at least two omitted marks. The summand is affine in their inclusion bits, so summation gives zero.

## A triangular rank bound

Group rows by $I$ and columns by the complement of $J$ among the $d$ anchors. Both indices are $h$-sets. The only possible off-diagonal blocks replace one $r\in I$ by a $p$ strictly closer to $z$ in the linear order. Sorting by the sum of distances to $z$ gives a block triangular matrix, so its rank is at least the sum of its diagonal block ranks.

When $h\ge4$, the available first pairs on an anchor set $I$ span all even vectors on $I$. Indeed in cyclic order starting after $z$ the only forbidden pair consists of the two extremes, as every other pair admits a last anchor outside its interval. The remaining edges form a connected graph. The same holds on its complement $J$.

If $I$ occupies $r$ runs in the cyclic order on the anchors alone, then $J$ also has $r$ runs. The diagonal block, pairing complementary first pairs by crossing, has rank $r-1$. For an even vector on $I$ take cumulative sums at the marks of $J$. They are constant on each run of $J$, cyclically since the total is even. The differences across the intervening runs of $I$ are arbitrary subject only to zero sum, by choosing the parity in each such run. Pairing against all even vectors of $J$ removes exactly the common additive constant. This gives the stated rank.

Count the runs by a transition from $J$ into $I$ at a specified cyclic edge. Hence
$$
 \operatorname{rank}\mathcal B\ \ge\
 d\binom{d-2}{h-1}-\binom d h
     =\binom d h\frac{(h-1)(\ell-1)}{d-1}.
$$
This is strictly larger than $D_h+D_\ell$. Indeed by symmetry of the binomial coefficients this cost is at most $2\sum_{r=1}^{h-2}\binom d r$. For $d=2h$ each sum stops at $h-3$. For $d=2h+1$ the shorter length costs $\sum_{r=2}^{h-2}\binom d r+2d$ and the longer costs $\sum_{r=1}^{h-3}\binom d r$, using $\binom d{h-2}\ge d$. By successive ratios the upper bound divided by $\binom d h$ is at most
$$
 \frac{2(h+3)}5\,\frac{h(h-1)}{(h+1)(h+2)}
     < \frac{(h-1)^2}{2h-1}\le\frac{(h-1)(\ell-1)}{d-1}.
$$
The strict inequality reduces to $h^3+h-10>0$.

At $h=\ell=3$ there is no cost. Number the six anchors cyclically starting just after $z$. Take a first pair $14$ and last mark $2$, and a first pair $36$ and last mark $5$. The two active first pairs cross and give a nonzero entry. In fact at least ten complementary diagonal entries are one. For $1\in I$ and $6\in J$, only $I=\{1,2,3\}$ among the six choices fails to have crossing extreme pairs. Interchanging $I,J$ gives another five. Triangularity gives a nonsingular minor of size ten.

At $h=3,\ell=4$ the cost is $14$. For each triple $I$ the required first pair consists of its two extremes in the order starting after $z$. The complementary four-set gives all even vectors. The diagonal block has rank one whenever there is a complementary mark both between the extremes and outside them. Of the 35 triples, five are consecutive and five have both outermost positions. These are the only failures and the two lists do not intersect. Thus the rank is at least 25.

## Finishing the parity change

The two spans $W_h,W_\ell$ cannot be orthogonal since their codimensions sum to less than the rank. Therefore two **actual realizations** $U,V$ preserving every proper trace modulo $2^k$ have mixed bit one. Their product also preserves these traces at that precision, since every cross term is divisible by $2^k$. The final parity changes of $U,V,UV$ add to one by the count identity. One of them makes the required change. The higher repairs described at the start preserve it.

The [weighted finite-field estimate](freedom.md#from-the-frobenius-coset-to-actual-points) realizes both choices. This proves occurrence for every fixed precision, not a statement about exact lower counts. At any given fixed precision the cover degree is bounded in terms of $k$ and the precision alone, so both conditional proportions are bounded away from zero uniformly for sufficiently large fields.
