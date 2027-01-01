# Two bounds on ambiguity in a Paley core

Let $q\ge7$ be prime with $q\equiv3\pmod4$, let $\chi$ denote the quadratic character with $\chi(0)=0$, and put
$$
 g(v)=\chi(v)-[v=0],\qquad A_{rj}=g(j-r).
$$
The core is exact and dephased. All row and column indices lie in $\mathbb F_q$. The columns may arrive in any order. Two ordered lists of distinct rows can be matched by one column permutation exactly when their column sign patterns have the same multiplicities.

We first bound how many **already aligned labels** can admit a wrong match on one further row. We then characterize a family of seven-row ambiguities that moves several labels at once. Neither argument determines the worst-case number of rows needed to align the labels at general $q$.

## Aligned rows and collisions

Fix $t$ distinct rows, called anchors. Group the columns by their signs on these rows. A *collision* is an unordered pair in one group. Let $B$ be the largest integer congruent to $q$ modulo eight with $B\le 2\sqrt q+3$.

For any $M>0$ distinct collisions,
$$
 t+\frac{(t+1)^2}{q-t}\ \le\ B+\frac{q-B}{M}. \tag{1}
$$
In particular, $t\ge B+4$ gives more than half the columns in singleton groups, and $t\ge B+8$ gives more than three quarters. Indeed, take all collisions and use at most $2M$ nonsingleton columns. The claim is immediate if there are no collisions.

An extension histogram records the number of plus signs of a new row within each group. If two distinct unused labels $x,y$ have equal extension histograms, then
$$
 t+2+\frac{(t-1)^2}{q-t-2}
 \ \le\ B+\frac{4(q-B)}{q+1}. \tag{2}
$$
Here $t<q-2$. Thus any $B+2$ aligned anchors suffice for unique extension, since $4(q-B)/(q+1)<4$. Equivalently, if a matching of two row lists agrees with a map $r\mapsto ar+b$ with nonzero square $a$ on at least $B+2$ positions, it agrees everywhere. Undo this simultaneous symmetry on the second list and its columns, then apply (2) to any disputed label.

| $q$ | $B$ | Most anchors allowed by (2) for an ambiguous extension | Example $t$ | Maximum collisions from (1) | Guaranteed singleton columns |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 7 | 6 | 8 | 5 | 21 |
| 127 | 23 | 20 | 24 | 14 | 99 |

The bounds in the table need no search through panels. For instance, at $q=31$ the right side of (2) is $10$. Seven anchors give $9+36/22>10$. This rules out an eighth-row discrepancy once the first seven labels agree. Two competing panels may disagree on several earlier labels, so this does not recover the [full order-32 result](../h-circulant/permuted-core.md#eight-rows-determine-the-observed-labels-at-order-32).

### Proof

Two distinct columns have inner product $-1$, as do two distinct rows. For columns $a,b$, the sum of $\chi((a-r)(b-r))$ is $-1$ by changing variables to $(a-r)/(b-r)$ away from $b$. Replacing the two zeros by the contributions from $g$ gives cancelling terms since $\chi(-1)=-1$. The row calculation is the same. In particular each column has $(q-1)/2$ plus signs and two columns have $(q-3)/4$ common plus signs.

For four distinct columns $a,b,c,d$, their entrywise product has sum at most $B$. To see the analytic bound, set $u=1/(r-d)$ away from $d$. Then
$$
 \sum_r \chi\big((r-a)(r-b)(r-c)(r-d)\big)
 =-1+\sum_u\chi\big((1+(d-a)u)(1+(d-b)u)(1+(d-c)u)\big).
$$
The $-1$ removes $u=0$. The cubic has three distinct roots, so the curve with this cubic equal to the square of the other coordinate is nonsingular with one point at infinity. [Hasse's theorem, with proof in Sutherland, Theorem 8.3](https://math.mit.edu/classes/18.783/2019/LectureNotes8.pdf#page=1), bounds the last character sum in absolute value by $2\sqrt q$. Restoring the four diagonal entries costs at most four, giving the upper bound $2\sqrt q+3$.

For the congruence, let $w$ count rows with an odd number of plus signs among the four columns. Inclusion and exclusion for odd parity gives
$$
 w\equiv 4\frac{q-1}{2}-2\binom42\frac{q-3}{4}\equiv 0\pmod4,
$$
since triple and quadruple intersection coefficients are multiples of four. Hence the product sum $q-2w$ is congruent to $q$ modulo eight.

For the selected collisions $\{a_i,b_i\}$ write
$$
 S(r)=\sum_{i=1}^M A_{r a_i} A_{r b_i}.
$$
The first moment is $-M$. The second is at most $Mq+M(M-1)B$. Two disjoint pairs contribute at most $B$ by the quartic bound. Overlapping pairs contribute $-1$ since the repeated column squares to one. Every anchor gives $S(r)=M$. The other $q-t$ rows have total $-(t+1)M$, so Cauchy–Schwarz gives (1) after division by $M^2$.

If $x,y$ have identical extension histograms, pair the columns with signs $(+,-)$ to those with $(-,+)$ inside each group. This gives $M=(q+1)/4$ distinct collisions by the row inner product and equal row sums. Now $S(x)=S(y)=-M$. The remaining $q-t-2$ rows have total $-(t-1)M$. There must be at least one such row since $t=q-2$ would force $t=1$. Applying Cauchy–Schwarz again gives (2).

### Using the singleton columns

For small primes we may stop at $(q+1)/2$ anchors since two columns agree on at most $(q-1)/2$ rows. Use $t=\min(B+8,(q+1)/2)$, for example four rows at $q=7$. Given the panel labels, the observed singleton columns identify their own template labels. Any two template rows differ on $(q+1)/2$ columns, hence on more than $q/4$ identified columns. The [greedy split](../h-circulant/permuted-core.md#halving-collisions-without-knowing-the-correspondence) applied to the transposed template and restricted to these columns leaves at most three quarters of the unresolved row pairs per step by averaging. Reading $O(\log q)$ chosen whole columns then labels all rows. The known row order allows the same procedure on the original template to label all columns.

The extra work after identifying the singleton columns is $\widetilde O(q)$ in the [exact-real model](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex), using the circulant template for the block queries. Reading and grouping the initial panel can already cost $\Theta(q^{3/2})$, and this argument assumes its row labels are known. The square-root sufficient size does not give a near-linear way to start with both orders hidden.

## When two three-cycles admit a reflection

Suppose $3\mid q-1$. Choose $h$ of order three, $H=\{1,h,h^2\}$, $s,c\ne0$ and $c\notin H$. Consider the seven rows
$$
 0,\quad sh^i,\quad sch^i \qquad (i=0,1,2)
$$
with indices taken modulo three. Reflect both triples by $i\mapsto-i$, keeping row zero fixed. This fixes $0,s,sc$ and exchanges two pairs. No affine map can do this, since fixing $0,s$ forces the identity.

For a column $j$ define its signs and products by
$$
 A_i=g(j-sh^i),\qquad B_i=g(j-sch^i),\qquad
 P=\prod_i A_i,\quad Q=\prod_i B_i,\quad Z=g(j).
$$
Here $A_i,B_i$ refer only to these two triples. **The reflection is invisible under a column permutation if and only if**
$$
 \sum_j A_0(B_1-B_2)R=0
 \qquad\text{for }R=P,Q,Z,PQ,PZ,QZ,PQZ. \tag{3}
$$

Indeed $h$ is a square, so multiplying a column by $h$ rotates both triples and preserves $Z$. Every simultaneous rotation of a pattern has the same count. A constant triple together with any other triple is reflected within its rotation orbit. If both triples are nonconstant, each has one exceptional sign, equal to its product $P$ or $Q$. Let $d$ be the position of the exception in $B$ minus its position in $A$. The orbit is specified by $(P,Q,Z,d)$. Reflection sends $d$ to $-d$. Only the two cases $d=1,2$ need comparison.

To see why (3) makes exactly those comparisons, put
$$
 D=\sum_i A_i(B_{i+1}-B_{i-1}).
$$
This vanishes if one triple is constant or $d=0$. Otherwise it equals $4PQ$ for $d=1$ and $-4PQ$ for $d=2$, by expanding each triple about its repeated sign. Rotation gives $\sum_j DR=3\sum_j A_0(B_1-B_2)R$. The omitted test $R=1$ holds by the row inner products. The eight products including $1$ span all functions of $(P,Q,Z)$, since each point indicator is a product of three factors $(1\pm P)/2,(1\pm Q)/2,(1\pm Z)/2$. Thus the tests say precisely that the two counts agree in every bin.

### Examples and a failed reflection

The following vectors count **column orbits** for the two offsets, in lexicographic order of $(P,Q,Z)$ with $-1$ first. Each orbit here has three columns.

| $(q,h,s,c)$ | $d=1$ | $d=2$ |
| --- | --- | --- |
| $(31,5,1,21)$ | $(0,0,1,0,0,0,0,1)$ | $(0,0,1,0,0,0,0,1)$ |
| $(127,19,1,8)$ | $(0,1,2,0,2,2,2,1)$ | $(0,1,2,0,2,2,2,1)$ |
| $(127,19,-1,8)$ | $(1,2,2,2,0,2,1,0)$ | $(1,2,2,2,0,2,1,0)$ |
| $(31,5,1,2)$ | $(0,0,0,1,0,0,1,0)$ | $(2,0,1,0,1,0,0,0)$ |

For example, at $127$ the first positive triple is $(1,19,107)$ and the second is $(8,25,94)$. Each of the ten column orbits with offset one can be paired with an offset-two orbit in its bin. Within each pair the reflected exceptional positions determine the column matching. The last row of the table shows that having an order-three subgroup alone does not force this ambiguity.

To replay the table in Python, count one representative per nonzero column orbit. Column zero gives constant triples.

```python
from collections import Counter
from itertools import product

for q, h, s, c in [(31, 5, 1, 21), (127, 19, 1, 8),
                   (127, 19, -1, 8), (31, 5, 1, 2)]:
    squares = {i*i % q for i in range(1, q)}

    def g(v):
        return 1 if v % q in squares else -1

    def triple(j, a):
        return [g(j-a*h**i) for i in range(3)]

    counts = Counter()
    for j in range(1, q):
        if j != min(j*h**i % q for i in range(3)):
            continue
        a, b = triple(j, s), triple(j, s*c)
        if len(set(a)) == 1 or len(set(b)) == 1:
            continue
        p, r = a[0]*a[1]*a[2], b[0]*b[1]*b[2]
        counts[p, r, g(j), (b.index(r)-a.index(p)) % 3] += 1
    for d in (1, 2):
        print(q, s, c, d, [counts[p, r, z, d]
                            for p, r, z in product((-1, 1), repeat=3)])
```

### Testing every ratio at once

For fixed $s,h$, all $c\notin H$ with $c\ne0$ can be tested in deterministic $\widetilde O(q)$ exact-real work. For a test $R=P^aQ^bZ^e$ define
$$
 F(j)=A_0(j)P(j)^a Z(j)^e,\qquad
 U_i(t)=\epsilon\chi(t-sh^i)-[t=sh^i],\qquad
 G_\epsilon(t)=(U_1(t)-U_2(t))\Big(\prod_i U_i(t)\Big)^b.
$$
For $\epsilon=\chi(c)$ the sum in (3) is
$$
 \sum_{t\ne0} F(ct)G_\epsilon(t).
$$
This follows by writing $j=ct$, since $B_i(ct)=U_i(t)$ even on the diagonal and $B_1(0)=B_2(0)$. In power order of a generator of $\mathbb F_q^\times$, these are cyclic correlations. Compute both choices of $\epsilon$ and keep the appropriate answer at each index. It suffices to consider $s=\pm1$ up to a simultaneous square scaling.

Trial division of $q-1$ and testing candidates by exponentiation to $(q-1)/\ell$ for its distinct prime divisors $\ell$ find a generator within the same work bound. Mark squares and form the power order in linear many field operations. Integer remainders here use only polylogarithmic work by comparisons and doubling. For generator $\gamma$ and $n=q-1$, convolve $f[k]=F(\gamma^k)$ with $b[k]=G_\epsilon(\gamma^{-k})$ modulo $n$. Read coefficient $\ell$ at $c=\gamma^\ell$. This fixes index zero. Reversing a length-$n$ array by $k\mapsto n-1-k$ instead would shift the answer by one. Pad to a power of two at least twice the length, use a radix-two Fourier transform for ordinary convolution and fold the coefficients cyclically. The dyadic roots are constructed by half-angle square roots and multiplication in the exact-real model. This is a search for a particular obstruction. It leaves open whether larger ambiguous panels occur at other primes.
