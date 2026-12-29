# Why the prime hypothesis matters for exact pruning

The [parity law](chords.md) and [cycle congruences](cycles.md) hold over all finite fields of order $3\bmod4$. Extending the proposed **exact** pruning implication to those fields would make it false. Even all five projective deletions and an arbitrarily high **fixed** modular cutoff can fail together.

## Statement

Fix $p\ge7$ prime with $p\equiv3\bmod4$. For any positive integers $r,h,N$ there is an odd $R$ and a **nonuniform** four-row history with prescribed signs over $\mathbb F_{p^R}$ whose [five-partite graph](border.md#statement) has a nonempty subfamily satisfying both properties.

* Every occupied vertex in every part has at least $r$ incident edges in the subfamily.
* Every edge belongs, in each part, to an $h$-edge star in the subfamily whose four retained marks and $h$ additional marks are separated through level $N$ on **all** their four-point subsets.

In particular one may take $p=31$, so $32\mid p^R+1$. This gives neither a counterexample at a prime nor failure at a cutoff growing as a power of the field size. The [marked-template problem](../../../docs/hadamard-paley.md#what-we-know-and-what-we-read) uses primes.

## Five independent choices

Let $D$ be the [whole separation budget](../joint-search/whole.md#strengthened-reduction) at $h+3$ old marks and cutoff $N$. Choose five pairwise coprime odd integers $r_i>\max\{r,D,(p-1)/2,2\}$, for instance distinct odd primes. Put $R=\prod_i r_i$ and $q=p^R$. Choose a point $a_i$ of full degree in each $\mathbb F_{p^{r_i}}$ and let $A_i$ be its orbit under $x\mapsto x^p$. The five orbits are disjoint. By the Chinese remainder theorem **any** element of the product $\prod_i A_i$ is obtained from the initial tuple by a single field automorphism applied to all five entries. Indeed one may prescribe its exponent independently modulo each $r_i$.

Normalize the first three positions to $\infty,0,1$ for every tuple by the unique projectivity in that order. If desired first swap two positions to ensure square determinant. These normalizations commute with field automorphisms by uniqueness. Consequently every resulting edge $(c,z)$ gives identical signs and an identical full restored history. A field automorphism preserves quadratic character and simply permutes the columns, including the diagonal convention.

Fix one tuple and vary its $i$th position alone. All these normalized edges agree in the projection deleting $i$. They are distinct because a projectivity fixing the other four marks is identity. This gives at least $r_i$ incident edges in that part. It also works when one of the original three normalizing marks is varied.

### Why every starting edge works

Keep four marks fixed and use a single projective frame for them, varying the fifth within its orbit. With four marks there is one invariant. Of the $r_i$ extensions at most $D$ can violate separation on the five marks. Indeed each new invariant is $j$ of a fractional linear function with a different triple of poles. At a pole of one map where another is regular, monicity of the classical modular polynomial prevents identically vanishing substitution. The [degree bound](../joint-search/residual.md#keep-only-separated-configurations-in-one-sign-class) uses only integer monicity, the pole sets and univariate root counting. It works over the extension field, including after reduction of the polynomial coefficients.

Some extension therefore has separated five marks. The field automorphisms fixing the other four marks act transitively on these $r_i$ choices. They preserve the modular equations and cross-ratios, so **every** starting extension works. From any one, adjoin another $h-1$ choices greedily. At most $D$ are forbidden at each step, repeats included. This proves the star property in every part.

### Why the history is nonuniform

For every four marks their cross-ratio $u$ has degree greater than $(p-1)/2$ over $\mathbb F_p$. Indeed one can move one mark through all $r_i$ choices by automorphisms fixing the other three. Their images of the cross-ratio are distinct.

Write $e=(p-1)/2$ and $E=(q-1)/2$. For the ordinary Legendre sum $S(u)$ we have, in $\mathbb F_q$,
$$
 S(u) =-\left((-1)^e\sum_{j=0}^e\binom ej^2 u^j\right)^{1+p+\dots+p^{R-1}}\ne0.
$$
To see this, replace the quadratic character by the $E$th power. Only degree $q-1$ contributes to the sum over $x$ in $(x(x-1)(x-u))^E$, with multiplier $-1$. Factor that polynomial into Frobenius powers of $(x(x-1)(x-u))^e$. The contributing exponents in every factor before Frobenius must be $p-1$. The first is in $[e,3e]$ and is $-1$ modulo $p$, forcing $p-1$. Subtract and divide by $p$ to continue. Binomial expansion gives the formula. The polynomial in parentheses has degree $e$, below the degree of $u$.

Among the four triples of a tournament on four labels, some triple is transitive. For example some vertex beats at least two others. In this triple the [restored cubic moment](../joint-search/arithmetic.md#the-parameters-of-the-curves) is the ordinary sum for the projective quartet including infinity up to sign, with diagonal correction zero. Hence it is nonzero even modulo $p$. Equal cell sizes would give zero. This proves nonuniformity.

The construction uses field automorphisms that disappear over a prime. Many of the displayed choices are related by the very same automorphisms. The conclusion concerns the exact graph with the specified quotient by projectivities. It gives no lower bound against a decoder that also quotients by field automorphisms.

## A concrete sharp orbit size for four alternatives

For $p=31$ take the five degrees
$$
         r_i=5,7,9,11,13,\qquad R=45045.
$$
Use **any** five full-degree elements in the indicated fields. Keep just their first four conjugates apiece. This gives 1024 edges, 256 occupied vertices per part, degree four everywhere, and whole-star separation through **level two** in all five parts.

In the direct product of the five cyclic Galois groups the stabilizer of a normalized edge has trivial intersection with each factor. Moving just one mark changes the normalized edge. Every subgroup is the product of its intersections with the factors, since the orders are pairwise coprime and one can isolate any component by taking powers. Hence all edges are different. The same reasoning on a cross-ratio shows that its degree is the product of the four participating degrees. This proves the vertex counts and ensures the degree exceeds 15 for the nonuniformity calculation above.

A star in the construction is four fixed marks from four different factors and four conjugates from the fifth. Of any two different four-subsets, at least one contains a fixed mark, as there is only one subset of the four conjugates alone. Regard this fixed mark as a variable $X$ over the field generated by the other four factors. Its degree there is at least five. In a slot where it occurs, the cross-ratio is an invertible fractional linear function over that field. The invariant is $j$ of that function. Equality of the two invariants would require equality of the cross-ratios up to one of the six anharmonic maps. This follows by factoring $j(u)-j(v)$ after clearing denominators, since the six images supply its roots over the rational function field. For our slots each equality gives a nonzero polynomial of degree at most two. Identity as rational functions would contradict the pole sets.

For level two use the [same modular polynomial](../joint-search/whole.md#check-all-slots-and-keep-the-history) and the identity
$$
 [u(1-u)v(1-v)]^6\Phi_2(j(u),j(v))
   =4096\prod_{\substack{(a,b)\in T(u)\\ (c,d)\in T(v)}}
     \left((a-b)^2(c-d)^2-16abcd\right),
 \qquad T(u)=\{(u,1),(1-u,1),(u,u-1)\}.
$$
The [replay](orbit-size.py) checks this integer polynomial identity by interpolation. Both sides have degree at most 18 in each variable. After substituting the two cross-ratios, clear each factor's denominators separately. Its degree in $X$ is at most four, since both pairs may be represented by linear polynomials up to a common scaling within each pair. No factor is identically zero by monicity and the pole sets. Hence none can vanish at this $X$.

The field degree is minimal **among constructions contained in one Frobenius orbit of normalized edges** at minimum degree four. In an odd extension of degree $R'$, let $D'$ be the edge orbit length and $d_i$ the period of its $i$th projection. Then $d_i\mid D'\mid R'$ and $\operatorname{lcm}(d_i,d_j)=D'$ for $i\ne j$ since two projections determine the edge. Each value in part $i$ occurs at most $D'/d_i$ times. Thus the five ratios $D'/d_i$ are pairwise coprime odd integers at least four. Their product divides $D'$ and is at least $5\cdot7\cdot9\cdot11\cdot13$.

## Even fixed cycle tests can persist

For any fixed length $t\ge4$ even and any fixed earlier-set budget $M\ge5$, the original construction with sufficiently large degrees meets the [rooted cycle condition](rooted.md#the-strengthened-residual) too. In any projection pair keep the three common marks fixed. The remaining two independent orbits give a complete bipartite graph. From a starting edge and an arbitrary earlier separated set, choose $t/2-1$ more marks from each side one at a time, preserving separation of the entire set by the pole bound with at most $M+t$ old labels. In the common frame the choices within each orbit remain distinct. All cross edges between the selected sides are present, so a cycle through the given edge exists. This works at every edge and pair within the original family. The condition here has fixed parameters, with no assertion about lengths or modular degrees growing as functions of $q$.
