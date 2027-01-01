## Characteristic three in the unsigned orbit bound

The only additional case is $q=3^e$ with $e$ odd and $c=-1$.
The two exceptional cross-ratio orbits coalesce into the singleton
$-1$. The four anchors are $\mathbb P^1(\mathbb F_3)$ and their
stabilizer is $S_4$ since all permutations of three anchors preserve
this subline. There is one deletion class. The square-determinant
subgroup is $A_4$ since $x\mapsto1-x$ has nonsquare determinant.

For these anchors $D_z=W_z=4$. Indeed their finite tournament is
cyclic and the ordinary character sum on $x^3-x$ is zero by pairing
$x$ with $-x$. Exactly one other $D_i$ is nonzero, equal to $4$ or
$-4$. For instance if $z$ beats all three finite anchors or loses to
all three, the other correction is the one omitting infinity.
Otherwise exactly one further finite triple is cyclic and the quartic
correction vanishes. This also follows directly by inserting the eight
choices of the three signs in the formula for $D$.

Suppose two extensions in the same fiber are related by a nonsquare
map in the stabilizer. The squared norms of $W$ and $W-2D$ must
then agree by transport. Cancelling the fixed slot gives $W_i=D_i$
at the unique moving correction. Thus the ordinary sum on that
four-set would vanish. This is impossible, since any other deletion
of the five-set has Legendre parameter $u\ne-1$: the common three
points are on $\mathbb P^1(\mathbb F_3)$ and a normalization by them
preserves that subline.

To see nonvanishing directly, the ordinary sum on any four marks is
the Legendre sum up to sign by a projective change of coordinates.
Modulo three the latter equals the negative coefficient of $x^{q-1}$
in $[x(x-1)(x-u)]^{(q-1)/2}$ by the power sums over $\mathbb F_q$.
The exponent is $1+3+\cdots+3^{e-1}$. In the product of the $e$
Frobenius transforms of the cubic, that coefficient is
$\prod_{k=0}^{e-1}[-(1+u)]^{3^k}$.
Indeed the degree selected at each digit lies in $\{1,2,3\}$, and
reducing the requested degree modulo three successively forces every
digit to be two. The coefficient is nonzero for $u\ne-1$.

Hence all tied outputs lie in one square-determinant coset. The
three Klein cosets there give the same bound of three.
