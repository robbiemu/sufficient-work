# When orthogonality alone makes the remaining choices harmless

This applies to any nonempty finite family $\mathcal C$ of **labelled** order-$d$ raw sign Hadamards. The family may be the entire set of completions at a deterministic transcript. The cost below is **additional scalar probes** with free computation, including free enumeration of the family. There is no alignment, translation or transform factorization in the argument. There is a separate [charged variant](thinning.md).

## What is invariant under a change of completion?

For $A,B\in\mathcal C$ put $U_{AB}=A^\top B/d$. These are orthogonal and $B=A U_{AB}$. On physical **column** addresses join $j,k$ when $(U_{AB})_{jk}\ne0$ for some pair. Take connected components, ignoring loops. One may fix the first table throughout since $U_{AB}=U_{FA}^\top U_{FB}$ for any $F\in\mathcal C$.

For any real list $z$ the following conditions are equivalent.

1. $A\operatorname{diag}(z) A^\top$ is independent of $A$ in $\mathcal C$.
2. $z$ is constant on each component.

Indeed equality on $A,B$ is equivalent to commutation with $U_{AB}$, whose entry test is $(z_j-z_k)(U_{AB})_{jk}=0$. In particular each component $J$ has a fixed matrix
$$
             G_J=A_{:,J}A_{:,J}^\top,\qquad G_J^2=dG_J,\quad
             G_J[y,y]=|J| .
$$
These components give the finest partition with this property. Smaller components after more observations correspond to more common diagonal actions. This is a use of the lifted viewpoint from the [earlier investigation](../../docs/hs-lift.md).

One situation that forces small components is **independent choices of column blocks**. Suppose the columns are partitioned into known blocks and every combination of one possible rectangular subtable for each block is a Hadamard. All the summands in $AA^\top=\sum_J G_J=dI$ must be fixed separately, by varying one block alone. So each component is contained in one block. The same conclusion holds if every pair of tables can be connected within the family by changes confined to one block at a time. No shape of the rectangular subtables needs to be assumed.

## A common final mask after one more read per site

Let $x_i$ be the bank of $m$ real inputs, scaled separately to norm one or zero. Suppose that on every component $J$ there are signs $\tau_j$ and real numbers $c_{iJ}$ with
$$
                         x_{ij}=\tau_j c_{iJ} .
$$
This includes one flat input. More generally it says the bank columns on each component agree up to sign. To choose the signs, orient at the first nonzero entry with either orientation allowed on zero columns. The condition is also equivalent to constancy of $A\operatorname{diag}(\tau\odot x_i) A^\top$ for every $i$ for some $\tau$.

Write $D=\ln(4md)$ and $\lambda=\sqrt{2D}$. It suffices that
$$
 \sum_i \prod_J\left(1+
        \frac{\cosh(\lambda |J| c_{iJ})-1}{|J|}\right)<2m e^D.         \tag{1}
$$
Then at most $d$ more sign reads give one common mask meeting [sharp HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md). **All the addresses can be fixed before any of these replies.** For an explicit sufficient condition take
$$
              \max_{i,J}|J|\,|c_{iJ}|\le 1/\lceil\ln(64md)\rceil .
$$
For flat inputs this permits components of size up to $\sqrt d/\lceil\ln(64md)\rceil$. The sufficient condition follows as in [the bank calculation](bank.md), by $\cosh z\le1+z^2/2+z^4/20$ on $[-1,1]$. Each product is at most $e^{D+1/5}$.

For each $J$ take a uniform physical row $Y_J$ and a fair sign $\xi_J$, all independent. Return $s_j=\tau_j\xi_J A[Y_J,j]$ for $j\in J$. Once the choices have been fixed, the deterministic response for input $i$ at physical row $y$ is
$$
              \sum_J \xi_J c_{iJ}G_J[y,Y_J] .                         \tag{2}
$$
Every coefficient is known before we read the mask sites. The random quantities $G_J[y,Y_J]$ have second moment $|J|$ and magnitude at most $|J|$, by the Gram identities and the sign bound. The secant of $v\mapsto\cosh(\lambda c_{iJ}\sqrt v)$ on $[0,|J|^2]$ therefore bounds their hyperbolic cosine average by the factor in (1). Consequently the expectation of the sum of both signed exponentials with multiplier $\lambda$ over the $md$ tests is less than $4md e^D=e^{2D}$. Some choice has all magnitudes below $\lambda$ simultaneously. Choose such a list deterministically by enumeration using the common coefficients, then make the indicated scalar reads. Formula (2) remains true on every surviving explanation.

In fact replace the product in (1) by its average over $y$ with each factor replaced inside by
$$
              d^{-1}\sum_Y \cosh(\lambda c_{iJ}G_J[y,Y]).
$$
The same proof applies. One may also use any coarsening of the components on which the bank still satisfies the proportionality hypothesis.

## Allow some variation on every site

The component test is an exact description of **all** copy columns being invariant. A single chosen column can work under weaker assumptions. Here is a direct test at a transcript that uses the actual possible variation. Allow **any** partition into parts $J$ and any common signs $\tau$. Put
$$
 R_{AiJ}=A_{:,J}\operatorname{diag}((\tau\odot x_i)_J)A_{:,J}^\top .
$$
Fix $F$ in the family and take any $a>0$. For each row, input, part and copy address form
$$
 \Delta_{iyJY}=\max_{A\in\mathcal C}|R_{AiJ}[y,Y]-R_{FiJ}[y,Y]| .
$$
If
$$
 \sum_{i,y}\prod_J\left(d^{-1}\sum_Y
    e^{a\Delta_{iyJY}}\cosh(aR_{FiJ}[y,Y])\right)
                              <\tfrac12 e^{a\lambda},                 \tag{3}
$$
the same $d$ additional probes suffice. Indeed use the same random choices with the reference weights and add $\sum_J\Delta_{iyJY_J}$ inside both signed exponents before scaling by $a$. This pays for the worst possible change **after** seeing the choices. The two-signed sum has expectation strictly below $e^{a\lambda}$, sufficient by the triangle inequality. A simpler bound on each $\Delta$ is $2\sum_{j\in J}|\tau_j x_{ij}-c_{iJ}|$ whenever $G_J$ is common, by subtracting $c_{iJ}G_J$ on each table. In particular the explicit sufficient condition for the proportional part with norm at most one works with $\ell_1$ error $1/(5\lambda)$ per input, by using the common center $c_{iJ}G_J$ directly instead of $R_F$. Each deviation then costs at most the part's $\ell_1$ error, so the total log charge above $D$ is at most $1/5+1/5<\ln 2$. This last bound needs the matrix-independent approximation and its norm condition, without renormalizing the discarded part.

## A small example and a failure

Take $d=2B$, with blocks of two columns in a public Walsh layout $W_B\otimes W_2$ and independently unknown permutations and sign changes **within** each pair. When the normalized input is flat, reading one row on each pair suffices. At $B=4$ assign inner row zero to every pair and use outer signs $(1,1,1,-1)$, giving raw all-ones peak $4$ and normalized peak $\sqrt2$. The invariant inner Gram does not require learning any exchange of the two columns. An input supported on the first member of every pair does not satisfy the hypothesis. Selecting just one pair member changes the corresponding projection under exchange. This is the [paired-column distinction](../hs-transcripts/pairs.md) in terms of commutation.

The size dependence is real for this rule. For a single component equal to all columns, copying a whole row on the positive flat vector has peak $\sqrt d$. In contrast, once a table is completely known, one has singleton components and arbitrary proportionality patterns. A fixed known **row labelling** alone need not give small components. Nor does cheap signing force them. For example the [public half construction](../hs-transcripts/universal-leaf.md#a-polynomial-improvement-on-one-flat-bank-would-force-exact-products) can hide a full unknown order-$d/2$ transform on a diagonal subspace while admitting a public flat mask. The possible sign changes and permutations within that transform connect the entire graph. Indeed the relative map on the two copies is the identity on the difference subspace and acts on their sum by arbitrary signed permutations.

With the public block layout in [the paired comparison](profile.md), arbitrary inner tables allow every transposition within a block, by reordering physical columns. At that initial family all the components are exactly the blocks (take fixed output signs). Whole-block disagreement passes the commutation test. A single interior disagreement fails it. The [small-minority transfer](profile.md) shows that in this regime the difference can bring back the entire exact-product task. One cannot conclude that failure of the test is a lower bound.

This puts a restriction on a possible **flat-input** probe adversary. Arbitrarily many independent private choices confined to known blocks below the size threshold cannot force superlinear observations. One must couple the blocks, hide their assignment, exceed the size threshold or vary the bank inside them. For the unconditional family of all sign Hadamards the graph is connected by column permutations. Even one completely unread row $r$ can be negated and induces $I-2r^\top r/d$, connecting every distinct pair of columns. For the cost of acquiring small components on demand see [the two-axis test](trace.md). Computing its refinement at a measured transcript and paying for the necessary observations are both unresolved.
