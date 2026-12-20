# An arbitrary family of Walsh blocks with polynomial row labels

This is another use of the [equation test](tensor.md#a-recovery-lemma-from-equations-of-low-degree). It permits a growing number of blocks of growing order and needs no description of them on input.

For fixed $b\ge1$ let the physical table, before hidden signed permutations of both axes, have row indices $(a,u)$ and column indices $(c,v)$ with $a,c\in\mathbb F_2^p$, $u,v\in\mathbb F_2^q$, $p+q=k$ and $d=2^k$. Its bits are
$$
 a\cdot c+f_c(u)+\sigma_c(u)\cdot v. \tag{1}
$$
For each $c$ the map $\sigma_c$ is a permutation and each of its bits and $f_c$ has degree at most $b$ in $u$. With one fixed $c_0$ we require $\sigma_{c_0}$ to be the identity, or more generally the degree bound to hold in coordinates $\sigma_{c_0}(u)$. There is **no restriction on the dependence on $c$**. Column orthogonality follows by first summing in $a$ for unequal $c$ and in $\sigma_c(u)$ for equal $c$.

Then raw access suffices to recover a description in $d\,\mathrm{poly}_b(k+1)$ work and to sign and return all transforms in $O(md(k+1))$ additional exact-real operations with $\log(2md)$ in the peak guarantee. The algorithm needs just the bound $b$ and the orientation of (1). Taking the transpose instead still gives the [H1 target](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) in near-linear time using the [circuit argument](circuit.md).

## Why the row equations have bounded degree

The invariant description uses the dephased row set $X$ and column set $Y$ in dual minimal binary coordinates as in [the recovery lemma](tensor.md#a-recovery-lemma-from-equations-of-low-degree). One may analyze a convenient anchor, since changing the anchor row merely translates the set of rows, and changing the column anchor applies the invertible map between anchored hyperplanes $x\mapsto x+x_j\mathbf 1$. The same holds on the other side. For the fiber assertion below this can also be seen by replacing each $x$ by $x+x_*$ and each $y$ by $y+y_*$ in the pairing. The translated sets still span since the original sets contain zero. Signed permutations do not affect any of the assertions.

Use coordinates in which $\sigma_{c_0}$ is the identity, translate $c_0$ to zero and use origin anchors. The dephased columns as functions of the row index have the form
$$
 a\cdot c+g_{c,v}(u),\qquad \deg g_{c,v}\le b .
$$
Differences with the same $c=0$ furnish all linear functions of $u$. Choose $p$ columns whose $c$'s form a basis. Their values give new first coordinates $a'$ varying freely for each $u$. Subtract these columns to remove the $a$ terms of the remaining functions. Complete to a basis of the column space, including the $q$ bits of $u$. Thus the true row set in minimal coordinates is
$$
 X=\{(a',u,h_1(u),\ldots,h_j(u))\},
$$
with all $h_i$ of degree at most $b$ and $r=p+q+j\le p+\sum_{l=0}^b\binom ql$. This graph is defined by equations of degree at most $b$. The interpolation test recovers the minimal pairing with all reads charged, and the same sample finds the full period $K=K_X$.

## Why each remaining column group is affine

In these coordinates $K$ contains the free $a'$ directions $K_0$. The columns with any one restriction to $K_0$ are exactly the columns with a common $c$. They form an affine flat since varying $v$ gives an affine injection into the column space, by (1) and distinctness. Passing to restrictions $\eta$ on the larger $K$ intersects these flats with affine equations. All groups $Y_\eta$ are nonempty and have size $N=d/|K|$ by row orthogonality on $K$.

Choose one representative $x_i$ per $K$-coset. For each $\eta$, find an origin $y_\eta$ and a linear basis for the direction of $Y_\eta$. These data are found by binary elimination in total $d\,\mathrm{poly}_b(k+1)$ work. The signs on these representatives and columns are
$$
 (-1)^{\langle x_i,y_\eta\rangle}(-1)^{\langle x_i,z\rangle},
 \qquad z\in Y_\eta-y_\eta .
$$
The $N$ representative rows are orthogonal by square column orthogonality, as in [the period step](tensor.md#compiling-a-nontrivial-period). Their restrictions to the direction are therefore distinct and enumerate its dual. This is a Walsh table up to a row sign and permutations. Compute the $N$ labels per group, with total $N|K|=d$. The outer table is Walsh on $K$. This argument includes the extreme cases $K=0$ and $N=1$.

Use [weighted composition](compact.md#composition-work-and-peak) with these inner Walsh tables and the common outer Walsh. The same signs multiply inputs on each inner column block and a single outer sign per group. The total cost is $O(md(1+\log N+\log |K|))$. Reversing the decorations and normalizing by $\sqrt d$ give the stated peak and transforms.

At $p=q$ take $\sigma_c$ the identity and let $f_c$ be an independently chosen quadratic for each $c$. There are $\sqrt d$ blocks of size $\sqrt d$ and no limit on how the quadratic coefficients vary between blocks. This covers the tensor of switched order-16 examples by grouping their free bits. The more general tensor proof permits factors with no period at all. Conversely (1) need not arrive with a decomposition into bounded-order factors. Dropping the degree bound raises the possible label dimension to order $2^q$ and invalidates this interpolation estimate. The [single-orbit method](two-walsh.md) takes a different route to the larger class with arbitrary permutations and phases.

Run `python3 -B polynomial_grid_check.py` here. Five examples through order 256 verify the row reconstruction, the affine dimension of every recovered group and the distinct characters on representatives. The same file tests the redundant-coordinate boundary in [the selection note](factor-codes.md).
