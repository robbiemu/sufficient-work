# Selecting from a small excess of projected row labels

Suppose $d=t^2$, $t=2^r$, with one shared outer Walsh transform and arbitrary inner sign Hadamards, as in [the unseeded grid](unseeded.md). Both axes may be permuted and signed arbitrarily. The objective here is [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for one flat input. We need no starting hint.

Use the same binary dephasing, singleton label, projected period group $G$ and cuts as [in that construction](unseeded.md#one-projected-orbit). The true outer translations project injectively to an unknown subspace $D\le G$ of size $t$. Let $h=|G|/t$. We call this ratio the excess. Each of the $t$ true row groups (one value of $y$) runs once through a coset of $D$ in the original label space. Each occupied $G$-orbit has a constant multiplicity per label. A cut replaces $G$ by a proper subspace still containing $D$, keeping the original labels.

**Claim.** Once $h$ is polylogarithmic in $t$, the exact flat peak $t=\sqrt d$ is attainable deterministically in $\widetilde O(d)$ work and sign probes without any further conditions. In particular [conditions 1 and 2](unseeded.md#conditions-on-two-factors) there suffice, dropping condition 3, if only the flat mask is required. Indeed, for $h>8r$ those two conditions force a cut by the tested rectangles until $h\le 8r$. The mask may use a different partition from the original one.

More generally the proof from the given stage costs $\widetilde O(dh)$ for any $h$. Testing uniformity of the projective signatures below takes $\widetilde O(d)$ even at large $h$.

## Fibers

At a stage use the basis interpolation and uniformity test of [the unseeded algorithm](unseeded.md#one-projected-orbit). On the singleton orbit $p(g)$, one physical row per $g\in G$, compute candidate linear labels $\lambda_j\in G^*$ for the columns. A count mismatch gives a cut. Each label now occurs $k=t/h$ times. Test **all** columns on a list $S\subset G$ meeting and affinely spanning every coset of $D$. As in [the rectangle test](unseeded.md#forcing-a-rectangle-in-every-block), a deterministic list of size $\widetilde O(h)$ is available without knowing $D$. Failure gives a cut. On passing, each label fiber consists of $k$ columns in a single true block, since the restriction of $\lambda_j$ to $D$ identifies that block. There are $th$ fibers. This step costs $\widetilde O(dh)$.

## Obtain one partition of the rows or cut

Take one fiber $C$ of width $k$. The following step only needs this **one** fiber certified to lie in one block. The projective signature of a row is the vector on $C$ multiplied by its own first sign there. A signature is constant on a true group. Any one signature occurs on at most $h$ true groups, since in the inner Hadamard it forms a rank-one rectangle of width $k$ and hence height at most $t/k$.

For each occupied orbit $z+G$ consider the multiset $V_z(g)$ of signatures of all physical rows at label $z+g$. This function is constant on $D$-cosets. Inspect it on $S$ and on $S+e$ for each basis vector $e$ of $G$. Include every physical occurrence of the selected labels. Across all orbits there are $\widetilde O(dh/|G|)=\widetilde O(t)$ rows to inspect, costing $\widetilde O(tk)$ on the fiber. Equality across these tests means equality along every edge of the label cube, by constancy on the cosets met by $S$. Hence the multiset is then constant on the entire orbit.

In case of a discrepancy find a short test distinguishing the two multisets of equal size $\mu$. Subtract their multiplicities, cancelling identical strings. On the remaining support choose a varying coordinate. Restrict to the smaller nonempty side by support size. If its signed sum is nonzero, stop. Otherwise repeat there. Nonzero weights prevent reaching a singleton with zero sum, so $O(\log(2\mu))$ coordinates suffice. The indicator of agreement on these chosen positions with the chosen bits has different totals at the two labels. Constructing it costs $\widetilde O(\mu k)$ from the known strings. Read just these positions and the normalizing column on all physical rows of this orbit. The resulting scalar count function on $G$ is nonconstant and $D$-invariant. Its period group, obtained by annihilating the nonzero Fourier support, gives a strict cut. This also explains why a full length-$k$ comparison on every row is unnecessary.

In case of success, each signature occupies at least one row at **every** label of any orbit where it occurs. That already takes $th$ physical rows, the full allowance of $h$ true groups. Consequently each signature class has exactly one row at each label of one orbit, and occurs nowhere else. There are $k$ classes of size $th$. Each class consists of $h$ true groups.

In fact one can label all physical rows by their classes in $\widetilde O(d)$ work for any $h$. Every signature has been seen on the sample. Write $V$ for the $k$-square sign matrix of distinct normalized signatures on $C$. Column orthogonality on $C$ gives $(th)V^\top V=dI$ by summing the $th$ copies of each signature. Hence $V$ is Hadamard. Any two different signatures disagree on exactly half the columns. Greedily choose a column separating the most still colliding pairs, at least half of them each time. Computing the sum of products of child sizes in each cell costs $O(k^2)$ per iteration over all columns. The selected $O(1+\log k)$ positions (including the normalizer) classify all physical rows by sorting.

## Check only the assigned rectangles

Choose any subspace $U\le G^*$ of dimension $2\log_2 h$. It fits since $h\le t$. Assign its $k$ cosets bijectively to the $k$ classes of rows. Each class is assigned $h^2$ labels and thus $h^2k=th$ physical columns, in $h^2$ fibers. The labels are known, so even the assignment does not require $D$.

In a class $Y$ write $p_Y(g)$ for its unique physical row with original label $z_Y+g$ in the class's orbit, using a fixed origin $z_Y$ there. For each assigned column $j$ test
$$
 F_{Y,j}(g)=M[p_Y(g),j]+M[p_Y(0),j]+\lambda_j(g)
$$
for equality to zero, in dephased bits $M$. This is constant on every $D$-coset. Indeed for $\delta\in D$ the physical row obtained by applying the true translation to $p_Y(g)$ stays in the class because it stays in the same true group. It is $p_Y(g+\delta)$ by uniqueness. The derivative in the table is $\lambda_j(\delta)$ by the singleton-orbit interpolation. Thus the test on $S$ is exact. A failure gives a nonconstant function since $F_{Y,j}(0)=0$. Read it on the entire class and cut by its periods. All assigned tests cost $\widetilde O(dh)$.

## Orient the templates by tensor signs

On a pass each assigned fiber of width $k$ has a rank-one rectangle on its class of $th$ rows. Its area is $d$. Use the physical signs on that fiber of the class representative $p_Y(0)$ as a template. The template contributes $\pm k$ everywhere inside the class. Outside it contributes zero. Indeed extend by zero off the fiber. Its squared response norm is $dk$ by orthogonality of the full table. The inside rows already account for $(th)k^2=dk$.

More precisely, within the class the contribution on row $p_Y(g)$ from the template of label $\lambda$ is
$$
 k\,\sigma_Y(g)(-1)^{\lambda(g)}
$$
where $\sigma_Y(g)$ is independent of the fiber. Undoing dephasing cancels the physical column signs and leaves just the ratio of the two anchor-column entries. In the coset $\lambda_0+U$, multiply the template at $\lambda_0+u$ by the tensor sign $b(u)$ obtained in any binary basis of $U$ by pairing its $2\log_2 h$ coordinates and taking $(-1)$ to the sum of the pairwise products. For one pair $(1,1,1,-1)$ has Walsh transform $(2,2,2,-2)$. Hence
$$
 \left|\sum_{u\in U} b(u)(-1)^{u(g)}\right|=h
$$
at every $g$, including the empty tensor convention when $h=1$. The resulting peak is exactly $kh=t$ on every row. This last step takes $\widetilde O(d)$ work. Each cut costs $\widetilde O(d)$ beyond locating its witness and there are at most $r$ restarts.

The [Lean lemmas](../../lean/WalshSigns/Research/FlatTemplates.lean) `rectangle_response` and `oriented_response` prove the vanishing outside a rectangle and the formula for adding its oriented template to the other fibers. The identification of the rectangles, tensor calculation and work bounds use the written argument.

## Two endpoints

At $h=1$ there is a single template per row class, recovering the [exact flat rule](blocks.md). At $h=t$ on a full Walsh table with distinct original labels, there can be one class of $d$ rows and $d$ singleton fibers. The construction is then a bent sign vector on all labels. A direct implementation spends up to $\widetilde O(dt)$ checking all interpolations because it needs a set meeting all $t$ cosets. The Walsh-specific algorithm knows additional structure. Avoiding this verification cost for arbitrary inner Hadamards at large excess remains open.
