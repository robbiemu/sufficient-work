# Recovering a hidden reference before learning the changed entries

Use deterministic adaptive scalar probes, charging all setup and allowing unrestricted computation. Two facts combine here.

* For a fixed sign template of bounded binary polynomial degree on each axis, without duplicate or antipodal rows or columns, and with the size and sparsity conditions below, one can recover its **entire physical copy** under arbitrary hidden signed permutations of both axes despite arbitrary changes on a transported sparse set. The positions allowed to change can vary with the presentation.
* In a family of raw order-$d$ sign Hadamards this first step reveals enough information to find an unknown orthogonal signing on $d^{5/4}$ positions and learn it by [sampling the other rows](residual.md). The whole table, including both hidden axis actions as applied to its entries, costs $O(d\ln^2(2d))$ probes in $O(\ln(2d))$ batches. The reference used here is itself **nonorthogonal**.

The second statement strengthens the [public-coordinate example](residual.md#a-raw-sign-example-with-a-sparse-unknown-orthogonal-matrix) by changing its public signings. Once the table is identified it admits exact products and a mask at the [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) by enumeration with no more probes. Neither the identification algorithm nor those final computations have a near-linear time bound.

## Finding the reference

Take a known list of $M\ge1$ pairs $(P,E)$ of an order-$d$ sign table and a set of cells. Each row and column of $E$ has size at most $\rho d$. A presentation chooses a pair and applies arbitrary signed permutations to both axes of $P$, transporting $E$ along the permutations. The supplied table agrees with this signed reference outside the transported set. Inside, its signs are unrestricted. We seek the reference in physical order, including the signs, with no need to recover a unique presentation.

Put $L=\ln(2d)$. Use parameters $0<\delta\le1/2$ and $s\ge1$ common to the list. Assume the following properties of each template.

1. Distinct signed source rows are at Hamming distance at least $\delta d$, including all orientations and counting different labels as distinct. The same holds for columns.
2. For any even number of rows, their coordinatewise product multiplied by either constant sign is the all-positive vector or has at least $\delta d$ negative entries.
3. For every set of rows missing fewer than $\delta d$ labels, each row of the table is an odd product of at most $s$ rows of that set, up to an overall sign.

These properties survive both signed actions. In particular column signs cancel from an even product and occur once in an odd product.

Set $\tau=\delta/(4(s+1))$ and require $\rho\le\delta\tau/16$. Then the reference is determined uniquely and can be found in
$$
 O\!\left(\frac{d}{\tau}(L^2/\delta+\ln M)
       +\frac{dL}{\delta}\ln(2d/\tau)\right)                           \tag{1}
$$
probes in $O(\ln(2d/\tau))$ batches.

**Where two reference tables must disagree.** Let $P,Q$ now denote any two physical references, at distance $D>0$. A disagreement is decisive if it lies outside both allowed change sets. At $D\ge4\rho d^2$ at least half are decisive by the total size of the two sets.

Suppose $D<4\rho d^2$. Call a row or column heavy if it contains more than $\tau d$ disagreements. For a light column $j$, the light rows agreeing there omit at most
$$
                (4\rho/\tau+\tau)d<\delta d
$$
rows. Express any light row $i$ of $P$ by item 3 using those rows. The same signed product in $Q$ agrees with $Q_i$ except possibly at $(s+1)\tau d<\delta d$ positions. The ratio is a signed even product, so item 2 forces exact agreement. Since the rows in the expression agree at $j$, so do $P_i,Q_i$. Every disagreement therefore touches a heavy row or column. There are at most $2D/(\tau d)$ heavy lines altogether, each losing at most $2\rho d$ cells to the two allowed sets. Thus at least half the disagreements are again decisive.

Also $D\ge\tau d$. Indeed, at smaller distance all rows and columns are light and the same argument works with at most $\tau d$ omissions. In particular an actual table cannot have two different references.

**Counting nearby presentations.** For one source template, the log number of signed presentations within distance $r d$ of a fixed physical sign table is
$$
                      O((L^2+rL)/\delta).                              \tag{2}
$$
This version of the [signature count](templates.md#a-sharper-count-inside-one-orbit) needs only separation. For a presentation being encoded take $a=\lceil 128L/\delta\rceil$ independent uniform physical rows with replacement. Each pair of signed source columns differs on at least $\delta a/2$ slots simultaneously with positive probability while at most $4ar$ slots of the sampled table disagree with the center. The respective failure bounds are $\binom{2d}{2}\exp(-\delta a/8)$ by the binomial lower tail and $1/4$ by Markov, with zero discrepancy at $r=0$.

Send the sampled physical indices and signed source row labels. Send also the positions and signed source labels of the at most $16r/\delta$ physical columns with at least $\delta a/4$ sample errors. Every other signed column is uniquely determined by its distance to the center on the sample. With the column action known, send the analogous exceptional row labels at distance at least $\delta d/2$ from the center. There are at most $2r/\delta$ of them. This recovers the presentation itself, proving (2).

**Batches.** Maintain the presentations still consistent outside their allowed sets. Start with reference diameter at most $rd$ for $r=d$, and halve $r$ until $r<\tau$. At a stage use any surviving reference as center in (2). The log number of remaining presentations is at most $O((L^2+rL)/\delta+\ln M)$. Each pair at distance above $rd/2$ has more than $rd/4$ decisive cells. A common list of
$$
 O\big((d/r)((L^2+rL)/\delta+\ln M)\big)
$$
cells meets all these pairs by independent uniform sampling and a union bound. Find a list by enumeration, then probe it in one batch. At least one presentation of each such pair is discarded. The true one always survives. Summing yields (1).

**Two sources of the hypotheses.** Interpret signs as $(-1)^{\rm bit}$.

* If both axes are full binary cubes and the bits have degree at most a fixed $D$ on each axis separately, assume no duplicate rows or columns up to sign. Take $s=2^{D+1}-1$ and $\delta=2^{-D-2}$. Any nonzero degree-$D$ bit function has weight fraction at least $2^{-D}$, by induction taking a nonzero first difference in an essential bit and counting at least one positive bit in each differing pair. This proves separation and item 2. For item 3 take a random affine $(D+1)$-flat through the requested label. With positive probability all its other labels lie in the given set, by uniformity and the union bound. The sum in bits on the flat vanishes by degree, so the other labels suffice. For a fixed $D$ take sufficiently large cubes. Thus even a sufficiently small **constant** density per line is allowed in this case.
* For a source bit matrix of binary rank $r$, assume items 1 and 2, and the analogue of item 2 on columns. One may use $s=r+2$. Augment each bit row $b_i$ by a final $1$. The augmented rows from the given set, together with $(\mathbf1,0)$, span every $(b_i,1)$. Otherwise an annihilating linear functional separating one missed row would use an even set of columns and an optional constant bit, contradicting column distance for that signed product. A basis has size at most $r+2$ and the last coordinate ensures odd parity.

Knowing the reference $P$ gives the product error bound $|(Bx-Px)_i|\le 2\sum_{j\le\lfloor \rho d\rfloor}|x|_{(j)}$ for every input, where the magnitudes are sorted in decreasing order. Exact recovery of the changed signs needs more. Even the reference alone can have many presentations transporting the allowed set to different places.

## An exact family with hidden signs and order on both axes

Let $q$ be a power of two, $n=q^3$, $k=q^2$, $d=q^4$. Take a nontrivial additive character $\chi$ of $\mathbb F_q$ with values $\pm1$ and an $\mathbb F_q$-linear map $T$ on $\mathbb F_q^2$ with no eigenvector over $\mathbb F_q$, for example multiplication by an element of $\mathbb F_{q^2}\setminus\mathbb F_q$. Use core row and column labels $(x,z),(y,w)$ with $x,y\in\mathbb F_q^2$, $z,w\in\mathbb F_q$. On the set
$$
                    E_s=\{z+w+x\cdot y=s\}
$$
put $C_s[(x,z),(y,w)]=\chi(s(Tx)\cdot y)$, zero elsewhere. This convention will be changed on $E_0$ for the supplied table.

Each row and column of $E_s$ contains $k$ cells. Distinct rows with the same $x$ are disjoint. For $x\ne x'$ the common $y$ form an affine line with $q$ points, with $w$ then fixed. On this line $(T(x-x'))\cdot y$ takes every field value once. Thus $C_s C_s^\top=kI$ for $s\ne0$. In contrast, the reference $C_0$ is positive on its entire support.

Take Walsh columns $u_s[a]=\chi(as)$, $a\in\mathbb F_q$. The physical reference before the hidden actions is
$$
                    P=\sum_s C_s\otimes(u_s u_s^\top).
$$
For the actual table replace $C_0$ by **any** signing on its support, zero elsewhere, with row Gram $kI$. One exists by using $\chi((Tx)\cdot y)$ there. The supports partition all core cells. The result has sign entries and row Gram $kq^2 I=dI$ by orthogonality of the $u_s$. Allow arbitrary signed permutations of both axes afterward. Only scalar entries are supplied.

Write $u=(z,a)$ and $v=(w,b)$ for the two inner labels, in the binary space $V=\mathbb F_q^2$. Put
$$
 D(x,y)=(x\cdot y,(Tx)\cdot y),\qquad
             R=u+v+D(x,y),\qquad (-1)^{Q(z,a)}=\chi(za).
$$
Then $P[(x,u),(y,v)]=(-1)^{Q(R)}$ and the mutable positions have $R\in S=\{0\}\times\mathbb F_q$. They occupy a fraction $1/q$ of every row and column. The bits of $P$ have degree at most two on each axis separately. The polar form $\beta(f,g)=Q(f+g)+Q(f)+Q(g)$ is bilinear and nondegenerate, by nontriviality of $\chi$ and invertibility of multiplication by a nonzero field element.

For distinct rows before the hidden sign changes the reference inner product is $q^2$ when their $x$ labels differ, and zero otherwise. Indeed relative to the orthogonal signing only the term for $s=0$ changes the Gram matrix, by
$$
                     q(C_0 C_0^\top-kI)\otimes(u_0 u_0^\top).
$$
The incidence calculation gives the stated values, and the column calculation is identical using $y$. Thus no antipodal or duplicate rows or columns occur. The first theorem with $M=1$ recovers the physical reference in $O(d L^2)$ probes for sufficiently large $q$. After the axis actions the nonzero off-diagonal products are $\pm q^2$. For bounded remaining orders a scan gives the supplied table, without necessarily identifying a unique reference.

## Finding which positions are mutable

Take **any** presentation of the recovered reference. The zero off-diagonal row inner products determine the groups with common $x$, and the analogous column products determine groups with common $y$. Also the signs of the nonzero inner products determine all physical row signs up to a common reversal, because the graph joining distinct groups is connected. This holds separately for column signs.

Compare this presentation to another. Its labels therefore have the form
$$
             (x,u)\longmapsto(\pi(x),f_x(u)),\qquad
             (y,v)\longmapsto(\sigma(y),g_y(v))
$$
with bijections throughout. The two evaluations of $Q$ differ by a constant bit from the two possible global reversals. Taking the mixed difference between $u,0$ and $v,0$ eliminates this bit and gives
$$
       \beta(f_x(u)+f_x(0),g_y(v)+g_y(0))=\beta(u,v).
$$
Fixing any $y$, nondegeneracy and surjectivity on the second side show that the first argument is $L_1u$ for one invertible binary linear map $L_1$ independent of $x$. Indeed its values against every vector are linear in $u$ and independent of $x$. Likewise the second is $L_2v$. Taking the second difference in $u$ alone now gives $\beta(L_1u,L_1u')=\beta(u,u')$. Hence $L_2=L_1$.

The new total coordinate is therefore $L_1 R+c_{xy}$. At each fixed $x,y$, $R$ ranges over $V$, and $Q(L_1 R+c_{xy})+Q(R)$ is constant. Two distinct offsets would give a nonzero linear part $\beta(L_1 R,c_{xy}+c_{x'y'})$ on adding the two identities. Thus the offset is common. In the chosen presentation the true mutable mask has the form $R\in S'$ for **one affine image** $S'$ of $S$, with $|S'|=q$.

Probe two full physical rows with different $x$ labels. Some observed cell must differ from the reference. Otherwise the two corresponding rows of the true replacement for $C_0$ would be positive on their supports and have inner product $q$, impossible. At a differing cell take its $x,y$ groups. Read the whole submatrix of these two groups, costing $q^2 q^2=d$ probes.

The $R$ values at the discrepancies in this submatrix give exactly $S'$. All of them lie there. Conversely, in the true presentation a single changed core sign flips a whole $q$ by $q$ block as $a,b$ vary. Its true total coordinate runs through all of $S$, so its $R$ values run through all of $S'$.

Choose by enumeration a presentation of the reference with this same mutable mask. This suffices even when several remain. Identical row neighborhoods of the mask are exactly the $q$ copies of one core row, since different core rows have overlap at most $q<k$ in the core. The same holds for columns. Thus the blocks of repeated entries on the mask are the same in both presentations. In the chosen coordinates the table differs from the reference by whole block flips, and its orthogonality forces the resulting $C_0$ to have Gram $kI$ by restriction to the Walsh column $u_0$.

Now one physical probe reads any chosen core sign up to a known multiplier. The [affine row bound](residual.md#sampling-with-affine-row-information) applies with row dimension at most $k$ and $h_j=q/k$ by the support intersections. It costs $O(nq\ln^2(2n))=O(dL^2)$ probes in $O(L)$ batches, proving the claim.

**A check and a boundary.** At $q=2$ take $T(x_1,x_2)=(x_2,x_1+x_2)$ and $\chi(z)=(-1)^z$. The reference has order $16$, with four groups of four rows. Its off-diagonal inner products are zero or four. Each flipped core sign changes four entries and gives both values of $R$ on $S$ before any relabeling. At this size the sparse-error guarantee of (1) is unnecessary and the reference can be supplied when testing the mask argument. In general the recovery proof relies on the transported sets of possible errors. The degree bound by itself does not limit the number of ways to choose arbitrary individual error positions. A natural next question is when the mutable positions can be located for several unknown orthogonal signings in the same decomposition.
