# Three hidden Walsh stages and a test for a proposed orbit

Use the sign convention and arithmetic of [two hidden stages](two-walsh.md). The dimensions may be unknown, and the axes are independently signed and permuted. Assume there is an outer Walsh stage
$$
 M[(a,u),y]=a\cdot c+B_c[u,y],\qquad y\in Y_c,\qquad a,c\in\mathbb F_2^p,\quad P=2^p,\quad |Y_c|=Q=d/P.
$$
Here and below displayed matrices use bits, and Hadamard and orthogonality refer to the associated signs. Each $B_c$ may be an independently signed and permuted two-stage table of order $Q$, with its own dimensions and arbitrary wiring. In particular inside $c$ the $u$ indices have an unknown labelling $(b,w)$, with $b$ a middle row coordinate, and
$$
 M[(a,b,w),y]=a\cdot c+s_c(b,w)+b\cdot j+f_{cj}(w)+\sigma_{cj}(w)\cdot v+t_y,\qquad y=(c,j,v).                  \tag{1}
$$
Write $C$ for the size of the middle group of $b$ and $j$, and $V$ for the size of the innermost group of $w$ and $v$, so $CV=Q$. The permutations $\sigma_{cj}$ may vary arbitrarily. Either size may be one. These formulas survive dephasing by moving origins and changing the sign decorations. In particular the $a$ translations are genuine translations of the dephased row set. Denote them by $D$.

**Claim.** The raw-table H1 target holds here. In the forward orientation deterministic discovery takes $\widetilde O(d)$ probes and word operations, followed by $O(md(1+\log d))$ exact-real operations including all transforms with the $\log(2md)$ peak. If either the forward or transpose orientation is promised without identifying it, the two-candidate comparison and circuit selector of [the two-stage proof](two-walsh.md) give the H1 peak and near-linear exact-real total work.

There are three ingredients. A saturation argument checks a proposed Walsh orbit even inside an arbitrarily deep [row-split tree](fingerprint.md). A separate test handles rectangular tables with repeated rows. Finally a first collection of samples verifies enough shifts within each $Y_c$ to make a second, larger collection affordable. The algorithm need not determine which samples belonged to which $c$.

## 1. A proposed orbit in any row-split tree

It helps to include rectangular tables in the test. A tall binary tree of width $n$ has $tn$ rows for a fixed positive integer $t$. At width one take any column of $t$ signs. At larger widths use exactly the [row-split recursion](fingerprint.md) $(X_i,Y_i),(X_i,-Y_i)$ on two tall children of half the width, allowing arbitrary signed permutations on both axes. All columns are orthogonal by induction. At $t=1$ these are precisely $V_n$, including (1).

Write $G$ for a binary vector space of order $H\le n$. For each $g$ we are given a bundle of $t$ physical rows, the bundles disjoint. The zero bundle consists of identical rows. Choose a row $r_0$ there. The proposed formula is
$$
 M[i,y]+M[r_0,y]=\lambda_y(g)
 \qquad(i\text{ in bundle }g),\qquad \lambda_y\in G^*.            \tag{2}
$$
Determine $\lambda_y$ by querying one row from each basis bundle. We can check (2) on the whole proposed orbit in $\widetilde O(tn)$ time, locating a mismatch on failure.

First check that each $\lambda$ occurs $n/H$ times. Otherwise take a nonzero Fourier coefficient at a nonzero $g$ and read a row there to get a mismatch. Indeed all outside rows are orthogonal to $r_0$ because the $t$ identical rows exhaust the squared norm $tn^2$ of the sum of the columns weighted by the signs of $r_0$.

For every dimension take a polynomial-size family of subspaces $S\le G$ such that every space $E\le G$ has at least one complement $S$ on the list. These are the row spaces of the [rank dispersers](dispersers.md) at dimension $\operatorname{codim} E$ acting on $E^\perp$, plus the zero space as needed. For each $S$ take $\alpha=0$ and a basis of $S^*$. Check all $t|S|$ physical rows over $S$ against **every** $y$ with $\lambda_y|_S=\alpha$. Each pair $(S,\alpha)$ costs $tn$ by uniformity.

To prove a pass exact, consider a node of the true tree with width $s$ and physical column set $Y$. Each root row projects to a physical row index of the node by coalescing the pairs at its ancestors. Its signs on $Y$ differ from the corresponding node row only by row and column decorations. We maintain the following facts in the proof.

* For a subspace $E\le G$, each bundle projects to $t$ distinct indices. Bundles of the same $E$-coset project to the same set, different cosets to disjoint sets. For $e\in E$, match the two bundles $g,g+e$ by projection. The difference of the matched root bits on $Y$ depends only on $e$, independently of $g$, the matched index and the column.
* For each tested $(S,\alpha)$ with $S\cap E=0$, exactly $s/|S|$ of the columns in $Y$ have $\lambda_y|_S=\alpha$.

The root satisfies these with $E=0$. At a split take a tested complement $S$ of $E$. Its $t|S|$ projected rows give the whole displayed set of indices without repetition. If no two displayed indices are paired at this split, keep $E$ in both children. Otherwise the $s/|S|$ tested columns for $\alpha=0$ agree up to normalization on the displayed rows. This is saturation. Their signed sum in the node uses its entire squared norm $ts(s/|S|)$ on these rows, so no outside index agrees up to sign with a displayed row on those columns. One internal pair shows that all these columns lie in a single child, since their product on that pair is constant. Thus **every** partner lies inside the displayed set.

For every tested $\alpha$ all its selected columns lie in a single child by the same fixed pair. For any paired indices from bundles $x,x'\in S$ the difference of the corresponding root bits there is $\alpha(x+x')$. It is zero for every pair in the child of $\alpha=0$ and one in the other child. Thus $\alpha(x+x')$ is independent of the pair for each basis functional, so $x+x'$ is a common vector $v\in S$. It cannot be zero since the zero bundle projects to projectively equal rows, which cannot be a pair. Therefore enlarge $E$ by $v$ in both children. Each bundle still has $t$ distinct projected indices, and the matching across $v$ has constant difference on each child. The old assertion for $E$ transports the matching and its difference to every coset.

For the count at either child and $S$ transverse to the new space, the $t|S|$ projected indices are distinct. At most $(s/2)/|S|$ child columns can agree on the prescribed signed pattern there, by the same squared norm bound. Both counts must attain this bound by the parent equality. This completes the induction. At each leaf there are just $t$ indices so $E=G$. The matching differences are additive by composition, and the zero bundle is constant. Hence (2) holds everywhere. The one family of complements works independently of the tree depth.

## 2. A short test on a tall two-stage table

Consider a $q\times n$ table, $q=tn$, with orthogonal sign columns. Use projective row signatures, always including a common column anchor, equivalently dephase. Suppose the multiset of rows admits a translation space $D_0$ of size $m_0$ on these dephased rows. Group columns by the bit they add under each translation, a functional on $D_0$. Assume all $m_0$ groups have the same size $v_0=n/m_0$ and each group is an affine space of full **dephased** bit columns. Neither the group nor its size nor the partition is supplied. These conditions allow repeated rows, and allow distinct projective rows with small distance.

This is a tall binary tree. Index copies of equal rows consistently to let the translations act freely and choose representatives. On each column group the representative table has orthogonal columns and is affine in the inner column coordinates. Its signed character rows have uniform multiplicity $t$ by Walsh inversion on the column inner products. Thus it is a Walsh table with each row repeated $t$ times up to signs and order. Factoring the common translations as an outer Walsh stage and splitting both Walsh stages bit by bit gives the claimed tree.

In $\widetilde O(q)$ time we obtain a panel of polynomial logarithmic size having at least one of these two properties.

1. Some projective signature on the panel has multiplicity not divisible by $t$.
2. Projective equality on the panel implies projective equality on **all** $n$ columns.

Adding more columns preserves the alternative. We can run all powers-of-two guesses for $m_0$ within caps and take the union. On inputs outside the promise, return any short panel within the time bound. Here is the proof for the true guess.

### Start with a homogeneous cell

Each full projective row type occurs at most $t$ times by the squared norm bound. Follow smaller cells as in the [singleton procedure](two-groups.md), but inspect up to $t+1$ full rows of the current cell at a time. Unless the entire cell is a single type this suffices to find two different dephased rows. Split on a distinguishing column and continue in the smaller nonempty cell. Each step costs $O(q)$ since $(t+1)n\le 2q$. In at most $\log_2 q$ steps there is a cell of a single type.

Call the observed labels $\delta$. If any cell size is not divisible by $t$, return this panel with the anchor. Otherwise the chosen cell has size $t$. Take the multiset period group $F$ of the labels. The image of $D_0$ is injective since a translation preserving the chosen cell of one type is trivial. For the chosen label $z$, all labels $z+f$ with $f\in F$ have $t$ rows. Apply Section 1 to these bundles. If it detects a mismatch at $y$, read $y$ on all the bundles. Any heterogeneous bundle gives property 1 by adding $y$ to the original panel. Otherwise the actual bit is a function of $f$ with constant derivative under each element of $D_0$. Its constant-derivative space is proper since (2) failed. Cut to this smaller space by the [Walsh coefficient test](two-walsh.md) and repeat. At most $\log_2 q$ cuts suffice.

### A spanning sample

On a pass, write $\ell_y$ for the resulting labels on $F^*$. They are uniform and restrict to the true column group on $D_0$. Each true column group maps affinely **onto** a coset of the annihilator of $D_0$. Take a list of $\widetilde O(m_0)$ labels spanning all such cosets on intersection, using the [affine hitting construction](dispersers.md) at one lower dimension, with the whole space for singletons.

Use a row sample $R$ meeting every $D_0$-orbit of observed labels, keeping every physical row over a sampled label. On each $F$-orbit of labels use a list hitting all cosets of every subgroup of size $m_0$, as in [two groups](two-groups.md). Thus $|R|=\widetilde O(q/m_0)$. Each selected $\ell$-fiber is affine within one true group. It remains separated on $R$ because column differences within the fiber are unchanged by the true translations. Collision pivots as in [two hidden stages](two-walsh.md) learn an affine basis of each selected fiber in $\widetilde O(q/m_0)$ per label. In fact a fiber contains at most $v_0\le q/m_0$ columns, and each separating coordinate increases the number of independent affine tests by one. Denote by $S$ the union of these bases. It spans each true column group since the full preimage of a spanning set under a surjective affine map spans the domain. We have $|S|=\widetilde O(m_0)$. Read $R\times S$.

### Extract the short panel

For each sampled $\delta$-cell group its rows by their complete $S$ signatures. This exactly determines projective row types within a cell because $S$ spans each group and we dephased. No type can occur in different cells. If some group of equal signatures has size smaller than $t$, a short witness is enough. Keep only distinct $S$ signatures whose counts are nonzero modulo $t$. While at least two remain, pick any coordinate splitting them, keep the smaller nonempty side and remember the coordinate. At the end there is a pattern on at most $\log_2 q$ coordinates whose count in this cell is nonzero modulo $t$. Return these coordinates, the original $\delta$ columns and the column anchor. Any excluded signatures with count divisible by $t$ have no effect.

Otherwise every full type in the sampled cells has multiplicity $t$, hence so does every type by translation. Distinct types are now orthogonal by saturation of the signed sum bound, so they differ on half the columns in dephased signs. At least $m_0/2$ true groups see a difference, and each contributes a distinguishing column in $S$. Use the [greedy separator](two-groups.md) within the sampled $\delta$-cells, keeping one row per distinct type in counting the colliding pairs. A polynomial logarithmic number of columns from $S$ suffice by averaging, and each step costs $\widetilde O(q)$ by the child-size count. They separate within every $\delta$-cell since simultaneous translation into a sampled cell preserves differences. Include the $\delta$ columns and anchor. This proves property 2. In the other branch the selected cell witnesses property 1. For $t=1$ only the second branch is needed. All Walsh transforms, array lengths, list construction, sorting, caps and lookups fit the claimed time.

## 3. Keeping the candidate shifts or finding a cut

At the root, dephase the whole table and construct the [singleton label](two-groups.md) $z$ using a list of physical columns. Denote the row labels by $\delta_i$ and the multiset period group initially by $G$. All genuine row translations $K$, containing $D$, inject into $G$. Maintain this inclusion throughout. For $g\in G$, let $r(g)$ denote the unique row with label $z+g$.

Apply Section 1 with one row per bundle, writing $h_y(g)=M[r(g),y]+M[r(0),y]$. A mismatch at a column $y$ lets us cut to the constant-derivative space of $h_y$ as in [two hidden stages](two-walsh.md). The space contains $K$ and is proper since $h_y(0)=0$. Restart after a cut. After a pass define the physical fibers
$$
 F_\lambda=\{y:\lambda_y=\lambda\},\qquad N=|F_\lambda|=d/H,\qquad H=|G|.
$$
Each fiber belongs to one true $c$ since $\lambda_y|_D=c$. The following facts describe the remaining hidden structure.

### A subgroup for each outer group

Fix $c$ for the argument. Project the rows $r(g)$ to the $u$ rows of $B_c$. The induced projective row map is an injection on $G/D$. The middle shifts by $b$ act projectively on $B_c$, freely, in sets having fixed $w$. For every $\lambda$ extending $c$, the $N$ columns of $F_\lambda$ agree up to sign on the $H/P$ projective rows in this injection. This is saturation, since $N(H/P)=Q$. Equivalently one may take one physical representative per $D$-orbit including a complementary section through $r(G)$, and use column orthogonality on that square table.

If a middle shift sends one of the displayed projective rows to another, the ratio between the two rows is constant on every $F_\lambda$ in $c$. On any other starting row the same shift changes the ratio by at most a global sign, by (1). Thus it permutes the whole displayed set by saturation on even one $F_\lambda$. For any two such paired rows of the displayed set, their ratio as a function of $\lambda$ is evaluation at the difference of their two $G$ indices. Since the ratio for the given middle shift is fixed up to sign, these differences agree modulo $D$ by varying $\lambda$ over all extensions of $c$. Therefore the middle shifts that preserve this set form a subgroup $B$ acting by translations on $G/D$. Its preimage in $G$ is denoted $E_c$, of size $P e$ where $e=|B|$. Inside $r(G)$, equality of $w$ is exactly equality modulo $E_c$.

For any $j$ the map $v\mapsto\lambda_{(c,j,v)}$ is affine, constant upon restriction to $E_c$ because there $w$ is unchanged. Its image is the **whole** affine fiber of that restriction. Indeed $r(G)$ contains $H/(P e)$ distinct $w$ values. The rank of the map to column labels is at least $\log_2(H/(P e))$ because the matrix of linear coefficients has $H/(P e)$ distinct rows $\sigma_{cj}(w)+\sigma_{cj}(w_0)$, where $w_0$ comes from $r(0)$. This is the dimension of the allowed image. The restriction to $E_c$ distinguishes exactly $j|_B$, up to a fixed affine relabelling, by (1).

Consequently on one $F_\lambda$ the columns, after dephasing on the restricted table, form $C/e$ affine groups, one per compatible $j$, of equal size. After projective dephasing the row multiset has the $C/e$ middle translations modulo $B$. They are genuine because shifting $b$ adds the same bit $b_{\rm shift}\cdot(j+j_{\rm anchor})$ to each row, and these bits distinguish the column groups. The same facts hold if we take one row per outer $D$-orbit. They also hold if we take one row per orbit of the local shifts changing $a$ arbitrarily and changing $b$ by $B$. Each such orbit is projectively constant on $F_\lambda$ and equally large. On these restrictions column orthogonality still holds by dividing out equal copies. Thus Section 2 applies to all three row lists.

### Establishing the permutation

Apply Section 2 first to all physical rows against $F_0$. For the panel $W$ returned, extend the $\delta$ labels by the actual bits on $W$. Require all $g\in G$ to preserve this multiset by the shifts $(g,(\lambda_y(g))_{y\in W})$. Testing a basis suffices. A failure gives a cut retaining $K$. For example, for a label with unequal counts under a failing shift consider its multiplicity as a function on the $G$-orbit of that label. Its period space contains $K$ and omits the failing shift.

On a pass, all projective $W$ signatures occur a multiple of $H$ times, since each label orbit has size $H$ and preserves that signature. Section 2 then implies that $W$ distinguishes full projective row types on $F_0$. Their multiplicities are at most $H$ by orthogonality and hence exactly $H$. Within each such type the extended labels are distinct since the orbit already has size $H$. This gives a known action $\pi_g$ on **all** physical rows by label translation. It extends the genuine shifts and commutes with them. In particular each $\pi_g$-orbit has size $H$, and the known projective classes on $F_0$ are these orbits.

### The tests at each scale

For every power $U$ of two up to $H$, choose a list $J_U\subset G^*$ of size $\widetilde O(U)$ whose intersection with every affine flat of dimension $\log_2(H/U)$ spans that flat. Also choose a polynomial-size list of complements in $G$ for all spaces of size $U$ by rank dispersers. In each known $\pi$-orbit use a fixed origin and take the points of a listed complement. Together these are a physical list $R$ of $d/U$ rows, a transversal to any size-$U$ subgroup complementary to the listed space.

For every $\lambda\in J_U$ and each listed complement, run the capped Section 2 procedure on $R\times F_\lambda$ to obtain a short panel. For each basis generator $g$ of $G$ check
$$
 M[\pi_g(i),y]+M[i,y]=\lambda(g)                   \tag{3}
$$
on $i\in R$ at the panel columns. A witnessed failure here is unconditional, even on a bad guess of a subgroup size or complement. On $G$ form $x\mapsto M[\pi_x(i),y]+\lambda(x)$. Every genuine shift is a period but $g$ is not. Cut to its period space and restart the entire construction. Each cut thus makes strict progress and retains $K$. The schedule costs $\widetilde O(d)$ because $|J_U|\cdot d/U=\widetilde O(d)$ and all other repetition counts are polynomial logarithmic. To generate the sampled rows within this bound, construct the $\pi$ orbits once and use indexed lookup at the complement points only. Likewise use indexed lists of the $F_\lambda$, each of size $N\le d/U$.

Why does a pass prove (3) everywhere? First consider a single $F_\lambda$ in a true group $c$, at a scale $U$ for which a subgroup $E\le G$ of size $U$ is **already** known in the proof to act correctly on that group. Suppose also that $R$ is a transversal for this subgroup on which the hypotheses of Section 2 hold. Then (3) for each tested panel column extends to every physical row, since both entries gain the same bit under $E$. Thus on these columns every $\pi$-orbit has a single projective signature. On $R$ its multiplicity is therefore a multiple of $H/U=(d/U)/N$. Section 2 proves full projective equality on $F_\lambda$ for rows on $R$ with equal projective panel signatures. The same holds globally by the $E$ action. Since the panel includes an anchor, (3) follows on the **entire fiber**, for all generators and hence every $g$.

At scale $U=P$ use $E=D$. One complement works, so every fiber in $J_P$ passes in full by the preceding paragraph. In each such fiber the projective row classes are exactly the $\pi$-orbits, by their size and the orthogonality bound. Fix any $c$. Consider any physical row $i$ and another $i'$ differing in the coordinates of (1) by any change of $a$ and by a shift $\beta\in B$ of $b$, with $w$ fixed. On all $y\in Y_c$ their bit difference is
$$
 \lambda_y(v_\beta)+\text{constant}
$$
for some lift $v_\beta\in E_c$ of the action of $\beta$ on $G/D$. Indeed compare with the same middle shift on the displayed rows and use (1). In particular the two rows are projectively equal on each $F_\lambda$ in this group. There is at least one tested such $\lambda$, so $i'=\pi_h(i)$ for a unique $h\in G$. On **every** tested $\lambda$ extending $c$ the difference is $\lambda(h)$ by (3). Since $J_P$ affinely spans that entire set of extensions on intersection, the equality holds over every $Y_c$ column, and $h+v_\beta\in D$. In particular $h\in E_c$. There are exactly $P e$ choices of $i'$, exhausting the $E_c$ orbit. This establishes the correct action of $\pi_{E_c}$ locally on all $Y_c$ and identifies its row orbits as precisely the local orbits described above.

At scale $U=P e$ take $E=E_c$ for this $c$. Section 2 now applies on the good transversal and we get all of (3) on the fibers of $J_{P e}$ within $Y_c$. For each fixed middle $j$ the image of $v\mapsto\lambda_{(c,j,v)}$ is a flat of exactly the targeted dimension. All preimages of the spanning intersection with $J_{P e}$ span the full $v$-space. For each row and generator the difference from (3) is affine in $v$ by (1), so (3) holds on every middle group. The argument works for each $c$ independently, even if $e$ differs from one group to the next. The two scales establish soundness of the **same** schedule and need no feedback between them.

There can be at most $\log_2 d$ cuts in total. On termination $G$ gives exactly $K$.

## 4. Compilation

Group columns by their functional on $K$ and retain one row per orbit. As in the [period factorization](tensor.md), each resulting square table is Hadamard. Within an original $c$, the shifts $K/D$ act as genuine projective row shifts of $B_c$. For injectivity, if some $g\in K$ acts trivially on these projective rows, $g$ sends one physical row into its original $D$-orbit and therefore belongs to $D$. Add the middle shifts to $K/D$ in the projective translation group. Modulo $K/D$ they act on each new inner table. This quotient action is by projective translations since the original shifts commute and multiply each row by a fixed sign vector up to an overall row sign. It is free since a nontrivial shift in the quotient moves each orbit. Its column groups are exactly the simultaneous restrictions to the larger shift group. They are therefore each contained within one $j$ and cut out there by affine conditions on $v$, from differences of two physical rows.

After taking representatives for these additional translations the resulting tables are square Hadamards on an affine space of columns, with signed character rows after the common column signs are removed. They are signed permuted Walsh by orthogonality. Thus the inner tables after taking out $K$ have the two-stage promise. Run the existing [two-stage learner](two-walsh.md) separately on them, with total order $d$. The outer stage is Walsh on $K$. Apply [weighted composition](compact.md) and reverse the input signs and permutations.

The argument for the initial projected orbit uses arbitrary row-split depth. For the full reconstruction the short-panel lemma uses a **single** translation space with affine column groups on each projected fiber. Additional hidden stages can leave nonaffine groups on those fibers, and a column split can send the proposed rows to different children. Neither unrestricted H1 nor arbitrary mixed trees are established here.

## Small example and boundary

Take $d=64$ and put row coordinates $(a,b,w,z)$ on the low to high bits, with lengths $1,2,1,2$. Use the corresponding column coordinates $(c,j,x,v)$ and table
$$
 a c + b\cdot j + w x + z\cdot v + w\mathbf 1_{z=11}\mathbf 1_{c=1,j=11}.
$$
The extra term is an innermost row sign. Consider a proposed orbit $G$ varying the first four row bits, with the reference at $z=00$, and the corresponding translation action on all rows. The proposed reference orbit is exactly linear with $\lambda=(c,j,x)$. Here $P=2$ and $e=4$. A finite substitute for $J_U$ is the set of $\lambda$ of weight at most $1+\log_2 U$. Each consistent rank-$r$ linear system admits a solution of weight at most $r$ by choosing independent columns, so this list has the claimed spanning property. At $U=2$ it misses the whole changed middle group. At $U=8$ it catches the false $w$ shift and the cut keeps exactly the $a,b$ directions. This is a test of the two scales at a proposed group. It does not require those particular initial labels to be chosen by the singleton procedure.

Run `python3.11 -B three_walsh_check.py` in this directory. The replay tests that boundary, a 32-by-16 example requiring a multiplicity witness in the sampled cells, 96 orbit tests in a seven-level tree, 48 tall tables, and 56 scrambled three-stage examples through order 64. The seeds for the latter three tests are 4851, 33 and 33305. It compares the recovered group against exhaustive periods and checks all reconstructed signs, including the previously implemented two-stage children. It counts 5,734,962 reads with repeats on the three-stage examples. Finite substitutes include exhaustive period tests, coordinate complements and the weight lists above, with no claim about their asymptotic running time.
## Separation from two stages

For any two-stage input, the column groups for the **full** row translation space must be affine after dephasing. They refine the original groups by affine conditions, as in [the two-stage proof](two-walsh.md). The replay's order-32 example $A$ uses two independent scrambled two-stage blocks of order 16 with outer size two, with seed zero. It has two row shifts including the identity. One corresponding 16-column group has affine rank seven instead of four. On the transpose the shift count is one and the single group has affine rank twelve instead of five. Thus neither orientation is two-stage. The script checks orthogonality, translation counts, affine ranks and reconstruction.

For even $r\ge 2$, put $n=32^r$, $h=5r/2$ and tensor $A^{\otimes r}$ with the order-$n$ two-stage example
$$
 T[(a,u),(c,v)] = a\cdot c+u\cdot v+\mathbf 1_{0\ne u=c},
 \qquad a,u,c,v\in\mathbb F_2^h.
$$
The order $d=n^2$ tensor is still three-stage by taking products stage by stage, inserting a trivial stage on the last factor. For dephased tensors a row is the sum in bits of two rows on separate variables, uniquely recovered at the other anchor. Thus the translation spaces are products, and restriction groups are Cartesian products in independent coordinates. In particular an affine failure in one factor survives by projection, in either orientation.

The only row shifts of $T$ change $a$. Indeed any row translation must change $u$ by a fixed $b$ by reading the $v$ coefficients. For $b\ne0$, compare the translation differences at $u=0$ and at some $u$ distinct from $0,b$. The indicator terms would have to sum to a linear function in $c$, yet their support is $\{b,u,u+b\}$, of size three. Swapping the two coordinates on each axis identifies the transpose of $T$ with $T$. Thus the product of row and column shift counts for the tensor is $2^r n=d^{3/5}$. The representative rectangle in [two groups](two-groups.md) would have size $d^{7/5}$. Restricting to the indicator slice of $T$ gives dephased binary rank at least $2^h-1=d^{1/4}-1$. This separates the structural promises. It gives no lower bound for learning tensor products by another method.
