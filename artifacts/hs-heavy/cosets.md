# Finding coupled changes from a large flat or a short list of sizes

The [coupled recovery algorithm](pieces.md) needs two kinds of witnesses. Its initial list must hit a change in any nonempty closed remainder. After a changed column has been read, a short list of rows must represent every multiplier changing that column. The two jobs can use different properties of the rows.

Use the same raw Walsh reference $W_{y,x}=\chi_y(x)=(-1)^{y\cdot x}$ on $G=\mathbb F_2^m$, $n=2^m$, and scalar access to a raw sign Hadamard $A$. Initially both axes are labelled. Write $A_{y,x}=W_{y,x}\sigma_y(x)$. Let $D$ contain all changed rows. We may include unchanged rows in $D$. No part of the partition of $D$, or even $D$ itself, is supplied.

## Three promises

Each of the following suffices for deterministic recovery of an exact linear circuit in $\widetilde O(n)$ charged work. Use upper bounds for the parameters. Here $p,L\ge1$ are polylogarithmic in $2n$ and $a$ is a fixed nonnegative integer. A polynomial indicator means a binary polynomial of degree at most $a$ in the row bits, required to give the indicator only on $D$.

1. **Large flats within the parts.** Partition $D$ into at most $p$ parts with a common multiplier on each and polynomial indicators. Each part $C$ contains a flat of size at least $|C|/L$. Its affine hull can be much larger.
2. **Different partitions for geometry and multipliers.** Partition $D$ into at most $p$ affine flats, and separately into at most $p$ parts with a common multiplier on each. Both partitions have polynomial indicators. The multiplier can vary within every flat.
3. **Few sizes or few flats.** Partition $D$ into at most $p$ disjoint affine flats with a common multiplier on each. Write $c_r$ for the number of flats of size $2^r$. Assume a supplied polylogarithmic upper bound $B$ on
   $$
                    p\prod_{r=0}^m(1+2c_r).
   $$
   No indicator hypothesis is needed. A bounded number of distinct sizes suffices for polylogarithmic $p$. Arbitrary sizes work for $p=O(\log(m+2))$, since the product is at most $3^p$.

In all three cases the cost includes preprocessing and all sign reads. For $m_0\ge1$ real inputs, [signing from a circuit](../kh-sprint-2026-12-19/h1/circuit.md#statement) gives one shared mask at the [HS bound](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and the exact transformed outputs in $\widetilde O(m_0 n)$ work, under the project's [exact-real convention](../kh-sprint-2026-12-19/h1/scan.md#statement). The last section hides one permutation and both sets of signs under a density bound.

## Separating the address choices on the two axes

Call a nonempty set $S$ of changed rows closed if every actual row in it belongs to the real span of the Walsh rows in $S$. The remainders of interest are unions of entire multiplier classes. For a row $y\in S$ with multiplier $\sigma$, put
$$
               f=(1-\sigma)/2,\qquad c_v=\sum_x f(x)\chi_v(x).
$$
Since $W_y-A_y=2\chi_y f$, closure gives
$$
                  y+\operatorname{supp}c\subseteq S.                 \tag{1}
$$

For each $0\le r\le m$, generate all pairs $R,T:G\to\mathbb F_2^r$ from two copies of the [rank disperser list](../../drafts/rank-dispersers-and-hadamard-signing-v2.tex), keeping only maps of full row rank. For either list some map is injective on any prescribed subspace of dimension at most $r$, by extending that space to dimension $r$ first. For $r=0$ take the zero map. For each pair use all cells
$$
            (y,T^\top w+t),\qquad R y\in P_r,\quad
            w\in\mathbb F_2^r,\quad t\in Z.                          \tag{2}
$$
The row fibers are listed by binary elimination. There are exactly $2^{m-r}$ rows per syndrome and $2^r$ choices of $w$. Thus polynomial-size, polynomial-time lists $P_r,Z$ in $m+1$ cost $n\,\mathrm{poly}(m+1)$ including address generation. The good maps, the successful dimension and the particular row need never be identified.

Fix a sampled row $y\in S$. If all its samples in (2) agree, inversion in $x$ followed by Walsh orthogonality in $w$ gives
$$
                \sum_{v:Tv=b} c_v\chi_v(t)=0
                   \qquad(b\in\mathbb F_2^r,\ t\in Z).               \tag{3}
$$
The next two arguments contradict (3) in different ways.

### A common flat makes each bucket sparse

Suppose $S$ contains a flat $Y=y_0+U$ of one multiplier with $|S|/|U|\le H$, where $H$ is a given polylogarithmic bound. In promise 1 take a largest part of $S$ and use $H=pL$. In promise 3 take a largest flat of $S$ and use $H=p$.

Take $r=\dim U$, $P_r=\{0\}$ and maps $R,T$ both injective on $U$. There is a row $y\in Y$ with $Ry=0$. Applying (1) on **every** row of $Y$ shows that $y_0+v+U\subseteq S$ for every supported $v$. Distinct such cosets are disjoint. Thus the spectrum lies in at most $H$ cosets of $U$. Each bucket in (3) has at most one point per coset.

Take $Z$ with bias at most $1/(2H)$, so the absolute average of every nonconstant character is that small. Choose $\xi$ maximizing $|c_\xi|>0$ and set $b=T\xi$. Multiply (3) by $\chi_\xi(t)$ and average over $Z$. The term $c_\xi$ cannot be cancelled because the other terms together have magnitude at most $(H-1)|c_\xi|/(2H)$. This proves the required hit. It uses no separation of multipliers.

For a bias bound $\epsilon$, the [binary field construction](../kh-sprint-2026-12-19/h1/rank2.md#1-a-universal-list-of-pairs-with-a-density-guarantee) uses a field of size $q$ the least power of two at least $\max(2,m/\epsilon)$. Take the $m$ bits $\ell(b a^i)$, $0\le i<m$, over all pairs $a,b$ in the field, with $\ell$ any nonzero binary linear functional. For each nonzero character, averaging in $b$ kills all terms except roots of a nonzero polynomial in $a$ of degree below $m$. Constructing the field by exhaustive irreducibility tests and listing the multiset take $\mathrm{poly}(m+1,1/\epsilon)$ time. Order one can always be read directly.

### A flat can carry many multipliers

Under promise 2 take $P_r$ and $Z$ to be the Hamming balls of radius $a$ about zero in their respective cubes. Let $Y=y_0+U$ be a largest geometric flat meeting $S$, $r=\dim U$. Pick a multiplier part $C$ meeting $Y\cap S$. On $Y$ a good $R$ with injective restriction to $U$ gives affine coordinates. The indicator of $C$ is a nonzero polynomial of degree at most $a$ in these coordinates. It cannot vanish on $P_r$, since the coefficient of each squarefree monomial is the binary sum of the values on subsets of its variables with all other bits zero. Thus there is a sampled row $y\in C\cap Y\subseteq S$. This works even if most of $Y$ has already been learned.

Choose $\xi$ with $c_\xi$ odd after dividing the vector by its largest common power of two. Let $Y'$ be the geometric flat containing $y+\xi$. By (1) it meets $S$ and has dimension at most $r$. Choose $T$ injective on its direction. The bucket $Tv=T\xi$ meets $y+Y'$ only at $\xi$. With $d_v$ the divided coefficients in this bucket, (3) implies
$$
              \sum_{v:Tv=T\xi} d_v \prod_{i\in J}v_i=0
                          \qquad (|J|\le a)
$$
over the integers, by expanding $v_i=(1-\chi_v(e_i))/2$. Reduce modulo two and combine the equations using the polynomial indicator of $Y'$ evaluated at $y+v$. Only the odd term survives. This reuses the [parity test](pieces.md#a-list-that-finds-a-change-in-a-closed-set) while allowing the polynomials selecting rows and resolving frequencies to come from different partitions.

For example take $m=2s+1$ and on the hyperplane $y_m=0$ multiply by
$$
            (-1)^{\sum_{j=1}^s y_{2j-1}y_{2j}}\,\chi_{e_1}(x)
                  \qquad (s\ge1).
$$
Leave the rest unchanged. This exchanges row pairs within the hyperplane and assigns row signs. The two labels have degree-two indicators there. A flat of constant label has direction isotropic for the polar form of the quadratic, since taking two differences along the flat gives zero. The form pairs the $s$ disjoint coordinate pairs and is nondegenerate in $2s$ dimensions, so an isotropic space is contained in its orthogonal complement and has dimension at most $s$. Hence no partition into polylogarithmically many common-multiplier parts can have the relative flat sizes in promise 1 for polylogarithmic $L$. This separates the hypotheses. The example itself is a signed permutation of Walsh.

## Finding all representatives in one changed column

Read a column containing a new discrepancy and form the nonempty set $E$ of all rows disagreeing with Walsh there. In promises 1 and 2 a binary row basis of degree-at-most-$a$ monomial evaluations on $E$ meets every represented multiplier part, as in [the discovery step](pieces.md#turning-discoveries-into-all-the-labels). This needs no information about the geometric partition.

For promise 3, $E$ is a disjoint union of unknown whole flats. We construct a short list meeting every one, even the smallest. The obstacle is that uniform sampling on $E$ may assign negligible mass to a small flat.

**Recovering prefixes across gaps.** In the proof only, order these flats by decreasing size, with ties arbitrary. For each occurring size $h$, write $T_h$ for the total size of all strictly smaller flats in $E$. Put a cut after the size-$h$ group if $T_h<h/2$. The prefix at such a cut can be recovered by rounding every unnormalized Walsh coefficient of $1_E$ to the nearest multiple of $h$ and inverting. Indeed every size-$k$ flat contributes $0$ or $\pm k$, and $h$ divides every retained $k$. The absolute contribution from the tail is at most $T_h$. The rule requires strict inequality. The algorithm tries all powers of two through $n$, breaks ties deterministically and retains every Boolean result supported in $E$, as well as the empty prefix. All transforms, tests and rounding by binary search use $n\,\mathrm{poly}(m+1)$ work on integers of polynomial magnitude, with exact division for inversion.

**Every flat is visible on some suffix.** For a given target flat of size $h$, use the last cut strictly before its size group, or the empty prefix. Starting with the group of size $h$ and everything smaller gives mass at most $ph$. Moving backwards across a size $2^r>h$ without a cut adds at most $c_r2^r\le 2c_r T_{2^r}$, so the accumulated mass grows by at most a factor $1+2c_r$. Thus on the suffix obtained by removing this prefix, the target flat has relative mass at least $1/B$. The bound for all of $D$ also bounds every column restriction.

For each nonempty candidate suffix $F$ use the [conditional sampler for a known subset](../kh-sprint-2026-12-19/h1/flats.md#testing-the-moving-prediction) with error $\eta=1/(2B)$. This gives $O(B^2(m+1))$ points of $F$ approximating every character average on $F$ to within $\eta$. For clarity, let $\mu_v$ be the true average and $D_v$ the sum of $\chi_v(z)-\mu_v$ on points already chosen. At each step minimize $\sum_{v,\pm}\exp(\pm\eta(D_v+\chi_v(z)-\mu_v))$ over $z\in F$. The uniform average increases the current potential by a factor at most $\exp(\eta^2/2)$ by the bounded-variable exponential estimate. Thus after $N>2\ln(2n)/\eta^2$ choices the potential is below $\exp(N\eta^2)$, giving the error bound. Each trial potential is a constant plus a linear combination of the characters in $z$, since their values are signs. A Walsh transform evaluates all trials together, at $O(n(m+1))$ work per choice. The indicator of a flat is an average of signed characters from the annihilator of its direction. Hence the empirical mass of the target is positive on its qualifying suffix. This pays for every representative in the charged model.

For example take $E=\{0,\ldots,7\}\cup\{8,9\}\cup\{15\}$ at order 16. Rounding at eight recovers the first flat since the remaining three points contribute at most three to any coefficient. The two-point group has a tail of size one. At frequency zero the coefficient 11 is exactly between 10 and 12, so one cannot rely on rounding at two. The suffix after the eight-point flat already gives the singleton mass $1/3$.

**A limit on choosing representatives from one column.** For $2\le p\le m$, fix a subspace $U$ of codimension $p-1$ and a nonzero $v\in U$. On one unknown coset $F$ of $U$ take $\sigma_y=-\chi_v$, and take $\sigma_y=-1$ elsewhere. This negates Walsh and permutes the rows within $F$ by translation by $v$. The complement of $F$ is a disjoint union of $p-1$ flats, classified by the first failed equation in an independent defining system for $F$. Column zero gives $E=G$ for every choice of $F$. A list based on this column alone that must represent every multiplier therefore needs to meet all $2^{p-1}$ possible cosets. For arbitrary sizes the growth condition $p=O(\log(m+2))$ has the right order for a polylogarithmic list of this kind. A second column $x$ with $v\cdot x=1$ identifies $F$, so this argument gives no comparable lower bound on general discovery.

## Completing recovery

Read all representative rows and choose a distinguishing column for each pair of distinct multipliers seen. Reading those columns on $E$ labels every row in $E$. All rows sharing one of those multipliers were in $E$, since the first column changed for every one of them. This learns entire multiplier classes.

Use a new discrepancy from (2) whenever available. Otherwise, for each known class $I$ with multiplier $\sigma$, compute $1_I*1_{\operatorname{supp}\widehat\sigma}$ by exact XOR convolution. A hit outside the known changed rows forces another changed row by orthogonality. If there is no such hit the known rows span exactly the corresponding Walsh subspace, so the remaining changed rows are closed, being perpendicular to that subspace and to the unchanged rows. A nonempty remainder contradicts the hit property of (2). There are at most $p$ successful steps. One modulated Walsh transform per multiplier, including the trivial one, gives a circuit with $O((p+1)n(m+1))$ gates and wire incidences.

## Hiding a permutation and both sets of signs

Suppose the row labels alone are supplied and the raw sign table is
$$
              A_{y,j}=a_y b_j\chi_y(x_j)\sigma_y(x_j)
$$
with $x_j$ an unknown bijection and both sign families unknown. Suppose $D$ as above is a disjoint union of at most $p$ affine flats, and $|D|/n\le1/4-\delta$ with $1/\delta$ polylogarithmic and a positive lower bound on $\delta$ given. This geometry is already present in promises 2 and 3. Under promise 1 it is an extra assumption on $D$ as a whole.

Use a multiset $Z$ of bias at most $\delta/(2p)$ and read every row in $Z$ and $Z+e_i$ for all $m$ unit vectors. On every translate of $Z$ the fraction in $D$ is at most $1/4-\delta/2$, by the signed-character expansion of each flat indicator. Fix one physical column $j_0$ and write $P_{y,j}=A_{y,j}A_{y,j_0}$. For a strict majority of $z\in Z$, neither $z$ nor $z+e_i$ lies in $D$, so
$$
          P_{z,j}P_{z+e_i,j}=(-1)^{(x_j+x_{j_0})_i}.
$$
Take these majorities to obtain the labels $x'_j=x_j+x_{j_0}$. The majority of $P_{z,j}\chi_z(x'_j)$ then gives $b_j b_{j_0}$. Reading column $j_0$ on all rows allows every later probe to be normalized in this way. In the new coordinates the multiplier is $\sigma_y(x_j)\sigma_y(x_{j_0})$, still constant on every original multiplier part. Entire labels can merge or become trivial, which is why $D$ may contain unchanged rows. The original partitions remain valid. All preprocessing fits the same bound. Restoring the recorded row signs, column signs and physical column order adds only linear circuit size.

This transfer still uses one labelled axis. At density $1/4$ two disjoint exceptional translates can cover half the sampled pairs even under uniform sampling. A next question is how to find a suitable reference labelling when the physical rows are permuted as well, without a small total number of changed cells.
