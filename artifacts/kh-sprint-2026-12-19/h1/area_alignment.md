# Finding a Walsh center from scattered changes

Fix $K\ge1$. Let $d=2^k$. The supplied sign Hadamard, written in bits, differs in at most $Kd$ positions from
$$
 M^*_{ij}=a_i+c_j+x_i\cdot y_j,\qquad x,y\text{ permutations of }\mathbb F_2^k .
$$
All coordinates and signs are hidden. Write $M$ for the input bits and $E$ for the set of changes. This note produces **a** signed and permuted Walsh table within $O_K(d)$ of the input deterministically in $d\,\mathrm{poly}_K(k+1)$ probes and word operations. We never assume the original center is unique. [Exact reconstruction](area.md) requires a further step. The method extends [alignment with exceptional lines](alignment.md). Here every row and column might initially be touched.

## Consequences of the affine expansion

By [the Fourier bound and Sanders decomposition](trade_rank.md#why-the-changed-signs-have-a-short-affine-expansion), in the true stripped coordinates $E$ is determined by membership in a constant number of affine flats in the **joint** row and column space. Fix an integer $C=C(K)\ge1$ large enough for the following two consequences.

1. On any row with $t$ changes the changed labels lie in a union of at most $C$ affine flats in column space, each of size at most $Ct$. The same holds for columns. Indeed restrict to that row and use the nonempty membership patterns and their enclosing intersections as in the cited argument.
2. On any $b$ specified rows, the possible $b$-bit error patterns as the column varies number at most $(b+1)^C$. Each original flat can be written as $Px+Qy=e$. On the given rows it selects a single fiber of $Px$, possibly empty. Combine the membership vectors for all original flats. Taking differences with an anchor cannot increase this count.

These facts neither prescribe the flats nor require finding them. All constants below can use any sufficient fixed bound $C$. They do not vary with the order.

## Panel sizes and samples

Use
$$
 q=\lceil4(C+1)\log_2(k+2)\rceil,\quad n=2^q,\quad t=6q,\quad
 \tau=d/n^4,\quad R=2\lceil K n^4\rceil+1 .
$$
A light row has at most $\tau$ errors. At most $K n^4$ rows are not light. Run $R$ attempts with disjoint inspected row indices. This includes every anchor and candidate, even those discarded. Crossings of column probes and reads for decoding do not reserve a candidate index. Every attempt inspects at most $1+kt$ rows in building its panel. For sufficiently large $k$, $R(1+kt)<d/4$, so fewer than a quarter of the rows have been used. A strict majority of attempts inspect only light rows, even when a failed attempt stops early.

When a sample in $p$ bits is needed, $p\ge k-q$. Use the [distinct field construction](outliers.md#constructing-the-sample-and-accounting-for-fallback) with field size the least power of two $Q\ge n(k+1)$ and first $2\log_2 Q$ bits reserved. For large $k$ these fit. Every nonconstant character has average of magnitude at most $p/Q\le1/n$ on this set $S_p$ of $Q^2$ labels. Every affine flat has sample proportion at most its uniform density plus $1/n$, by the character expansion of its indicator. This holds on every translate of the sample. All uses are deterministic.

The size comparisons and small-error estimates below are required only for sufficiently large $k$ depending on the fixed constants. One may check the indicated inequalities before starting and for the bounded remaining sizes use a full scan and exhaustive search for a closest signed and permuted Walsh center. This is a finite cost depending only on $K$. Thresholds involving powers of two can use integer ceiling comparisons.

## Building one panel

Start at a fresh anchor $a$. After selecting $p$ further rows, the observed label $L_j$ consists of their bits in column $j$ plus the corresponding anchor bit, over the binary field. Read the selected rows in full. For the proof consider an all-light attempt in which the $p$ differences $x_i+x_a$ are independent, spanning $U$. The ideal label $L^*_j$ is a surjective affine map of $y_j$ with linear part given by those differences. At most $(p+1)\tau$ labels can be wrong.

For each new candidate row $i$ read in full, test whether $x_i+x_a$ is independent of the preceding differences. Form
$$
 h(z)=\sum_{j:L_j=z}(-1)^{M_{ij}+M_{aj}},\qquad z\in\mathbb F_2^p .
$$
Accept independence if the largest absolute unnormalized Walsh coefficient of $h$ is below $d/2$. In the ideal panel this maximum is zero for an independent row and $d$ for a dependent one. Any coefficient moves by at most $2(p+2)\tau<d/2$, by counting the union of error positions in the rows inspected for this formula. Its evaluation costs $O(d+p2^p)$ by a fast Walsh transform. The next two rules ensure at least one candidate passes in an all-light attempt. If an arbitrary attempt finds none it aborts.

### When $d/2^p\ge n$

Take $n$ physical columns in one observed bucket, which exists by counting. Read them in full. Among unused rows select one maximizing the number of still-unseparated column pairs it separates, using the bit $M_{ij}+M_{aj}$. For each pair half the rows separate it by column orthogonality, hence at least a third of the unused rows do. Remove all separated pairs, mark the chosen row used and repeat. Within $t$ rows all pairs are separated since $n^2(2/3)^t<1$. This costs $O(dn^2t)$ work even by direct counting.

If every new difference belonged to $U$, the ideal bits on those rows relative to the anchor would be affine functions of $L^*$. On the chosen columns $L^*$ takes at most $(p+2)^C$ values by consequence 2, since $L$ is constant there. The errors on the new rows together with the anchor have at most $(t+2)^C$ patterns. This gives at most $(p+2)^C(t+2)^C<n$ distinct observed signatures for large $k$, a contradiction. Add the first candidate passing the independence test.

### When $d/2^p<n$ and $p<k$

For each sampled label in $S_p$ with at least two physical representatives, pick one pair. Read their columns and take a fresh row maximizing the number of these pairs it separates relative to the anchor. Abort if there are no pairs. To prove the rule works, call a label spoiled if any column with a panel error has this **ideal or observed** label. Each panel row's changed columns lie in at most $C$ flats of size at most $C\tau$. Applying the ideal affine map gives flats of density at most $C\tau/2^p\le C/n^3$. For observed labels include all translates by the at most $(p+2)^C$ possible relative error vectors. Therefore the spoiled fraction on $S_p$ is at most
$$
 C(p+1)(1+(p+2)^C)(C/n^3+1/n).
$$
Outside it, the entire fiber is present and has no erroneous incoming representatives. Its size is $d/2^p\ge2$. For the chosen new row, if light, also forbid the ideal labels of its changed columns, costing at most $C(C/n^3+1/n)$. The two bounds together are less than $1/12$ for large $k$. This uniform estimate holds even though the new row depends on the sample.

At least $11/12$ of all sampled labels therefore supplied pairs, and the chosen row separates at least one third of the pairs by the same averaging argument. If its difference belonged to $U$, none of the unspoiled pairs avoiding that row's errors could be separated. There are too few other pairs, proving independence.

## Decoding the axes

At $p=k$ the ideal labels are a permutation and the observed anchor sign $t_j=M_{aj}$ should be $t_j^*=M^*_{aj}$. On true coordinates,
$$
 M^*_{ij}=b_i+u_i\cdot L_j^*+t_j^*
$$
with $u$ a permutation, an invertible affine change of the true row labels. The signed row change also adds an affine function of the row label to the old sign, by expanding the dot product. For each needed label $z$ use the first physical representative at $L_j=z$ and take $M_{ij}+t_j$ as its bit, using zero when missing.

For each row fit the linear bit $h$ of $u_i$ by majority of the differences at $z,z+e_h$ for $z\in S_k$, then fit $b_i$ by majority at $z$ after subtracting the linear part. Read all the requisite columns in full. On every translate of the sample the spoiled-label bound above still holds, with $p=k$. For any row with at most $d/(100C^2)$ changes its own errors can additionally cost at most $1/100+C/n$ of a translate. The total is below $1/5$ for large $k$, so even a pair of translates has fewer than half its tests affected. This recovers the ideal row labels and signs except on at most $e=\lceil100KC^2\rceil$ rows.

Complete the row labels to a permutation by replacing duplicates with unused labels. At most $e$ labels need changing, leaving at most $2e$ incorrect signed row labels. Use these signed row labels as addresses and repeat the decoder for columns. Instead of the panel bound there are at most $2e$ incorrect addresses per translate, costing at most $2e/Q^2$ by distinctness, plus the column's own error contribution $1/100+C/n$. Again the total is below $1/5$. Complete duplicate column labels in the same way. Each all-light attempt therefore produces signed permutations correct off at most $2e$ lines on either axis in its own coordinate system.

## Choosing one candidate

For each ordered pair of completed candidates with row labels and signs $(u_i,b_i)$ and $(u'_i,b'_i)$, seek an invertible binary matrix $T$, vectors $w,v$ and a bit $c$ such that
$$
 u'_i=T u_i+w,\qquad b'_i=b_i+v\cdot u_i+c
$$
on all but $4e$ rows. Use $8e+1$ disjoint affine bases of the first labels, taking the unique interpolant on each, ignoring singular maps and requiring more than $4e$ identical votes. This is possible because deleting even $(8e+1)(k+1)$ labels leaves more than half the space for large $k$. Count compatibility only after verifying both the row test and its forced dual
$$
 L_j=T^\top L'_j+v,\qquad t_j=t'_j+c+w\cdot L'_j
$$
on all but $4e$ columns. This is precisely equality of the two sign formulas there.

Every two all-light attempts pass, since their two ideal signed changes of coordinates differ by such a map and at most $4e$ bases can contain an incorrect row. Choose the first candidate compatible with more than half of **all attempts**, counting itself and keeping aborted attempts in the denominator. It is compatible with some all-light candidate, so its table differs from the planted center on at most $6e$ rows and $6e$ columns together. Its distance from the input is at most $(K+12e)d$. Every field sample, scout list, basis test, attempt and pair count costs only a polynomial in $k+1$ depending on $K$, apart from the stated factors of $d$. This proves the charged alignment bound.

## A test where bijective labels are misleading

Run `python3 -B area_check.py`. The [finite replay](area_check.py) at $d=1024$ uses three attempts, width 16, field order eight, seed 801 for hidden permutations and signs, and a comparison allowance of 16 lines per axis. These choices exercise the rules with **smaller constants** than the proof. They do not implement the asymptotic worst-case schedule. The first seven dimensions use a common bucket and the last three use samples.

The first fixture uses three disjoint switches, each of area $32^2$. Physical row zero and column zero are both affected. The three attempts use anchor rows with 32, 0 and 0 changes respectively. All attempts recover the original Walsh center. An extra disjoint switch of size $4\times256$ makes the first attempt unreliable. It has full affine rank and 1,024 distinct labels, yet its table differs from the planted center at 191,446 positions. Compatibility counts are 1, 2 and 2. The accepted center is 6,400 changes from the input. This is why the algorithm compares candidates.

The two tests visit 1,040,953 and 1,041,156 distinct cells of 1,048,576, including the full-line decoders. Repeated full-line accesses and offline dense validation make these examples unsuitable for a speed claim. The assertions on hidden coordinates are test oracles.
