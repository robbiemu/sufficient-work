# Two batches recover the hidden changes

The [line obstruction](lines.md) allows preliminary whole lines, one batch of scattered probes and limited feedback. On its explicit family two batches of near-linear size suffice, given enough preliminary rows. A larger class also allows several affected row groups and unknown hidden coordinates. The first batch reads the same short list of physical rows on every column. The second batch uses a list of **columns chosen from the first replies**.

## Statement

Use binary row labels $y\in\mathbb F_2^n$ and $d=2^n$. Supply the raw sign table $A$, with integer bounds $P,s\ge1$ and the following promise for some dimension $0\le r\le n$. Initially take $r$ as given. We remove this condition below. Let $R=2^r$, $c=n-r$, $D$ the least power of two at least $P$ and assume
$$
 2^c\ge 32sD.                                                       \tag{1}
$$
There is an unknown sign Hadamard $B$ with a sparse Walsh expansion on each column
$$
 B[y,x]=\sum_{\xi} b_{\xi x}(-1)^{\xi\cdot y},\qquad
 b_{\xi x}=d^{-1}\sum_y B[y,x](-1)^{\xi\cdot y},
 \quad |\{\xi:b_{\xi x}\ne0\}|\le P .
$$
There is an unknown row subspace $V$ of dimension $r$. Within any one column the supported frequencies have a common restriction $\ell_x$ to $V$. For each $\ell\in V^*$ there is an unknown sign function $G_\ell$ on rows, constant on cosets of $V$ and negative on at most $s$ cosets. We observe
$$
 A[y,x]=B[y,x]G_{\ell_x}(y).                                       \tag{2}
$$
The exceptional cosets can differ for different labels. The promise already implies $A$ is Hadamard. Columns with the same label keep their inner products. For two distinct labels the product changes sign under some translation in $V$.

**Result.** Two deterministic batches suffice for exact recovery as a linear circuit. Including generation and preparation, the number of scalar probes, word operations and circuit size are $d\,\mathrm{poly}(n+1,P,s)$. For polylogarithmic $P,s$, apply the [charged circuit selector](../kh-sprint-2026-12-19/h1/circuit.md) to attain [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for arbitrary real banks in $\widetilde O(md)$ exact-real time. No near-linear bit implementation of that selector is claimed.

For [the lower-bound family](lines.md#hiding-the-output-groups) take $B$ to be (2) there with $e=0$. Its column as a function of $y$ is a character times a sign depending only on the first $p$ hidden row coordinates (written $Dy$ there, with $D$ a matrix there). Its Walsh support has size at most $2^p=P$. On the last $r$ row directions the common restriction is exactly the permuted suffix, and $s=1$. Condition (1) holds eventually for every parameter choice there. The proof below discovers the signs of the full table without identifying its displayed permutation.

The **line budgets differ**. For each prescribed polynomial preliminary-line budget $L=L(n)$, the lower construction takes $P\ge64(L+n+1)^2$. The first batch below consists of up to $(n+1)Q^2$ whole rows. Here $Q\ge32nP>L$. For large $n$ even the unshifted row list contains at least $Q$ distinct rows, by taking a field element of degree $\log_2 Q\le n$ in (3). For any fixed polylogarithmic sparsity bound, a sufficiently large polynomial number of preliminary rows and one final batch therefore suffice. There is no separation against all such row budgets on one fixed promise.

## First batch — recover the clean spectra

All $b_{\xi x}$ belong to $D^{-1}\mathbb Z$. To see this for a supported $\xi$, some binary linear map to $\log_2 D$ bits separates it from every other supported frequency in that column. For a uniformly random map the union bound for a collision is $(P-1)/D<1$. Restrict the column to the image of the transpose, indexing with multiplicity. Its normalized Walsh coefficient at the image of $\xi$ is the desired coefficient, an average of $D$ signs. This argument is only for the denominator.

Take $Q=2^h$ the least power of two at least $32nsD$. Identify $h$-bit words with the binary field of order $Q$ in a polynomial basis. For every $\alpha$ in that field use the binary map
$$
 L_\alpha(\xi)=\sum_{i=1}^n \xi_i\alpha^{i-1}.
$$
Any nonzero difference maps to zero for at most $n-1$ field elements, by the polynomial root bound. The field can be constructed deterministically in polynomial time in $Q$ by trying monic degree-$h$ polynomials and testing monic divisors up to degree $h/2$. All subsequent linear maps and transposes use binary coordinates.

With $e_0=0$ and $e_i$ the physical row units, read
$$
 A[e_i+L_\alpha^\top z,x]\qquad
 (0\le i\le n,\ z\in\mathbb F_2^h)
$$
for every $\alpha,x$. Take normalized Walsh transforms over $z$. With no errors the bucket at $\omega$ for shift $i$ would be
$$
 \sum_{\xi:L_\alpha \xi=\omega}(-1)^{e_i\cdot\xi}b_{\xi x}.          \tag{3}
$$
Here a bucket groups frequencies having the same image. Round each computed value to the nearest multiple of $1/D$, with any fixed tie rule.

For the actual $V$ let $\rho_\alpha$ be the fraction of $z$ with $L_\alpha^\top z\in V$. By writing the indicator of $V$ as the mean of characters from $V^\perp$,
$$
 \mathbb E_\alpha\rho_\alpha
 =2^{-c}\sum_{\xi\in V^\perp}\Pr_\alpha[L_\alpha\xi=0]
 \le 2^{-c}+(n-1)/Q .
$$
For any shift and any affine coset the fraction hitting that coset is either zero or $\rho_\alpha$, by linearity. Thus contamination changes any normalized coefficient by at most $2s\rho_\alpha$. By (1) and the field size, $\mathbb E_\alpha s\rho_\alpha\le 1/(16D)$. At least three quarters of the maps have $s\rho_\alpha<1/(4D)$. For these maps rounding recovers (3) exactly, simultaneously on every column and shift.

For each nonzero unshifted rounded bucket, take the ratios of the $n$ shifted values to that value. If they are signs, they specify a candidate frequency by its bits. Require that it maps to this bucket. Vote for the frequency and unshifted coefficient together. Take pairs receiving strictly more than half of the $Q$ votes separately in each column. A map casts at most one vote at any specified frequency.

For any fixed frequency, present or absent, the fraction of maps where it shares a bucket with a *different* supported frequency is at most $P(n-1)/Q\le1/32$. Outside these maps and the bad rounding maps the correct pair receives a vote if present. An absent frequency has zero in its bucket there. This proves both inclusion and exclusion by majority. It requires no simultaneous isolation of every frequency by one good map. The batch costs at most $d(n+1)Q^2$ probes. Sorting votes, computing transforms and field arithmetic use $d\,\mathrm{poly}(n+1,P,s)$ operations. The restriction transforms can use integer sums with known denominators. By (1), $Q<64nsD\le 2nd$, so the indices and scaled transform sums fit in $O(n+1)$ bits. Repeated addresses can be cached but must keep their multiplicities in the sums.

## Second batch — learn all corrections

Use [the project's rank dispersers and affine hitting lists](../kh-sprint-2026-12-19/h1/dispersers.md). Set $b=\min(n,r+\lceil\log_2 s\rceil)$. Index the list once and select every column with a supported frequency in $T_b$, a list meeting every consistent system of rank at most $b$ on the frequency space. The coefficient matrix $(b_{\xi x})$ is orthogonal because it is the composition of two normalized orthogonal matrices. By the denominator bound each frequency occurs on at most $D^2$ columns. Thus we select $O(RsD^2\,\mathrm{poly}(n+1))$ columns. Every restriction to $V$ occurs among them. Indeed $T_b$ hits every restriction and every frequency occurs somewhere.

For each selected column we can now observe $G_{\ell_x}(y)$ by multiplying an entry of $A$ with the signs from its recovered expansion for $B$. The Walsh support of this function is contained in $V^\perp$. List the polynomially many binary $c$-by-$n$ maps $H$ from the rank result, one of which is injective on $V^\perp$. For every map probe all rows
$$
 e_i+H^\top z,\qquad 0\le i\le n,\quad z\in\mathbb F_2^c.
$$
This entire batch is fixed before any of its replies. It costs $O(RsD^2\,2^c\,\mathrm{poly}(n+1))$ probes. Form the exact transforms as in (3), now for the corrections.

For each selected column choose a map with the **most nonzero unshifted buckets**. The true number of supported frequencies is attained by an injective map. No collision can attain that many, even when the colliding coefficients reinforce each other. Thus every maximizing map isolates all the frequencies we need. The unit-shift ratios recover their full names and coefficients exactly.

## Extra periods and circuit assembly

If all recovered corrections are identically positive we are done since every label was represented. Otherwise let $K$ annihilate the union of their Walsh supports. This is the common period space of all corrections by translation and inversion. It contains $V$. Any nonempty negative set contains a $K$-coset and has size at most $sR$. Thus $\dim K\le b$.

Use a dictionary indexed by restrictions to $K$. For every frequency of a selected clean column put its correction at the key $\xi|_K$. All keys are filled, since $T_b$ hits every restriction to **this** space as well. Equal keys agree on $V$ and therefore prescribe identical corrections. A column can contribute to more than one key, which causes no problem. Knowing a particular hidden presentation or the minimal possible period space is unnecessary.

To evaluate the recovered transform on an input $v$ first form $a_\xi=\sum_x b_{\xi x}v_x$ by the sparse lists. The answer is
$$
 \sum_\xi a_\xi(-1)^{\xi\cdot y}\,G_{\xi|_V}(y).
$$
Choose a linear complement $W$ to $K$. The dual coordinates are $(\xi|_K,\xi|_W)$. Using $K^\perp$ as the row complement can fail since $K$ may contain nonzero vectors orthogonal to itself. At each fixed key first take a Walsh transform on the complement coordinates of the frequency. Multiply by the corresponding correction there, which does not vary over $K$. Finish with a Walsh transform on $K$ at each fixed complement row. Each dictionary entry can be prepared by a Walsh inversion on the complement from the stored spectrum, with at most $d$ entries in total. Use one stored source per key. The selected-column transforms, support searches, binary elimination, sparse sums and two layers of Walsh transforms meet the claimed bounds.

## Hidden dimension and axis signs

If $r$ is unknown, take the union of the second batches for every $j$ with $0\le j\le n$ and $2^{n-j}\ge32sD$, using $j$ in place of $r$. This adds at most a factor of $n+1$. Process the guesses in increasing order. Skip a guess if its recovered corrections are all positive or if their common period space $K_j$ has dimension greater than $b(j)=\min(n,j+\lceil\log_2 s\rceil)$. Otherwise use its dictionary. If no guess succeeds return $B$.

For $j\le r$ every selected correction is learned exactly. A map injective on an $(n-j)$-dimensional extension of $V^\perp$ suffices. Whenever $\dim K_j\le b(j)$ the list already meets every restriction to $K_j$, which contains $V$. Thus it has sampled every true label, and the dictionary is complete. If any correction has a negative value we succeed by $j=r$. In the remaining case even guesses above $r$ see just the constant $+1$ on every restriction and always skip.

Arbitrary whole-axis signs can be removed without extra rounds. Include the anchors in the first batch and dephase all reads. The new clean columns are products with the anchor column up to constant signs, so the support bound becomes $P^2$ and all labels translate by the anchor label. The new corrections are products with the anchor correction, with their constant signs at the anchor row absorbed into the clean columns. The error bound becomes $2s$. Use (1) with these enlarged bounds and undo the signs in the final circuit. An unknown affine row relabeling already preserves the spectral and coset conditions.

## Boundary

Condition (1) is sufficient for the rounding argument. Without a small exceptional set, the distinction between clean terms and corrections can disappear. For example a character times the sign that negates half the rows along one binary coordinate is another character. A dense second cut also need not have a small negative set under any obvious orientation. The algorithm does not address arbitrary Hadamards.

## Finite checks

Run from the repository root.

* `python3 -B artifacts/h-geometry/field.py` tests the actual first-batch rule at equality in (1). For $n=8$, $V=\{0,1\}$ and the column $(-1)^{y\cdot117+(y\cdot6)(y\cdot10)}$, flip both entries in $V$. With binary polynomial basis modulo $t^{10}+t^3+1$ and ties up, maps $0,1,236,237$ give rounding errors. Map zero casts a false vote for $(137,-1)$. All four correct frequencies $115,117,121,127$ get 1,020 votes each out of 1,024, with coefficients $1/2,1/2,-1/2,1/2$ respectively. This tests one column.
* `python3 -B artifacts/h-geometry/twobatch.py` recovers all entries of 56 tables at widths 256 and 512, using a finite substitute for each batch. A first sample of 136 or 272 rows has unnormalized bias 8 or 16. Each clean column is a character times a function of two linear forms, with half-integral spectrum of absolute sum at most two. On this sample twice the bias plus twice the error count is less than one quarter the sample size. Rounding to halves therefore works. The second batch uses Hamming balls and the fact that the nontrivial corrections all flip the same one coset. In the identity example the ball of radius $n-r$ hits that coset once. Radius $n-r+1$ gives $r+1$ affinely independent points. In general hitting systems of rank $n-r+1$ hits both sides of every affine hyperplane in the coset, hence spans it.
* `python3 -B artifacts/h-geometry/multicoset.py` starts from the exact clean spectra and tests the second batch separately, replacing the list generator by Hamming balls and all coordinate projections. The five cases use $n=4$ through $7$ and include extra periods and unsampled changed columns. In both seven-bit cases entering just the first frequency of each sampled column would omit four of the sixteen keys. The replay checks all entries, all basis inputs and a mixed integer vector without further probes.

The last two checks use small parameters outside (1). They check the stated finite substitutions. None of the tests measures the asymptotic cost or runs the full rank-disperser construction.
