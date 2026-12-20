# Learning a signed Walsh table after a bounded total area of changes

Let $d=2^k$, $m\ge1$ and fix $K\ge1$. The input is a sign Hadamard $B$ within $Kd$ cell changes of **some** signed row- and column-permuted Walsh table. Only the distance promise is given. Each probe returns one sign. There need be no bound on the number of changed positions on any particular line.

**Result.** Recover the whole table in factored form deterministically with setup and scalar accesses charged in
$$
 d\,2^{O_K((\log(k+2))^2/\log\log(k+4))}
$$
operations. After recovery one can choose a common sign mask, produce the transforms and check the peaks in a further $O_K(md(k+1))$ exact-real operations with peak factor $\sqrt{2\ln(2md)/d}$. In particular this meets [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) for this promised class when $m$ absorbs the setup overhead. The overhead beyond $d$ is subpolynomial in $d$, but the displayed upper bound grows faster than every fixed power of $k$. A uniform $d\,\mathrm{poly}(k)$ setup for the [affine hitting sets](hitting.md) would suffice even at $m=1$ here.

There are two different difficulties. [Finding a nearby center](area_alignment.md) takes only $d\,\mathrm{poly}_K(k+1)$ work. [Bounded rank](trade_rank.md) then bounds the number of pivot steps by a constant. Locating the next pivot with its construction cost included is where the larger factor occurs.

## Residuals at a known center

Use the center found by alignment, charging its signs and permutations. Strip them and relabel both axes. Call the resulting input $B$ again, and write $W$ for the known Walsh table, $D=(W-B)/2$. The new distance is at most $K'd$ for a fixed $K'=O_K(1)$. Take constants $r=r_{K'}$ and $L=L(K')$ from the [rank and Fourier result](trade_rank.md). Thus $D$ has real rank at most $r$ and its entries are determined by membership in $L$ joint affine flats. No description of the flats is provided or computed.

Maintain a real nonsingular minor $M=D[I,J]$ of size $s$, starting with $s=0$. Read each pivot line in full. The prediction
$$
 Z=D[:,J]M^{-1}D[I,:]
$$
is zero for the empty sets. A nonzero residual $D_{ij}-Z_{ij}$ extends the minor by one using the Schur complement. Conversely, by elimination if $\operatorname{rank}D=s$ the prediction is exact. All predictions have absolute value at most $b_s=1+s^2s!$ by integer cofactors and $|\det M|\ge1$ at positive sizes.

**A wrong prediction has many witnesses.** Let $n=s+1$, $\beta_s=1/(8 n! n 2^n)$ and $\epsilon=d^{-1}\sum_{ij}|D_{ij}-Z_{ij}|$. If $\epsilon\le\beta_s$, inverse rounding in [the rank proof](trade_rank.md#two-elementary-facts) gives a matrix $P$ of rank at most $s$ with $\|P-D\|_{\max}\le\epsilon/(1-2\epsilon)\le2\beta_s$. If the true rank is larger, consider a nonzero $n$-minor of $D$. Its determinant has absolute value at least one. The corresponding minor of $P$ has determinant zero. Expanding each product in the difference by telescoping bounds it by $n(2\beta_s)2^{n-1}$ since all entries have magnitude at most two. The total discrepancy in determinants is at most $n! n 2^n\beta_s<1$, a contradiction. Hence any wrong prediction differs on more than $\beta_s d/(1+b_s)$ cells.

This argument uses proximity to an actual Hadamard and integrality. A rank-$s$ skeleton agreeing on both pivot lines need not itself yield an orthogonal $W-2Z$. Nor do products of its nonsampled columns with sampled columns automatically give the required inner products.

**One large affine flat lies inside these witnesses.** Membership in at most $N=(2s+1)L$ affine flats of $G\times G$ determines whether a cell is a witness. Use the original flats for $D_{ij}$ and the same flat equations with one variable frozen at each pivot for $D_{i,J}$ and $D_{I,j}$, lifted to both axes. $M$ is fixed. At least one witness pattern has more than $\beta_s d/((1+b_s)2^N)$ cells. Taking the positive intersection and enforcing one separating bit per excluded flat, as in the rank proof, gives an affine subflat of size greater than $\beta_s d/((1+b_s)4^N)$. It has codimension at most $k+C_s$ in $2k$ bits for the constant
$$
 C_s=\left\lceil\log_2((1+b_s)4^N/\beta_s)\right\rceil .
$$
Every pivot, including the last test when the residual vanishes, can use this bound. The hitting set must meet residuals, which need not be the original switch rectangles.

## Deterministic address generation and signing

Apply the [uniform binary construction](hitting.md) with its upper rank parameter $k+C_s$. Pad the $2k$ ambient bits with zeros in the **equations** to ambient dimension $2(k+C_s)$. A system with fewer independent equations can be extended to exactly $k+C_s$ independent equations with a consistent right side. Projecting the generated list back to the first $2k$ bits therefore hits every required witness flat. This costs
$$
 2^{k+C_s}\,2^{O(\log^2(k+C_s)/\log\log(k+C_s))}
$$
for large $k$. Instead use the whole table in bounded cases, including when $k+C_s\ge2k$. Look up each probed entry in the recovered center coordinates and test its residual by exact rational arithmetic on constant-size minors. Stop if the entire list contains no witness. Otherwise take the first witness, read its row and column and repeat. This uses at most $r+1$ lists. Factor generation and storage need only $O_K(d\,\mathrm{poly}(k+1))$ extra operations. The setup includes generating the lists, with no advice depending on $d$. As in the rank bound, this is an asymptotic statement for each **fixed** $K$. The constants from the affine expansion and the gap argument could exceed the dimension at any practical test order.

To use the result as a selector, reduce the recovered integer $D$ modulo two. The coefficients in the skeleton need not reduce modulo two. Instead group rows by their vectors $D[i,J]$ and columns by $D[I,j]$, at most $3^s$ types on either side. Evaluate the skeleton over the rationals once per type pair and reduce the resulting **integers**. Binary elimination on this small table gives a factorization of rank at most $r$, since reducing integer minors cannot increase rank. Append those binary row and column factors to the $k$ Walsh label bits on the corresponding sides. Their dot product now gives the bits of $B$ in the stripped coordinates, with distinct labels on both axes.

Embed the bank in width at most $2^{k+r}$, setting inputs outside the actual column labels to zero. Use the [weighted Walsh selector](compact.md) with unit weights on the $d$ actual output labels only and zero elsewhere. Normalize each bank row separately, leaving zeros zero, and use $\lambda=\sqrt{2\ln(2md)}$. The initial weighted cost is at most $md\exp(\lambda^2/2)$, so all selected unnormalized actual outputs have magnitude at most $\lambda$. Undo label and sign changes, restore norms and divide by $\sqrt d$ using the original width. This avoids paying for padded outputs in the logarithm. All padded work fits $O_K(md(k+1))$.

## Examples and limits

Run `python3 -B area_check.py` for [hidden alignment](area_alignment.md#a-test-where-bijective-labels-are-misleading) and `python3 -B pivot_check.py` for [exact pivot checks](pivot_check.py). The small checks have separate fixtures. They do not run the enormous asymptotic schedule.

At order 16 the latter script probes pairs $(i,i\mathbin{\mathrm{xor}}t)$ for $t=0,1,5,10,15$ and adds full pivot lines. It recovers nine tables, with real ranks of the change from zero to 16. Distinct address counts range from 80 to 256. A grid of $4\times4$ switch rectangles groups rows by their high two bits and columns by their low two bits. For the pattern `0x7316`, even $t=0$ hits all original rectangles. Yet using just offsets zero and one ends at rank seven instead of eight. Four residuals of magnitude four on $\{0,3\}\times\{6,10\}$ survive.

For the table obtained by negating row zero and column zero, one pivot at $(0,1)$ gives a mixed inner product of $-2$ where orthogonality would require zero. A separate approximation $Z_{ij}=1_{i=0}+1_{j=0}$ differs from $D$ only at the intersection, by two. The inverse formula gives maximum error $1/6$ for $P$, and rounding succeeds. The script checks the direct inverse against the grouped expression
$$
 P=-(WV/d)(M^\top-2U^\top WV/d)^{-1}U^\top W
$$
for $Z=UM^{-1}V^\top$. This follows by multiplication against $(W-2Z)^\top$. It is a finite check of the inverse estimate. The algorithm uses the determinant argument and only stops with exact pivot data.

At distance $d$, even the [minimum patterns](minimum.md) allow a balanced $\sqrt d$ by $\sqrt d$ switch. This can require $\sqrt d$ lines to cover the changes relative to the given center. Conversely, allowing polylogarithmically many exceptional lines can exceed any fixed multiple of $d$ changes. The [line result](outliers.md) has a different setup guarantee. Neither the present class nor a compact representation is assumed by unrestricted H1.
