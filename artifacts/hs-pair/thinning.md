# Selecting from local words by halving their lists together

[Fixed partial Grams](commute.md) need not have Walsh structure. Here is a charged way of using **compact** information about them or about other local sign words. The cost of acquiring that information is separate and must be paid. The proof uses the project's [scan](../kh-sprint-2026-12-19/h1/scan.md) and [one-axis integer codes](../kh-sprint-2026-12-19/h1/crt.md).

## An interface with a concrete grid application

Split the $d$ input coordinates into pieces $b$. Each has a list of $k_b$ alternatives, a power of two, with $\sum_b k_b\le d$. Selecting one alternative $j$ on each piece, with an additional free sign $\xi_b$, produces the raw response at test $r=(i,y)$
$$
                    \sum_b \xi_b a_{r,bj}
$$
on input $i$ normalized to unit length or zero, physical output row $y$. Each alternative is one local **sign word** used simultaneously for the whole bank. It may be realized by final probes. Let $L=\lceil\ln(128md)\rceil$. Assume
$$
       \sum_b\frac1{k_b}\sum_{j=1}^{k_b}a_{r,bj}^2\le1
       \quad\text{for each }r,\qquad
       |a_{r,bj}|\le 1/(10^7 L^4).                                    \tag{1}
$$
For the arithmetic assume the following representation, with charged setup and realization cost $P$.

* We can generate integer codes for the columns of $\widetilde a$ approximating $a$ to error at most $(128md)^{-8}$ per entry. Entries of $\widetilde a$ are integers divided by one known positive integer $H$, all of at most $\mathrm{polylog}(128md)$ bits. Given the idempotents for $md$ tests from the cited integer algorithm, generate one register per alternative congruent to the specified numerator at each corresponding prime power. Allow any requested moduli in that algorithm with polylogarithmic bit length. The approximation and denominator are fixed across calls. The registers must have $\widetilde O(md)$ bits and the generation cost is $S$. This need not allow decoding all $md$ entries of every column in the budget.
* Producing the alternatives actually selected costs at most the included realization charge, without invalidating the response guarantees.

**Result.** A deterministic shared mask meeting the [sharp peak](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) costs $P+\widetilde O(md+S)$ in exact-real arithmetic. Integer registers created outside the supplied representation have $\widetilde O(md)$ bits. Small cases or better constants are not the purpose of (1).

For example let $d=Bt$, $t$ dyadic, and take an arbitrary supplied sign Hadamard of the form
$$
                       A=U\,\operatorname{diag}_b(A_b)
$$
with unknown order-$t$ sign Hadamards $A_b$. The public matrix $U$ has entries $0,\pm1$, **one** nonzero in each row in each block of $t$ columns, and $U^\top U=B I$. In each block each column names a different class of $B$ output rows with a sign on each member. There need be no common row partition across the blocks. Supply one row address and its sign on each class, and a linear circuit for $U$ of size $\widetilde O(d)$, including costs of supplying this data in $P$. For the normalized inputs take $x_{i,bh}=c_{ib}\tau_{bh}$ with $\tau$ signs independent of $i$. Assume $t|c_{ib}|\le1/(10^7L^4)$. In particular this covers any number of flat inputs with whole-block disagreements when $t\le\sqrt d/(10^7 L^4)$.

Use $k_b=t$ with alternatives copying a row of $A_b$ times $\tau$, leaving one common sign per block. The $d$ final sign reads and the supplied representative signs realize the chosen words. Orthogonality gives coefficients
$$
                    a_{(i,y),bj}= t c_{ib}\,U[y,(b,j)] .
$$
The mean squared contribution in a block is $t c_{ib}^2$ at every test. To make codes take $H=(128md)^8$ and truncate $Htc_{ib}$ toward zero by binary search. For each bank member apply the transposed circuit to the idempotents at its $d$ output rows, multiply each output by the corresponding integer and add over $i$. These are the requested codes with $S=\widetilde O(md)$, using the [circuit convention](../kh-sprint-2026-12-19/h1/circuit.md) on arbitrary exact register inputs. A short binary description of the two sign indicators for $U$ as in [factor codes](../kh-sprint-2026-12-19/h1/factor-codes.md) also suffices when it generates the same residues in budget. There is **no** circuit requirement on the unknown $A_b$. The supplied information describes only the outer action.

As a small structural example let $B=4$, $t=2$, with output coordinates $(x,y,z)$ three bits. Partition the eight binary frequencies into pairs
$$
              (0,1),\ (2,3),\ (4,6),\ (5,7)
$$
using the three bit weights $1,2,4$. For each pair of Walsh characters use their half-sum and half-difference as a block of $U$. Exactly one of the two entries at a row is nonzero. Each has squared norm four and distinct columns are orthogonal. The first two blocks group rows by the low bit, the last two by the next bit. Their common refinement has four classes, so one shared two-class partition does not describe the given blocks. This illustrates the structure, outside the numerical size regime. If $U_8$ denotes this example, then $W_{n^2}\otimes U_8\otimes I_n$ for dyadic $n$ has $4n^2$ blocks of width $2n$, but $4n$ classes in their common refinement. With fixed bank size and flat inputs the amplitude bound holds eventually.

## Halve all lists at once

Set $a'=\widetilde a$. Their initial mean square sums are at most $1+1/(1000L)$, by (1) and $d$ times the per-entry bound $3(128md)^{-8}$ on the squared error. Their magnitudes are at most $2/(10^7 L^4)$. Maintain
$$
        V_r=\sum_b\frac1{s_b}\sum_{j\text{ retained in } b}(a'_{r,bj})^2 ,
$$
where $s_b$ is the current list size. Pair neighbors of each nonsingleton list and keep one from each pair, left or right according to signs chosen jointly. The change in $V_r$ is the signed sum of columns
$$
          c_{r,bjk}=((a'_{r,bj})^2-(a'_{r,bk})^2)/s_b .
$$
While $V_r\le2$, their row $\ell_1$ norms are at most two, and their magnitudes are at most $4/(10^{14}L^8)$. Apply the [rough-signing lemma](../kh-sprint-2026-12-19/h1/walk_all.md#2-rough-signing-from-subset-sums) with enlarged parameter $L'=100L^2$. Its proof uses only upper bounds on the counts, so enlargement is allowed. Each row's squared norm is at most $8/(10^{14}L^8)\le 8/(10^4(L')^4)$. Every row changes by at most $1/(2L')$.

To answer a common subset query on $c$, square the column codes, take the indicated signed differences and sum, clearing $s_b$ by the maximum list size and dividing by $(\max_b s_b)H^2$ after decoding. The $s_b$ are dyadic. Only the final sum is decoded, with moduli above twice the cleared bound, for example above $4d^2 H^2$. All lists together shrink in at most $\log_2 d\le2L$ levels. Thus throughout, and in particular at the last selection,
$$
                 V_r\le1+1/(50L)<2.
$$

## Sign the last choices to the original threshold

The final columns can have many different values and the numerator codes do not let us unpack them all for free. We adapt [§§2–3 of the scan](../kh-sprint-2026-12-19/h1/scan.md#3-a-sharp-peak-from-rounded-directions). Pad with dummy zero columns as needed. Write $a_{rb}$ and $a'_{rb}$ for selected entries. Take $\lambda=\sqrt{2\ln(4md)}$, $F=(128md)^8$, $\lambda'=\lfloor F\lambda\rfloor/F$ by binary search. Set $z_{rb}=\lambda'a'_{rb}$.

For a row $r$ and signs $\sigma,\xi_b$ sum $\ln(1+u)\ge u-u^2/2-2|u|^3$ for $|u|\le1/4$ to obtain
$$
 \exp\left(\sigma\lambda\sum_b a_{rb}\xi_b\right)
       \le e^{\lambda^2/2+1/10}\prod_b(1+\sigma z_{rb}\xi_b).          \tag{2}
$$
Indeed $\max|z|\le 2\sqrt{2L}/(10^7 L^4)$ and $\sum_b z_{rb}^2\le\lambda^2(1+1/(50L))$. The extra costs in the exponent are at most $1/50$ from variance, $2\max |z|\sum_b z_{rb}^2<1/100$ from the cubic bound and $d(1+\lambda)/F<1/100$ from the approximations.

Use the same sign walk, potential and constants $C,B_*,K,h,T$ as in §3 of the scan, writing $B_*$ for its bound $2CD$. The current grid point is $s$. Index weights by $(r,\sigma)$. For live pieces define
$$
 c_{r\sigma b}=\frac{\sigma z_{rb}}{1+s_b\sigma z_{rb}},\qquad
 \widehat c_{r\sigma b}=\sigma z_{rb}
       \sum_{\ell=0}^{128L-1}(-s_b\sigma z_{rb})^\ell .
$$
Here $s_b$ now denotes the grid coordinate. Both quantities are zero on frozen pieces. Each row of $c$ has Euclidean norm at most $C=\lceil\lambda e^4\rceil$. The finite geometric series multiplies the exact value by $1-(s_b\sigma z_{rb})^{128L}$, in $[0,1]$. So squared norms do not grow, and the signed-sum error for any direction is at most $d C 4^{-128L}\le h^2$, using $\ln K\le32L$.

Invoke §2 of the scan with $\widehat c/C$. These are polynomial expressions of degree $128L$ in the available codes, after clearing common denominator $C(KFH)^{128L}$. Work once for each $\sigma$. Only common subsets are used. Form the needed signed subset sums and the sums of their powers directly on the codes with the requested idempotents. Signs, frozen status and powers of $s_b$ are public at that step. Use moduli above twice the largest cleared answer bound, for example $2d(2dC(KFH)^{128L})^{k}+1$ as a strict lower threshold for degree $k\ge1$. The unencoded answers have polylogarithmic bit length even after clearing. All intermediate integer registers have $\widetilde O(md)$ bits since degrees, coefficient bit lengths and the logarithm of the number of summed monomials are polylogarithmic. Generate and decode anew for the required queries by the charged integer algorithm, never unpacking the columns individually.

This supplies the exact weighted second-moment inequality, cap and the two rounded statistics used by §3. The Taylor multiplier bound there uses only these facts, $\|c_r\|\le C$, the signed-sum error and the decrease of squared norms. It gives signs with the sum of products on the right of (2) over $r,\sigma$ at most $1.5(2md)$. Since $1.5e^{1/10}<2$, every test has magnitude below $\lambda$. All rounds, hash counts, power degrees and subset queries are polylogarithmic. This proves the claimed work including generating the codes, every comparison and realizing the chosen signs.

## Limits

This proof spends extra variance slack to select all local words in parallel. The amplitude condition is more restrictive than in the [aligned Walsh algorithm](bank.md). For a fully mixed pair the alternative coefficients generally include an entire column of the unknown relative action. Even knowing which physical group to use does not supply the codes. Condition (1) alone says nothing about the cost of learning them. The [list obstruction](lists.md) concerns intermediate **acceptable** lists. Here the initial lists can contain choices with very bad individual costs and only their means have to satisfy (1).
