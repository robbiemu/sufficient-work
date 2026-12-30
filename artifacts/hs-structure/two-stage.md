# Paying one weighted energy in two Walsh stages

Let $d=KL$ for powers of two $K,L$ and let $A$ be a raw sign table.
Before signed permutations of its two physical axes suppose
$$
 A_{(y,a),(b,v)}
   =(-1)^{a\cdot b}\,\epsilon_{by}\,(-1)^{\sigma_b(y)\cdot v}.
                                                                    \tag{1}
$$
Here $a,b$ are binary labels of size $K$ and $y,v$ of size $L$.
The signs $\epsilon_{by}$ and the permutations $\sigma_b$ are arbitrary
and hidden. Thus each input block first uses raw Walsh of order $L$,
routes its frequencies with signs to the slots $y$, then each slot uses
raw Walsh of order $K$ across the blocks. Put $H=A/\sqrt d$.

For any $m\ge1$ real inputs $x_i$ and cell weights $w_{ip}\ge0$, the
algorithm below finds common signs $s$ with $z_{ip}=(A(x_i\odot s))_p$
satisfying
$$
 \sum_{i,p}w_{ip} z_{ip}^2\le\sum_{i,p}w_{ip}\|x_i\|^2,\qquad
 |z_{ip}|\le 2\sqrt{\ln(2mL)\ln(2md)}\,\|x_i\|.                       \tag{2}
$$
This is one weighted sum, with zero excess over the independent-sign
expectation. The weights can change between calls. The cost is
$\widetilde O(md)$ exact-real work including scalar discovery.
On polynomially bounded integer inputs and integer weights a second
construction gives the same energy inequality and peak $O(\sqrt{\log(2md)})$
times the input norms with polylogarithmic bit lengths. In particular it
solves the [cube problem](halves.md) for **every** pair of halves in (1)
with $\Omega(d/\log d)$ inputs exactly on faces and nonnegative score.

### What is supplied and what was known

The [two hidden Walsh stages](../kh-sprint-2026-12-19/h1/two-walsh.md)
already recover a description of (1) in $\widetilde O(d)$ scalar reads
and work for the forward promise, without dimensions, labels or a pilot.
The [weighted composition](../kh-sprint-2026-12-19/h1/compact.md)
already gives the sharp [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md)
peak for real banks after this discovery. We use its recursion below.
The [general circuit result](../kh-sprint-2026-12-19/h1/circuit.md)
allows much more general wiring but uses large exact registers.
The [switched pilot](../hs-transcripts/switched-pilot.md) handles a
different layout with two slots per panel and independent outer factors.
The common outer block labels in (1) are important here.

For clarity, a shorter self-contained discovery argument suffices with
the physical positions of one full input block supplied. This includes
the displayed block layout. Put a representative at one physical column
of that block. Restrict every row to the block up to an overall sign,
normalizing by that column. The different signatures are precisely the
$L$ slots. To separate them, start with no further columns. If two
columns of the block are equal on the row pivots already chosen after
dephasing on the block by an anchor row and column, read both on all
rows and add a distinguishing row as pivot. Read each pivot on the
whole block. In dephased bits these rows are linear forms on the
translated Walsh column labels, so every new pivot raises rank.
After $\log_2 L$ pivots the column labels fill a binary cube.
Reading the origin and unit columns on all rows distinguishes the
signatures. This costs $O(d(1+\log L))$ reads.

Apply the same procedure transposed on one resulting slot of size $K$.
This identifies all input blocks and assigns their common binary labels
in a basis and origin determined by this slot. Indeed translated block
labels are evaluated by linear forms on every dephased slot.
In each input block take the square panel on one representative row per
slot. This is signed permuted Walsh. Recover its two labelings and signs
by the same dephasing, pivots and origin and unit reads, at cost
$O(L(1+\log L))$ per block. For each slot $y$, each row differs from
its representative by a sign constant on each block. This ratio as a
function of the common block label is a character times a sign.
Read it on the origin and unit blocks at one column per block, at cost
$O(K(1+\log K))$ per slot. This gives the outer labels and signs, since
the $K$ linear parts in one slot are distinct. Thus the representative
panels give all inner operations and the ratios give all outer operations.
Sorting and binary arithmetic on the short labels cost $\widetilde O(d)$.
Order-one cubes use just the origin. With no pilot we invoke the cited
forward discovery theorem, which can return different dimensions giving
the same physical table. In that case use the dimensions it returns in (2).

## Two final shifts for real data

Include physical input signs and permutations in the bank and undo
the column permutation on the mask. Output signs do not affect squares
and the weights are permuted with the outputs. Write $w_{iya}$ in
these coordinates, $W_{iy}=\sum_a w_{iya}$ and $x_{ib}$ for a block.

In each block $b$ apply the [shared Walsh selector](../../drafts/deterministic-walsh-sign-selection.tex)
to its $m$ restrictions. All raw inner coefficients have magnitude
at most $\sqrt{2\ln(2mL)}\,\|x_{ib}\|$. Multiply the block mask by
one additional character of the local input label $v$. This translates
every local frequency by the same label, preserving that peak.
For its routed signed coefficients $u_{iyb}$, choose the translation so
$$
           \sum_{i,y}W_{iy}u_{iyb}^2
           \le\sum_{i,y} W_{iy}\|x_{ib}\|^2 .
$$
The right side is the average over all translations by raw Walsh
Parseval, even when the routings differ between blocks.

Now apply the shared Walsh selector of order $K$ once with $mL$ rows
$(u_{iyb})_b$. Its block signs multiply all previous masks within the
corresponding blocks. The peak follows since
$\sum_b u_{iyb}^2\le2\ln(2mL)\|x_i\|^2$.
Multiply these block signs by one more common character of $b$.
The output frequencies $a$ shift together, so the weighted energy for
some shift is at most its mean
$\sum_{i,y} W_{iy}\sum_b u_{iyb}^2$. This proves (2).

Both choices are deterministic. For arrays $f,g$ indexed by the same
binary cube of size $n$, the entire list $\sum_t f(t)g(t+h)$ over $h$
is the inverse Walsh transform of the product of their raw Walsh
transforms, by expanding the sums. Use this with the weights in
frequency order and the squared magnitudes, sum the lists and minimize.
The work for the two selectors and two shift searches is
$O(md(1+\log d))$ in their exact-real model, including the cosh
evaluations in the selectors. No selector on an unknown transform is
assumed.

## Exact integer moments for a larger recursive class

For bounded integer data we can do the two jobs together with a
smaller peak. Use any disclosed [recursive description](../kh-sprint-2026-12-19/h1/compact.md)
with signed permutations on both axes at each node. At an internal
node the raw table is
$$
              A_{(y,a),(b,v)}=F_{ab}B_b[y,v] .
$$
Here $F$ is common across $y$ and all $B_b$ have the same order.
Each child is recursive down to order-two Walsh or order one.
Require both dimensions of a proper split to be at least two.
Ordinary Walsh is recursive, so (1) belongs to this class.

Choose a positive integer $p$ and define
$$
  P(t)_j=t^{2j}\quad(0\le j\le p),\qquad P(t)_0=1,\qquad
  (u*v)_j=\sum_{\ell=0}^j\binom{2j}{2\ell}u_\ell v_{j-\ell}.
$$
The product is associative by multiplication of the truncated even
series with coefficients $u_j/(2j)!$. It gives the moments of a sum
of independent symmetric variables from their even moments.
Given any nonnegative linear functionals $\ell_{it}$ on these arrays,
we can choose common signs giving
$$
 \sum_{i,t}\ell_{it}(P(z_{it}))
      \le \sum_{i,t}\ell_{it}\Big(\mathop{*}_j P(x_{ij})\Big).        \tag{3}
$$
At order two try the two relative signs and minimize the total. The
mean is exactly the right side by the even binomial expansion. At order
one there is equality. Decorations are handled as before.

For a split let $G_{ib}=\mathop{*}_v P(x_{ibv})$. Process the blocks in
order. For block $b$ use on inner output $(i,y)$ the functional
$$
 T\longmapsto
 \sum_a\ell_{i,y,a}
 \left(
     \Big(\mathop{*}_{c<b} P(u_{iyc})\Big)*T*
     \Big(\mathop{*}_{c>b}G_{ic}\Big)
 \right).
$$
The $u$ are the already returned raw inner coefficients. All coefficients
of the functional are nonnegative. By induction, replacing $G_{ib}$
with $P(u_{iyb})$ inside this sum cannot increase its total over $i,y$.
After all such replacements, apply (3) on $F$ with bank $(u_{iyb})_b$
indexed by $i,y$ and original functionals $\ell_{i,y,a}$.
Its shared signs multiply the inner masks blockwise. This gives (3).

We use the elementary moment bound
$$
 \Big(\mathop{*}_j P(x_{ij})\Big)_p
 \le (2p-1)!!\,\|x_i\|^{2p}\le(2p)^p\|x_i\|^{2p}.
$$
Indeed $\cosh(t)$ is bounded coefficientwise by $\exp(t^2/2)$
since $(2j)!\ge 2^j j!$. Multiply the resulting bounds on the even
series and compare the coefficient of degree $2p$.

### One exact weighted energy and loose peaks

Take integer inputs and nonnegative integer weights. Omit zero rows
and keep $N=md$ as an upper bound on the number of cells. Write
$V=\sum_{i,t}w_{it}\|x_i\|^2$ and take
$p\ge\lceil\log_2(4N(1+V))\rceil$.
Let $b_i$ be the least power of two at least $\|x_i\|^2$. Use
$$
        \ell_{it}(u)=w_{it}u_1+
                     \frac{u_p}{2N(2p)^p b_i^p}.
$$
By (3) the resulting objective is at most $V+1/2$. Its energy part
is integral, so it is at most $V$. Each remaining term is itself at
most $V+1/2$, giving
$$
          z_{it}^2\le 4p b_i\le 8p\,\|x_i\|^2 .                     \tag{4}
$$
The same argument permits a common denominator on the weights after
clearing it and using the new $V$. The real-weight guarantee above
does not require this granularity.

**Arbitrary halves.** Take $p=\lceil\log_2(4d(1+d^2))\rceil$ and
$l=\lfloor d/(16p)\rfloor$. Choose any $l$ inputs of $J$, take their
indicator as the bank, and use $1_R$ as weights. Then $V=kl\le d^2$.
Restrict the returned signs to the indicator, obtaining $v$. Equation
(4) gives $\|Hv\|_\infty^2\le 8pl/d\le1/2$.
The exact energy gives $\|P_R Hv\|^2\le l/2$, hence
$v^\top H^\top(I-2P_R)Hv\ge0$. There are $l$ tight input coordinates.
If $l=0$, one signed coordinate already has peak $1/\sqrt d$ and score
zero. The order-two tensor lift of a block Walsh transform with signed
and permuted inner frequencies and an outer Walsh across blocks is
still (1), with the extra bit in the outer index. Thus this handles
the prime-residue stress construction even when the supplied half is
unrelated to its designated slots. It need not stay near any prescribed
starting word.

### Bit accounting

Assume all input and weight magnitudes are polynomial in $2N$ and take
$p=O(\log(2N))$ as above. Multiply every functional by the common
denominator $2N(2p)^p\max_i b_i^p$, with the all-zero bank trivial.
The resulting integers have $O(\log^2(2N))$ bits. Each signal at any
stage is a signed sum of inputs from disjoint supports within one bank
row. Its magnitude is at most the original row's absolute sum.
Any prefix or suffix product of moment arrays used above is itself
the even moments of a signed sum on disjoint supports, so each entry
also uses $O(\log^2(2N))$ bits. Applying a functional to such products
with one formal array argument increases coefficient lengths by at
most $O(\log^2(2N))$ per level, including binomial factors, all sums
and the expansion in the basis of the argument. There are at most
$\log_2 d$ proper splits along a path. The working integers consequently
have $O(\log^3(2N))$ bits.

Use suffix products and running prefix products, after summing the
functional coefficients over $a$. At a node with $m'$ bank rows
and order $KL$, all additional work beyond the child calls takes
$O(m'KL\,\mathrm{poly}(p))$ integer operations. The calls have sizes
$m'L$ for each of $K$ inner children and $m'LK$ for the outer child.
Charging logarithms of the child orders gives total
$O(md(1+\log d)\,\mathrm{poly}(p))$, since $\log L+\log K=\log(KL)$.
This includes reading decorations and producing the masks and outputs.
The whole supplied recursion therefore uses $\widetilde O(md)$ bit
work. For the unlabelled table (1), add the scalar discovery cost
described above. The short pilot decoder itself uses only short binary
labels. No product oracle is needed after recovery.

### A separate sharp peak with short registers

For polynomially bounded integer banks, (3) by itself can also recover
the sharp HS peak if we drop the additional energy requirement. Choose
$p$ minimizing
$$
             \left(\tfrac32 N (2p-1)!!\right)^{1/p}
$$
over $1\le p\le\lceil\log_2(4N)\rceil$ by integer cross-powers.
Let $C_i=\|x_i\|^{2p}$ for nonzero rows, choose $U=2\max_i C_i$,
and use just $\ell_{it}(u)=\lceil U/C_i\rceil u_p$.
The product $\lceil U/C_i\rceil C_i$ lies between $U$ and $3U/2$.
Thus the minimized expression bounds every $z_{it}^2/\|x_i\|^2$.
The new integer weights and the cross-powers still have polylogarithmic
bit length.

To check the constant, put $a=\ln(4N)$ and consider the allowed
$p=\lfloor a\rfloor$. Concavity of the logarithm bounds its trapezoidal
sum on the unit intervals from $1/2$ to $p-1/2$ by its integral.
Adding the missing half endpoints gives
$$
 \sum_{j=1}^p\ln(j-1/2)
 \le p\ln(p-1/2)-p+1
 \le p\ln p-p+1/2 .
$$
This also holds for $p=1$. Hence $(2p-1)!!\le\sqrt e(2p/e)^p$.
Writing $u=a-p\in[0,1)$, the ratio of $\tfrac32 N(2p-1)!!$ to
$(2a)^p$ is at most
$$
 \frac{3\sqrt e}{8}\frac{e^u}{(1+u/p)^p}
 \le \frac{3\sqrt e}{8}\frac{e^u}{1+u}
 \le \frac{3 e^{3/2}}{16}<1 .
$$
This proves the sharp bound in a separate run. It makes no claim of
simultaneously attaining that peak and the energy comparison.

## Example and boundary

Take $K=2,L=4$ with no permutations or signs. In each input block
use $(1,-1,0,0)$, giving raw spectra $(0,2,0,2)$.
Select both outputs at slot zero and just outer frequency zero at
slots one and three. This is half the outputs. With unchanged block
signs the selected energy is $4^2+4^2=32$ against fair value $16$.
The final block character switches the two frequencies and brings the
selected energy to zero with the peak unchanged.

If different slots have unrelated outer column permutations, a common
block character need not translate frequencies in all slots. For
instance at $K=8$ swap labels zero and one in just one slot. The character
testing the last bit now differs at two positions from its original
values in that slot, so it is no character up to sign there. Distinct
characters agree at exactly four positions. The shift argument loses
its peak guarantee and the recursive proof also needs a single common
outer factor. Neither the discovery result nor these constructions
cover an arbitrary supplied Hadamard.
