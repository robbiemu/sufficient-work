# How far can the minimum cost rise outside the gap?

These are additional internal arguments from the [audit](review.md), pending
independent review. Use the [pointwise model](../../omission/theorem.md) with
unrestricted finite hidden vectors, $B=\|v\|>0$, $0<\rho<1$, known tie
priority and full fallback. Keys omit the common query normalization.
Write $\ell=n-k$, $m=\min(k,\ell)$ and $r=|F\setminus S|$.

The lower bound $(1-\alpha)m$ on expected paid rows **cannot increase**
just by excluding the gap, requiring strict orders, or even fixing the
number of exchanges on a passing panel. A particular panel can cost much
more. For instance, when $t_{(k+1)}>-B$ every visible insider is forced
by a singleton failure. When $t_{(k)}<B$ every visible outsider is forced.
If both conditions hold, all $n$ are forced. Each forced row costs at
least $1-\alpha$ in expectation because approving while omitting it would
also approve its failure.

## A certificate that permits exchanges

Assume $k\le\ell$. Choose $s>B$ from public information. Let
$a_i=\langle p,h_i\rangle$, $C=\{i:a_i>0\}$ and require $S\subseteq C$.
Compute
$$
 L=\|(d_S)_{\rm visible}\|,\quad r_*=\min(k,|C\setminus S|),\qquad
 D^2=\max_{i\in S,\,o\in C\setminus S}
 \left(\|h_i-h_o\|^2+\frac{(a_i+a_o)^2}{(s-B)^2}\right).
$$
Use $D=0$ for an empty maximum. Require $L>0$ and
$(r_*D)^2\le(1-\rho^2)L^2$. The remaining tests ask whether every
insider has full key at least $s$.

When these tests pass, every row of $S\cup F$ has key at least $s$.
Thus $a_i\ge s\|g_i\|-B\|u_i\|>(s-B)\|u_i\|$ on this union.
Pair outgoing with incoming rows. Center subtraction cancels and
$\|d_S-d_F\|\le r_*D\le\sqrt{1-\rho^2}\|d_S\|$.
This distance is strictly below $\|d_S\|$, ensuring a positive dot.
Projecting $d_S$ perpendicular to $d_F$ bounds the sine by
$\sqrt{1-\rho^2}$, proving the target.

Refuse if any public requirement fails. Otherwise every failing panel
has some insider below $s$. Test a uniform subset of insiders with size
rounded between adjacent integers to mean $k(1-\alpha)$. Approve on
clean tests and complete in full otherwise. The fixed bad row is missed
with probability $\alpha$. On every panel passing all tests the cost is
exactly $k(1-\alpha)$ in expectation. This procedure uses no stored
reference. It charges only oracle rows.

## Strict panels at every possible overlap

Take $0\le r\le\min(k,\ell-1)$. The only other possible exchange count
for $k\le\ell$ occurs at $k=\ell=r$. There $F=S^c$ forces $d_F=-d_S$, so
no panel passes. Put $q=(4,0\mid1)$, $s=3$, $R=10n/(1-\rho)$ and
$\delta_i=i/(10n)$ for one-based IDs.

| IDs | $h_i$ | $u_i$ |
|---|---|---|
| $1,\ldots,k$ | $(1,\delta_i)$ | $0$ |
| $k+1,\ldots,k+r$ | $(1,\delta_i)$ | $1/4$ |
| $k+r+1,\ldots,n$ | $(-R,R\delta_i)$ | $0$ except $u_n=5R$ |

Both orders are strict. The first $k$ are visible winners and their full
keys lie in $(3,4)$. The next $r$ have keys
$(17/4)/\sqrt{17/16+\delta_i^2}>4$. The last ID has key
$1/\sqrt{26+\delta_n^2}\in(0,1)$ and any other negative visible row
has negative key. Each group has distinct keys. Thus the exchange count
is $r$ and $t_{(k+1)}>0$. The panel lies outside the gap.

Here $r_*=r$, $D<5$ and the first coordinate gives
$L\ge k(\ell-r)(1+R)/n$. Hence the public test and every insider
test pass. The cost above is optimal since all insiders are forced.
For $k>\ell$ start with selection size $\ell$, negate the query and
reverse ID order to complement both selections even on ties. Both
updates change sign, the exchange count stays fixed and all probe costs
and risks are preserved.

## A family where singletons and packing both miss part of the cost

Take $2\le t\le\min(k,\ell)$, $q=(4\mid1)$ and the same $R$.
Use scalar visible components all equal to one except $h_{k-t+1}=R$.
Only the first $k-t$ rows have nonzero hidden entries, all $1/4$.
By priority $S=F=\{1,\ldots,k\}$. The first $k-t$ have maximum key
$\sqrt{17}$ and the rest key $4$. Every insider is a singleton failure
support.

Freeze the insiders. An outsider can enter only with key above $4$,
equivalently $0<u<8/15$. The first $k-t$ keep priority even at the
maximum. If fewer than $t$ outsiders change, the row with visible $R$
stays selected. The updates have common visible component
$(1-k/n)(R-1)$ and hidden difference at most $8(t-1)/15$.
The same distance bound as above proves a pass. In contrast, changing
any $t$ outsiders to $1/4$ removes the large row. With $K=k/n$ the
visible contribution to the dot is $-K(1-K)(R-1)^2$, and the hidden
contribution is
$(k(1-K)-t)k(1-K)/16$. The sum is negative. Thus the other minimal
failure supports are **all** $t$-subsets of the $\ell$ outsiders.

For $0\le z\le1$ define $H(z)$ by linearly interpolating the points
$$
 \left(\binom{j}{t}/\binom{\ell}{t},\,j\right),
 \qquad j=t-1,\ldots,\ell .
$$
At approval probability $P>0$ put $z=\min(1,\alpha/P)$. The exact
maximum expected saving is $P(kz+H(z))$, feasible under an integer
approval cap $b$ exactly when $kz+H(z)\ge n-b$.

Indeed, conditional on approval, the expected number of omitted insiders
is at most $kz$. For the number $U$ of omitted outsiders, summing over
all $t$-subsets gives $\mathbb E\binom Ut\le z\binom{\ell}t$.
The successive differences $\binom{j}{t-1}$ are nondecreasing, so
linear interpolation and convexity give $\mathbb EU\le H(z)$.
The cap requires at least $n-b$ omissions on approval.

To attain the bound, enter with probability $P$. For a uniform
$V\in(0,1)$ use omission counts
$\lfloor kz+V\rfloor,\lfloor H(z)+1-V\rfloor$. These have the desired
means, sum to at least $\lfloor kz+H(z)\rfloor$, and realize the
interpolation by adjacent rounding. Choose uniform omitted subsets
within each side and compare the rest exactly to the passing reference.
The chance of entering and missing a specified singleton or a specified
outsider $t$-set is $Pz\le\alpha$. Every failure with matching public
data contains one of these supports. Refuse all public or probed
mismatches and charge full fallback, including skipped trials. This
last rule is pointwise and stores its reference.

For $n=5,k=t=2,\alpha=1/20$ the outsider pairs form a triangle.
The fractional packing has total weight $2+3/2$ by half-weighting
its edges, giving paid cost at least $133/40$. This packing is maximal
since any support using no insider needs two outsiders. The exact
uncapped cost is $15/4$. Indeed $P=1$ is optimal since unused mass can
approve with no omissions after exact comparison. Here $H(1/20)=23/20$.
The [local checks](check.txt) include this boundary.
