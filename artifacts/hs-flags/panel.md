# What weighted column panels leave undecided

Let $A,C$ be raw sign Hadamards at distance at most $nK$ in order $n$,
where $1\le K\le\operatorname{polylog}(2n)$ is a known integer. We have
scalar reads of $A$ and a public circuit for $C$ with the [charged setup,
transpose and packed operations](orthogonal.md) in $\widetilde O(n)$.
Normalize the $m$ real bank rows to unit vectors $u$ or zero. Write
$\lambda=\sqrt{2\ln(4mn)}$.

## A deterministic panel and a common mask

For any $\epsilon\in(0,1]$ with $1/\epsilon\le\operatorname{polylog}(4mn)$, one
batch of $O(m\epsilon^{-2}\log(2n))$ whole columns in $\widetilde O(mn)$
charged work either finds a differing row or guarantees
$$
          \sum_{j:A_{ij}\ne C_{ij}}u_j^2 \le K\epsilon               \tag{1}
$$
for every bank row and every $i$. The guarantee holds simultaneously for
all such $A$ agreeing on the panel. A hit suffices for a
[retry](prediction.md#one-bank-on-one-supplied-table).

For each nonzero $u$ sample to match the means of all $C_{ij}C_{aj}$
under $p_j=u_j^2$ within $\epsilon$. Put $D=(C-A)/2$. Each row of
$X=DC^\top/n=-AD^\top/n$ has absolute sum at most $K$, and $D=XC$.
Thus the empirical mean of $C_{ij}D_{ij}$ differs from its true mean
by at most $K\epsilon$. On a miss the former vanishes and the latter
is the left side of (1).

For the cost, take $\epsilon$ down to a reciprocal power of two.
Set $Q=4n/\epsilon$ and round $p$ down to multiples of $1/Q$ by
binary search, adding the leftover to one coordinate.
This costs at most $\epsilon/2$ in $\ell_1$. Use the
[centered panel](../hs-actions/stability.md#choosing-rows-without-knowing-the-changes)
with accuracy $\epsilon/2$ on the multiset of $Q$ copies and
[the same factors](../hs-actions/seed.md#correlations-transfer-to-the-unknown-table).
Bisect in copy order by count. For a part with multiplicities $w$ the
matrix of product sums is $C\operatorname{diag}(w)C^\top$, applied to
one packed vector. Previous columns come from the public circuit.
Clearing by $16Q/\epsilon$ per factor keeps the residue sizes
polylogarithmic. Each comparison costs $\widetilde O(n)$ including
decoding. Only the resulting columns require reads of $A$.

In particular a common mask meeting the sharp peak bound **exists**
after a miss for a suitable such $\epsilon$. Let $N$ be the explicit
[local count bound](../kh-sprint-2026-12-19/h1/local.md#exact-identities-and-encoding),
so $\ln N=O(K^4\log^2(2n))$. Put $\delta=\ln(4/3)/\lambda$. Independent
fair signs $s$ exceed peak $\lambda-\delta$ on $C$ with probability at
most $2mn\exp(-(\lambda-\delta)^2/2)\le2/3$. By (1) the probability of
any $|2D_i\operatorname{diag}(s)u|>\delta$ across the agreeing tables
is at most $2mnN\exp(-\delta^2/(8K\epsilon))$. Take
$\epsilon\le\delta^2/(8K\ln(12mnN))$ within a factor two of this bound.
The sum is below one. This leaves deterministic selection in charged
work open.

## Masks correlated with a quadratic can fail

At binary Walsh $C$ of order $n=2^k$ take $m=1$ and $u=\mathbf1/\sqrt n$.
Let $s$ meet the peak bound on $C$ and have absolute correlation
$\theta=|\mathbb E_x s_x q(x)|\ge1/\operatorname{polylog}(n)$ with a quadratic
phase $q(x)=(-1)^{P(x)}$ on the $k$ bits. Prescribe any $h$ full rows and $c$
full columns with
$$
                    2h+c/2\le\theta^2\sqrt n/(2\lambda).
$$
For all sufficiently large orders there is a sign Hadamard agreeing
on these lines within $6n\lambda/\theta$ changes of $C$, with **each
row's changed mass at most $3\lambda/(\theta\sqrt n)$**, on which $s$
fails. The lines may be chosen adaptively on $C$ and the mask afterwards.

Choose the global sign of $q$ for correlation $+\theta$. Pairing off
nonorthogonal vectors for the alternating polar form of $P$ and passing
each time to the orthogonal complement gives coordinates $(x,y,z)$ with
$q=(-1)^{x\cdot y}$ up to an affine phase. The remaining polynomial
has zero polar form, hence is affine. Absorb the affine phase into $s$
by translating row labels and a global reversal. Write $x,y$ on $r$
bits each, $b=2^r$ and $t=n/b^2$ for the number of $z$ labels.
The transform $Cq/\sqrt n$ lives on rows $i=(a,d,0)$, with value
$\sqrt t\,\zeta_i$ for $\zeta_i=(-1)^{a\cdot d}$ by summing first on
$y,z$. For $i$ uniform on those rows, orthogonality gives
$$
           \mathbb E_i\,\zeta_i(Cs)_i/\sqrt n=\theta\sqrt t\le\lambda.
$$
Thus $b\ge\theta\sqrt n/\lambda$.

Choose $L=\lceil5\lambda/(\theta\sqrt t)\rceil$ disjoint affine sets
$H_j$ of size $bt/2$ on which $x\cdot y=0$, each including all $z$
values. Indeed take $y=M_j x$, restricting $x$ by one fixed nonzero
linear bit equal to one on its first $2\lfloor r/2\rfloor$ bits.
Use alternating matrices with pairwise invertible differences on those
bits and zero on any leftover bit. For $p=\lfloor r/2\rfloor$ take
blocks $\left(\begin{smallmatrix}0&B\\B^\top&0\end{smallmatrix}\right)$
with $B$ representing multiplication by each element of $\mathbb F_{2^p}$ in one
binary basis. There are $2^p\ge L$ eventually.

Translate $H_j$ by $(d,a,0)$ to $J_j$. On $J_j$ one has
$\zeta_i C_{i,:}=q$. Negate $J_j$ on the rows $i+(\operatorname{dir}H_j)^\perp$,
skipping this switch if it touches a prescribed line. Each switch costs
$n$ entries. A pair of rows separated by its row set has product summing
to zero on $J_j$ by character cancellation. The $J_j$ are disjoint, so
all retained switches together preserve orthogonality.

Before skipping, the mean of $\zeta_i\sum_{w\in J_j} C_{iw}s_w/\sqrt n$
is $\theta\sqrt t/2$ by uniform translation. Its magnitude is at most
$\sqrt t/2$. The $2b$ switched rows all lie in the $b^2$ possible target
rows, so the probability of skipping is at most
$(2h+c/2)/b\le\theta/2$. Thus each retained contribution, counted as
zero on a skip, has mean at least $\theta\sqrt t/4$. For the resulting
table $A(i)$,
$$
       \mathbb E_i\,\zeta_i(A(i)s)_i/\sqrt n
              \le (1-L/2)\theta\sqrt t<-\lambda .
$$
Some target fails. The mass bound is $L/(2b)$ or less, and
$L\sqrt t\le6\lambda/\theta$ gives both claims.

For example at $b=64,t=1$, take $s=q$, target zero and six switches
without skips. The signed output at zero goes from $1$ to $-5$ after
normalization, with changed mass $3/64$. For this bent mask the proof
permits $2h+c/2\le b/2$ whenever enough switches are available.
The [earlier cube bound](../kh-sprint-2026-12-19/h1/cube.md) covers
arbitrary masks with a smaller budget for arbitrary columns. Neither
obstruction covers scattered probes. In fact [Walsh reconstruction](../kh-sprint-2026-12-19/h1/polynomial.md)
handles polylogarithmic $K$ with those probes.
