# One sparse graph for every vector and its Hadamard transform

Fix any order-$n$ sign Hadamard $A$ and put $U=A^\top/\sqrt n$.
There is a bipartite graph $E$ of maximum degree $O(\log^3(2n))$ on
both sides such that
$$
    E\cap(\operatorname{supp} f\times\operatorname{supp} Uf)
             \ne\varnothing
                   \qquad(0\ne f\in\mathbb R^n).                    \tag{1}
$$
In particular this applies to Walsh, including arbitrary real magnitudes
with no lower bound on the smallest nonzero entry. Equivalently, for
**every** set $S$ of rows, the columns of $U_{\Gamma(S),S}$ are
independent, where $\Gamma(S)$ is the union of their neighbor sets.
Indeed a kernel vector extended by zero violates (1), and a failure of
(1) gives such a vector for its support.

The graph may depend on $A$. Independent uniform random pairs give the
claim with high probability. A deterministic search can check the ranks
for all $S$ with the full reference available. This gives an existence
bound and an exhaustive construction. Obtaining a deterministic list
in near-linear **charged** work remains open here even for Walsh.

## Encoding two sets from below

The [local entropy argument](../kh-sprint-2026-12-19/h1/entropy.md#encoding-and-probing)
encodes an integer line by sampling a signed orthogonal expansion and
rounding. A real line can have many arbitrarily small entries. We encode
**subsets** of the two supports, refining one approximation with the
error of the other. The cost of a refinement will depend on the product
of two set sizes. [Haviv and Regev, Section 1.3](https://arxiv.org/pdf/1507.01768#page=4)
describe the related use of empirical approximations at different
scales for sampling rows of a bounded unitary matrix.

Take $n\ge2$, $m=\lceil\log_2(2n)\rceil$ and $q_i=2^{-4mi}$ for $i\ge0$.
Normalize $\|f\|_2=1$ and set $g=Uf$. For $i\ge1$ define
$$
   S_i=\{x:|f_x|\ge q_i\},\quad T_i=\{y:|g_y|\ge q_i\},\quad
   s_i=|S_i|,\quad t_i=|T_i|,\quad P_i=s_i t_i .
$$
Then $P_i\ge n/4$. In fact the norm of $U_{T_i,S_i}f_{S_i}$ is at
least $1-2\sqrt n q_i$ by omitting the tails on the two sides, and
the Frobenius norm of this matrix is $\sqrt{P_i/n}$.
Stop at the first $b\ge1$ with $P_{b+1}\le2P_b$. Since $P_i\le n^2$,
$$
               b=O(m),\qquad \sum_{i=1}^b P_{i+1}\le4P_b.           \tag{2}
$$

We give a description, using only $U,n$ as public data, of sets
$$
      S_b\subseteq X\subseteq\operatorname{supp} f,\qquad
      T_b\subseteq Y\subseteq\operatorname{supp} g
$$
in $O((P_b/n)m^3)$ bits. Send $b$ and the pairs $(s_{i+1},t_{i+1})$
for $1\le i\le b$. This costs $O(m^2)$ bits. Start the two estimates
$a,c$ of $f,g$ at zero. They will always lie coordinatewise between
zero and the respective true value.

In block $i$ write $s=s_{i+1},\,t=t_{i+1}$. Start with
$r=2^m q_{i-1}$ and halve $r$ exactly $5m+4$ times, ending at $q_i/16$.
At each step maintain
$$
         \|f-a\|_\infty\le r/\sqrt s,\qquad
         \|g-c\|_\infty\le r/\sqrt t .                              \tag{3}
$$
The starting bounds hold initially and on entering each new block
by the preceding final bounds and $2^m\ge\sqrt n$. The one-sided
estimates and the definition of $s,t$ imply
$$
      \|f-a\|_1\le r\sqrt s+n q_{i+1}\le2r\sqrt s,\qquad
      \|g-c\|_1\le2r\sqrt t .
$$
Here $nq_{i+1}\le q_i/16$.

To refine $a$, use $f=U^\top c+U^\top(g-c)$. The last summand is
the mean of a random vector taking values zero or
$\pm2r\sqrt t\,U^\top e_y$. Use probability $|g_y-c_y|/(2r\sqrt t)$
and the sign of the error at $y$, placing leftover mass at zero.
Every coordinate lies in $[-2r\sqrt{t/n},2r\sqrt{t/n}]$. For
$$
                h=\lceil512(st/n)\ln(8n)\rceil
$$
draws, Hoeffding's inequality and a union bound give positive probability
of uniform error at most $\eta=r/(4\sqrt s)$. Indeed the failure bound
is $2n\exp(-h n/(128st))$. Send a successful word of $h$ signed indices
with a zero symbol. Its mean plus $U^\top c$ gives an estimate $z$.
Replace each entry by $\operatorname{sgn}(z_x)(|z_x|-\eta)_+$.
It is between zero and $f_x$, with error at most $2\eta$.

In parallel encode $g=Ua+U(f-a)$ from the **old** $a$ by the same
rule, interchanging $s,t$. Thus both estimates satisfy (3) at $r/2$.
The decoder needs no unknown probabilities, magnitudes or indices
beyond the two words and the header. In particular small residual
entries do not cost extra precision bits.

At the end take $X=\operatorname{supp} a$, $Y=\operatorname{supp} c$.
The last errors are at most $q_b/16$ and neither estimate introduced
false positives. Each block used $O(m)$ steps of two words apiece,
each word costing $O((P_{i+1}/n)m^2)$ bits. Summing by (2) proves the
description bound.

## One list, simultaneously

Group the descriptions by the integer $P=P_b$ used in the proof.
For an absolute $C$ there are at most $\exp(C(P/n)m^3)$ different
output rectangles in a group, each of area at least $P$.
Take $L=\lceil C' n m^3\rceil$ independent uniform pairs. The probability
of missing a particular rectangle is at most $\exp(-LP/n^2)$.
Summing over descriptions and at most $n^2$ groups gives failure
probability $o(1)$ for sufficiently large $C'$, since $P\ge n/4$.
The degree counting repetitions at each given vertex is binomial
with mean $L/n$. By the Chernoff bound all $2n$ degrees are at most
$2L/n$ with probability $1-o(1)$. Remove duplicates. Use the full
graph for the finitely many small orders, including one.

For a small example, a matching alone suffices for Walsh on two bits. Take
$x\mapsto(x_1+x_2,x_2)=Mx$. The one-element minors are nonzero.
On two distinct points of difference $v$, the determinant is nonzero
because $v\cdot Mv=v_1+v_1v_2+v_2=1$. The three-element minors are
nonzero by the cofactor formula since the inverse has no zero entries.
The full minor is invertible. Thus every $S$ passes the rank test.
The unpermuted matching misses the support product for
$f=e_{00}-e_{11}$. This is the principal-minor formulation studied
for small binary cubes by [Zhou, Corollary 2](https://zhou.ac.cn/articles/fpq.pdf#page=6).

At larger Walsh orders $n=2^a$, $\Omega(n\log n)$ edges are necessary
already for $f=e_x-e_z$. To see this use the
[binary polynomial argument](../kh-sprint-2026-12-19/h1/adaptive.md#few-probes-imply-too-many-edges).
On the set of vertices of left degree at most $l=\lfloor a/16\rfloor$
form the binary matrix
$$
             B_{xz}=\prod_{y\in\Gamma(\{x\})}(1+(x+z)\cdot y).
$$
Then $B\circ B^\top=I$ under entrywise multiplication, since for
$x\ne z$ some neighbor of one of them must have $(x+z)\cdot y=1$.
The rows are evaluations of polynomials of degree at most $l$,
so the size of this identity is at most
$\operatorname{rank}(B)^2\le(\sum_{i\le l}\binom ai)^2=o(n)$.
The last estimate follows by evaluating the binomial expansion at
$1/15$, which bounds the sum by $(15^{1/16}\cdot16/15)^a<2^{a/2}$.

## Marked errors and a limitation of the graph

In the [two-estimate problem](../hs-safe/repair.md) suppose a marked
set $S$ of at most $k$ rows contains the errors of the estimate $y$
for $A\mathbf1$, and $v$ agrees with $A^\top y$ off a marked column
set $D$. If $D$ misses $\Gamma(S)$, then given the graph one can read
$S\times\Gamma(S)$ in $O(k^2m^3)$ scalar probes and solve uniquely
for $x=A\mathbf1-y$ on $S$ by
$$
              A_{S,\Gamma(S)}^\top x_S=(n\mathbf1-v)_{\Gamma(S)} .
$$
This statement counts queries after the graph has been supplied.

To guarantee full column rank in these fixed neighbor equations on
$\Gamma(S)\setminus D$ for **every** $S,D$ of size at most $k$
would require at least $n(k+1)$ edges already at Walsh
when $k$ is dyadic and $k^2<n$. Fix a subspace $V$ of size $k$.
Every coset $S$ of $V$ and every coset $T$ of $V^\perp$ occur
together as the exact supports for a character times $1_S$ and
its transform. There are $n$ disjoint rectangles $S\times T$.
Each needs at least $k+1$ distinct sampled columns there or $D$
can erase them. At $k^2=n$ the entire second support can be erased,
as in the [square example](../hs-safe/square.md).

### An alternative with preprocessing for arbitrary marked erasures

For completeness the marked problem admits a different short advice
list when $k^2\le(1-\delta)n$ for fixed $0<\delta<1$. Given this list,
the estimates, and both marked sets of size at most $k$, the online
cost is $\widetilde O_\delta(n)$ including all entry probes for integer
$y\in[-n,n]^n$. This uses a separate restricted isometry result and
allows the sampled columns to depend on $D$.

Take a sufficiently small fixed $\epsilon\le\delta/4$. By
[Haviv and Regev, Theorem 4.5](https://arxiv.org/pdf/1507.01768#page=14)
there is $q=O_\delta(km^3)$ such that for a list $J$ of $q$ independent
uniform columns, with repetitions,
$$
       (1-\epsilon)\|z\|_2^2\le q^{-1}\|(A^\top z)_J\|_2^2
                       \le(1+\epsilon)\|z\|_2^2
$$
for every $k$-sparse $z$, with failure probability at most $n^{-4}$
for large $n$. Apply that theorem to $U$, increasing the sparsity
parameter to at least $m$ so its exponent $\Omega(\log n\log(k/\epsilon))$
suffices. This still gives the displayed upper bound on $q$.

Take $\lceil C_\delta n m/q\rceil$ independent lists, of combined
length $M=\widetilde O_\delta(n)$. All pass the test simultaneously
with high probability. Also each column occurs at most
$(1+\epsilon)M/n$ times overall with high probability by Chernoff
and a union bound. Fix lists satisfying both. By scanning these
indices choose a list with at most $(1+\epsilon)q |D|/n$ occurrences
in $D$ and remove them, obtaining $J'$. Every lost squared value
is at most $k\|z\|_2^2$. Thus the eigenvalues of
$G=A_{S,J'}A_{S,J'}^\top/q$ lie in
$$
    [1-\epsilon-(1+\epsilon)k^2/n,\ 1+\epsilon]
                    \subseteq [\delta/2,1+\epsilon] .
$$
Read $A_{S,J'}$, form $w=A_{S,J'}(n\mathbf1-v)_{J'}/q=Gx_S$
and iterate $u\gets u+w-Gu$ from zero. Each step multiplies the error
norm by at most $1-\delta/2$. Initially it is at most
$2n\sqrt k$. After $O_\delta(m)$ steps round to the unique integer
in each coordinate within distance strictly less than $1/2$. Apply
$G$ by two rectangular products, spending $O(kq)$ operations per
step in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).
Small orders can use a full scan. Neither finding the advice from
raw entries nor obtaining the estimates and marks is included.

## What the pair guarantee tests

For every orthogonal alternative $B/\sqrt n$ a nonzero rank-one
difference $A-B=uv^\top$ is detected by (1). Indeed the difference
columns are orthogonal to every unchanged column of $A$, so
$\operatorname{supp} A^\top u\subseteq\operatorname{supp} v$.
Every cell of the resulting product is a discrepancy. At Walsh the
known [single-switch argument](../kh-sprint-2026-12-19/h1/rank2.md#2-the-hard-pivot-at-walsh)
already provides explicit near-linear probes for sign alternatives.

At higher rank, a difference column $u$ still has $A^\top u$ supported
on changed columns. The resulting pair may consist of a changed row
and a changed column that agree **at that cell**. Indeed in the
order-four example, negate row $00$ and column $00$ together. This
preserves the Hadamard property and the entire matching. The six
changes form two nonempty rectangles with disjoint row and column
projections, so the real rank of the difference is two.

A further question
is whether one can test the actual discrepancy pattern using a
deterministically generated graph at a Walsh prediction, without the
[column norm bound](realrank.md#a-scalar-entry-theorem). The existence
proof does not give a charged algorithm for this or for unrestricted
[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md).
