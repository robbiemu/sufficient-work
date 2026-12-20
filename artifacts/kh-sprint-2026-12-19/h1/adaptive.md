# A fully adaptive lower bound for returning only a mask

For $d=2^K$ and all sufficiently large $K$, any deterministic [H1](../../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) selector with scalar entry access must make $\Omega(d\log d)$ probes, even with unlimited computation. This holds on **the Walsh transcript**, with **one positive bank row** $x_y=1+y/d$ in natural binary order. It suffices that the selector work on Walsh with just an unknown permutation of its columns fixing column zero. Row labels can be given. This class has dephased binary rank exactly $K$. All access including setup counts. Unlike the [bounded-batch argument](hidden.md), there is no bound on the number of times an address can depend on previous answers. This lower bound is compatible with near-linear selection. It gives no lower bound for a supplied circuit or a promise of Walsh alone.

## A graph of unobserved switches

Identify the labels $0,\ldots,d-1$ with $G=\mathbb F_2^K$. Write $\oplus$ for binary addition, with ordinary integer arithmetic in $x_y$. Use signs $W[t,y]=(-1)^{t\cdot y}$. On the Walsh run with the given bank let $P_y$ be the set of physical rows inspected at column $y$. Enlarge the transcript to include all of row and column zero, using at most $2d$ extra probes. Fix the proposed mask $s$. Put $\lambda=\sqrt{2\ln(4d)}$, so the unnormalized target is $\lambda\|x\|_2<2\lambda\sqrt d$.

For each $v\ne0$ use the row hyperplane $R_v=\{t:t\cdot v=1\}$ and the partition of columns into pairs $\{y,z=y\oplus v\}$. Add the undirected edge $yz$ if neither endpoint has a probe in $R_v$. Within this fixed direction any subset of the resulting pairs can be switched on $R_v$ simultaneously. Rows on the same side keep all their products. Across the two sides the original product sums to zero within each pair. Thus the matrix remains Hadamard. In fact $W[t,z]=(-1)^{t\cdot v}W[t,y]$, so switching a pair simply **exchanges its two columns**. Column zero stays fixed. Every resulting table has binary rank $K$ since its negative-entry indicator matrix consists of all linear characters in bits with permuted columns. No answer changes, so by induction on the probes the algorithm returns exactly $s$ on every such completion. This is the [rank-one switching argument](probes.md) at a hyperplane.

At any one target row $t\in R_v$, the contribution of a free pair has absolute value
$$
 |s_yx_y-s_zx_z|\ \ge\ |y-z|/d.
$$
Align all free contributions with the retained sum. A correct selector must therefore satisfy
$$
 \sum_{yz\ {\rm edge},\ y\oplus z=v} |y-z|/d \le \lambda\|x\|_2.
$$
Each direction can use its own completion. For $2^j\le v<2^{j+1}$ we have $|y-z|\ge2^{j+1}-v$, because the highest changed bit outweighs all the lower changed bits by at least this much. Consequently the total number of edges is bounded by
$$
 e\ \le\ 2\lambda d^{3/2}\sum_{j=0}^{K-1}\sum_{v=2^j}^{2^{j+1}-1}
 \frac1{2^{j+1}-v}
 \ \le\ 2\lambda d^{3/2} K(1+K).
 \tag{1}
$$
Here the inner sum is a harmonic number. The ramp in the input is useful even though the mask is arbitrary. With constant input, equal signs can cancel a pair exactly.

## Few probes imply too many edges

Let $S$ be the set of columns with $|P_y|\le L=\lfloor K/32\rfloor$. On $S\times S$ form the binary matrix
$$
 B_{yz}=\prod_{t\in P_y}\left(1+t\cdot(y\oplus z)\right).
$$
Its diagonal is one. Off the diagonal $B_{yz}B_{zy}=1$ exactly on the edges. Each row is the evaluation on $z\in S$ of a polynomial of degree at most $L$, hence lies in the span of at most $N=\sum_{i=0}^L\binom Ki$ squarefree monomial evaluations. Therefore the entrywise product $B\circ B^\top$ has binary rank at most $N^2$, by expanding each factor as a sum of at most $N$ rank-one matrices. On any independent set the corresponding principal submatrix is the identity. This is the elementary fooling-set rank argument, applied only after removing edges.

If $n=|S|>0$, a random ordering and retaining vertices earlier than every neighbor gives an independent set in $S$ of expected size at least $n^2/(n+2e)$, by Cauchy applied to the reciprocals of one plus each degree. Thus
$$
 n^2\le N^2(n+2e).
$$
By the binomial theorem at $1/31$, $N\le31^{K/32}(32/31)^K=2^{H_2(1/32)K}$ with binary entropy $H_2(1/32)<1/4$. Substitution of (1) gives $n=o(d)$ since $N\sqrt{d+2e}=d^{3/4+H_2(1/32)}\mathrm{poly}(K)$ up to an upper constant. Hence all but $o(d)$ columns use more than $K/32$ distinct probes in the enlarged transcript. Even subtracting the added axes costs only $2d$. The same proof allows every fixed fraction $\alpha<1/2$ with $H_2(\alpha)<1/4$.

## Scope and small check

This rules out $o(d\log d)$ scalar reads in the worst case for the mask itself. It does not require identifying the matrix, exposing a pivot, a round limit, a particular proof system, or restrictions on the sets of addresses. A word exposing $w$ specified entries gives only the divided bound. The algorithm can still use $d$ times a polynomial in $\log d$ probes. Reading $K$ independent row labels on every column recovers the permutation exactly. After this reindexing the [verified Walsh algorithm](../../../records/73193263-8646-4757-b4e3-57aab9e79b51.md) suffices. So at $m=1$ the worst-case number of scalar probes on this class is $\Theta(d\log d)$, even for the mask alone.

Run `python3 -B adaptive_check.py` here. It compares the switch graph with the entrywise product, checks the integer and harmonic inequalities, and constructs a violating column permutation without changing any answer. It also tests a finite transcript chosen in response to earlier signs. At $d=256$ its fixed signs have unnormalized Walsh peak $511/16$. Exchanging 64 unobserved pairs at $v=128$ gives target magnitude $959/4$. The script illustrates the proof. The asymptotic lower bound uses (1) and the rank calculation above.
