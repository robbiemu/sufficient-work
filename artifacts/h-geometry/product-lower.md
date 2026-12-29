# One exact subset sum needs more than one logarithm of probes

For every sufficiently large power of two $t$ and **any fixed half** $S$ of its columns, computing
$$
 A1_S
$$
on a supplied order-$t$ sign Hadamard takes $\Omega(t(\log t)^{3/2})$ scalar entry probes in the deterministic worst case. This counts setup and allows arbitrary computation and fully adaptive probes. The same bound holds for some fixed nonnegative integer vector with entries at most $t$, even without the extra Walsh stage used below for the half. All products use raw signs. All logarithms here are base two.

The difficulty is that one entry can depend on many hidden choices. We split those choices between two parties. They can simulate each probe with two bits, yet they need many bits to distinguish products even on a family whose matched inputs all have **the same answer**.

## Many ways to pass through one pair of digits

Use the [rank tail](rank-tail.md) at order $n=16^k$. For an absolute $c>0$ and large $k$ it supplies a distribution on sign Hadamards $M$ such that
$$
 M\mathbf1=\sqrt n\,\mathbf1,\qquad
 \Pr\{\operatorname{rank}(M-M')<0.64n\}\le 2^{-c n(\log n)^2}
$$
for independent draws. Ranks are real. The column sums also equal $\sqrt n$ by orthogonality.

Use two digits of size $n$, so local vectors have $N=n^2$ coordinates. Let $F$ apply an independent draw along the first digit for each fixed second digit. Let $G$ apply independent draws along the second digit for each fixed first digit, independently of $F$. Thus $F^\top F=G^\top G=nI$. For prescribed integer vectors $x,y$ let
$$
 \mathcal Z(x,y)=\{z:z=Fx,\ y=Gz\text{ for some allowed }F,G\},\qquad
 D(x)=\max_{y:\mathcal Z(x,y)\ne\varnothing}\log|\mathcal Z(x,y)|.
$$

Fix $0<\gamma\le\min(1/8,c/2)$ and set $h=\lfloor\gamma(\log n)^2\rfloor$, $U=2^h$. For **any** independent integer input coordinates with maximum atom at most $2/U$ apiece and $\mathbb E\|x\|_2^2\le NU^2$, we claim
$$
 \mathbb E D(x)\ \ge\ 0.2Nh \tag{1}
$$
for all sufficiently large $k$.

Draw $x$ independently of the matrices and put $z=Fx$, $y=Gz$. A fixed rank-$j$ linear system in $x$ has probability at most $(2/U)^j$ of holding, by fixing the coordinates outside $j$ pivot columns. For one pair of independent local draws,
$$
 \mathbb E(2/U)^{\operatorname{rank}(M-M')}
 \le 2^{-c n(\log n)^2}+2^{-0.64n(h-1)}
 \le 2^{-0.62nh}.
$$
The rank of $F-F'$ adds over $n$ independent blocks. Hence the mean collision probability for $z$ given $x$ is
$$
 \Pr\{(F-F')x=0\}\le 2^{-0.62Nh}.
$$
For $y$ given $z,x$ the corresponding probability is $\Pr\{(G-G')Fx=0\}$. Condition on the matrices and use the same rank bound since $F$ is invertible. This step allows dependence between coordinates of $z$.

Conditional entropy is at least minus the logarithm of the mean conditional collision probability, by Jensen's inequality applied to minus the logarithm of the conditional mass at the sampled value. Thus
$$
 H(z\mid x),\ H(y\mid z,x)\ \ge\ 0.62Nh .
$$
On the other hand $\mathbb E\|y\|_2^2=n^2\mathbb E\|x\|_2^2\le N(nU)^2$. Encode each coordinate by a sign bit, a unary quotient of its magnitude by $nU$ and a fixed-width remainder. The average expected quotient is at most one by Cauchy–Schwarz. This prefix code gives $H(y\mid x)\le H(y)\le N(h+\log n+3)$. Consequently
$$
 \mathbb E D(x)\ \ge\ H(z\mid x,y)
 = H(z\mid x)+H(y\mid z,x)-H(y\mid x)
 \ge N(0.24h-\log n-3).
$$
This proves (1) since $h$ grows quadratically in $\log n$.

## Stacking the pairs

Let $r=2^{\lfloor\log k\rfloor}$ and $T=N^r$. Index a vector of length $T$ by $r$ pairs $p_1,\ldots,p_r$ of size-$n$ digits. Write $E_i x$ for the vector taking value $x(p_i)$ independently of all other digits. Consider the input
$$
 v=\sum_{i=1}^r E_i x_i .
$$
For each $i$ fix $y_i$ attaining $D(x_i)$ and one witness $F,G$ per $z\in\mathcal Z(x_i,y_i)$. At stage $i$, for **each** fixed tuple of the other digits, choose such a $z$ separately and act on pair $i$ with the corresponding $F$ followed by $G$. Alice owns all the first transforms and Bob all the second transforms. A matched input to the parties uses the same $z$ for both choices on each slice. A crossed input takes Alice's choices from one matched input and Bob's from another.

Every combination gives a sign Hadamard. Each digit is acted on exactly once. For a physical row and column, the intermediate address at any step is forced. It consists of row digits already acted on and column digits still untouched. The matrix entry is the product of the local signs on that single path. Orthogonality follows by multiplying the scaled orthogonal factors, each of squared scale $n$. The dependence of the local factors on all spectator digits is allowed because at each step the action is block diagonal on those slices.

For comparing outputs only, divide each pair of transforms by $n$. The resulting orthogonal operator fixes any vector independent of the current pair, since all local factors have row sums $\sqrt n$. Therefore all matched choices give
$$
 \sum_{i=1}^r E_i(y_i/n)
$$
as the normalized output.

Take any two distinct matched choices and cross them. Let $i$ be the first stage at which their intermediate vectors differ on some slice. Up to that stage the current pair's contribution is still $E_i x_i$, and all other contributions are independent of pair $i$. On a differing slice the crossed output for this contribution is $G' z/n$, while the prescribed output is $G' z'/n=y_i/n$. They differ by invertibility and have equal Euclidean norm. The inner product with $y_i/n$ is therefore strictly smaller for the crossed output, with equality on agreeing slices. Summing proves a strict decrease in the projection on $E_i(y_i/n)$ compared with the matched run. Every later orthogonal stage fixes this test vector, so the decrease persists. This prevents later mismatches from canceling the first one.

For example take $n=4$, $R=J-2I$ with $J$ all ones, and a transposition matrix $P$. Regard $x=I_4$ as a two-digit array. Acting on the left and right by $R,R^\top$ gives $4I_4$, as does acting by $PR,(PR)^\top$. The intermediate arrays $R$ and $PR$ differ. Crossing gives $4P$, whose inner product with $4I_4$ is $32$ instead of $64$. This illustrates the projection argument only.

## Charging an adaptive probe

The parties simulate a deterministic probe tree. For each requested entry Alice sends the product of her local signs and Bob sends the product of his. Public factors are known to both. Thus two bits recover the answer and keep the next address common. A fixed transcript is a rectangle in the two private inputs, since each message depends only on earlier messages and its sender's data. In particular if two matched choices had the same transcript, their crossing would have that transcript and the same output, contrary to the strict projection decrease.

There are $T/N$ slices per pair. Counting matched choices forces a worst-case probe count of at least
$$
 \frac{T}{2N}\sum_{i=1}^r D(x_i). \tag{2}
$$
Indeed a binary protocol of depth $2q$ has at most $2^{2q}$ terminal transcripts. No sum of conditional lower bounds over the stages is used.

For the integer result take $x_i$ all equal to a single good realization from (1) using independent uniform coordinates in $\{0,\ldots,U-1\}$. The input is fixed, has entries at most $rU\le T$ for large $k$, and (2) gives $\Omega(Trh)$ probes.

## A single fixed half

Introduce one public initial Walsh transform of order $m=2rL$, where $L=U^2$, written $W_2\otimes W_r\otimes W_L$ in raw signs. Its input digit is $(e,i,l)$ and output digit $(f,a,b)$ with $e,f\in\{0,1\}$. Use the other $r$ pairs as before. For every $i,l,p_i$ draw an independent uniform sign $\sigma_{i,l,p_i}$. Use the one input
$$
 v[(e,i,l),p_1,\ldots,p_r]=\frac{1+(-1)^e\sigma_{i,l,p_i}}2 .
$$
Exactly one of each two entries indexed by $e$ is active. The width is $t_0=mT$.

After the public transform, every slice $w=(1,a,b)$ has vector $\sum_i E_i x_{i,w}$ with
$$
 x_{i,w}(p_i)=W_r[a,i]\sum_l W_L[b,l]\sigma_{i,l,p_i}.
$$
For each fixed $i,w$ the coordinates are independent sums of $L$ uniform signs, of second moment $L$. The largest atom is
$$
 2^{-L}\binom{L}{L/2}=\prod_{j=1}^{L/2}(1-1/(2j))
 \le (1+L/2)^{-1/2}\le 2/U,
$$
using the harmonic sum bound. By (1) and linearity of expectation there is a **single** choice of the input bits with
$$
 \sum_{w:f=1}\sum_i D(x_{i,w})\ \ge\ (m/2)r\cdot 0.2Nh .
$$
This requires no independence across Walsh outputs. Fix that input before choosing the private factors or the probe algorithm.

Choose the remaining stages separately for each $w$ as in (2), using fixed factors when $f=0$. The first differing stage argument works within any differing $w$, since this digit never changes again. The public initial transform acts on one fresh digit and therefore preserves the single path for every entry. Applying the transcript count to the product of the matched sets gives at least $0.05t_0rh$ probes.

## Widths and the scope for selection

For either construction, any power-of-two enlargement by a factor $P$ is possible. Use $P$ independent copies on an extra digit, repeat the input, then apply the public $W_P$ along that digit. Its invertibility preserves every crossed disagreement. The entry still has a unique path and the matched log count multiplies by $P$.

Given $t=2^D$ large, take $k=\lfloor\sqrt{D/20}\rfloor$. Both widths fit since $\log T=8kr\le8k^2$ and $\log m=1+\log r+2h\le1+\log k+4k^2$. Enlarge to $t$ as above. Now $rh=\Theta(D^{3/2})$. A fixed column permutation takes the constructed half to any prescribed half with one-for-one probe simulation. This proves both claims.

For the [signed task and the HS amplification](amplification.md), let $q(S)$ be the worst-case deterministic optimum to return *some* signs supported on $S$ and their exact product. The signed-digit recursion costs at most $\lceil\log(2t+1)\rceil\max_S q(S)$ probes for an unsigned subset product. Hence $\max_S q(S)=\Omega(t\sqrt{\log t})$. With the outer size $B$ there and $d=Bt$, the direct sum gives $\Omega(d\sqrt{\log d})$ probes for some one-vector zero-one bank at these widths. This corollary loses one logarithm and allows the support to change. In particular it does not transfer the exact subset exponent to mask-only selection. The fixed-half proof uses the actual input values in the projection test. Arbitrary returned signs can change those values, and on full support one signed task can simply copy a row. The near-linear [HS criterion](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) remains open.
