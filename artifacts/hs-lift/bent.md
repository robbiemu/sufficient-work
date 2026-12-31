# A mask with optimal Walsh peak can serve unrelated tests

The [learned order](scale.md#the-two-orders) fills affine flats. This led us to ask whether one can **always** leave nearly the optimal number of Walsh pairs unread along such a chain, regardless of the observed orientations. We get a worst-case result below from a more general fact. Randomize the split of the column labels before choosing a bent function. A few orders of correlations of a restricted Fourier transform control the exceptional splits.

Let $n=2^k$, $M=2^{\lfloor k/2\rfloor}$, $N=n/M$, $R=N/M\in\{1,2\}$. Choose uniformly random binary linear coordinates $(x,y)$ of sizes $M,N$ on the column labels. Choose a uniform balanced map $\pi$ from the $y$'s onto the $M$ frequencies of $x$ (each occurs $R$ times), and independent fair signs $\epsilon_y$. Use
$$
                    q(x,y)=\epsilon_y(-1)^{x\cdot\pi(y)}.              \tag{1}
$$
This is a Maiorana–McFarland bent construction for even $k$. For both parities the raw Walsh peak is exactly $N$. Summing on $x$ leaves $R$ terms of magnitude $M$. For $R=2$ some character on $y$ makes the two terms agree. At even $k$ this peak is optimal by Parseval and the XOR translates of $q/\sqrt n$ are an orthonormal basis, by taking the Walsh transform of the autocorrelation.

**Test theorem.** For sufficiently large dyadic $n$, given $n\le J\le n^2$ fixed real test vectors $f$ with $\sum f^2\le n$ and $\|f\|_\infty\le C$ for $1\le C\le n^{1/256}$, the probability that (1) meets
$$
              |\langle f,q\rangle|\le\sqrt{2n\ln(4J)}
                     \qquad\text{on every test}                       \tag{2}
$$
is at least $1/2-o(1)$ uniformly in these tests. In particular for **any** supplied sign Hadamard and any $m\le n$ normalized inputs with peak at most $C/\sqrt n$, take $J=mn$ tests by multiplying each input by $\sqrt n$ and each raw row in turn. A single such mask meets sharp HS while retaining its stated Walsh peak. No structural promise on the supplied rows enters the proof. Evaluating these tests from raw entries can still be expensive.

For one flat input and even $k$, take as tests **all XOR translates of all supplied rows**. With probability at least $1/2-o(1)$ the resulting real sign basis stays flat through that table, with raw output bound $\sqrt{2\ln(4n^2)}$ on every unit column. This is a distributional result. The [deterministic access obstruction](../hs-cube/access.md#one-common-basis) to producing such a basis is a separate issue.

## A bound on elementary symmetric functions

Fix just one test. Use the Walsh coefficients $\widehat f(\xi)$ with expectation normalization. In the chosen coordinates let $b$ be a frequency on the first factor and put
$$
 a_{yb}=M^{-1}\sum_x f(x,y)(-1)^{b\cdot x}
       =\sum_{\xi:\xi_x=b}\widehat f(\xi)(-1)^{\xi_y\cdot y},
 \qquad p_b=\sum_{\xi:\xi_x=b}\widehat f(\xi)^2.
$$
Thus $\mathbb E_y a_{yb}^2=p_b$ and $\sum_b p_b\le1$. Let $e_j(y,b)$ be the elementary symmetric polynomial of degree $j$ in the individual **signed summands** of the last Fourier expansion. For every fixed $j\ge2$,
$$
        \mathbb E_{\rm split}\sum_{y,b} e_j(y,b)^2
             =O_j\big(C^{2j}N M^{-\lceil\log_2 j\rceil}\big).          \tag{3}
$$

Expand using two ordered $j$-tuples, each without repeats, dividing by $(j!)^2$. The sum over $b$ requires a common first frequency. Given this, summing on $y$ requires the XOR of all $2j$ frequencies to be zero and gives a factor $N$ when it is. If the affine dimension of the frequencies is $r$, their differences span a space of dimension $r$. Its chance of mapping entirely into the second frequency factor is
$$
              \prod_{l=0}^{r-1}\frac{N-2^l}{n-2^l}\le M^{-r}
$$
for large $n$. We have $r\ge\lceil\log_2 j\rceil$ from the distinct frequencies of the first tuple.

For each $r$ the **signed sum** of coefficient products on the specified tuples is $O_j(C^{2j})$. Indeed the conditions, including exact affine rank, are Boolean combinations of a bounded number of binary homogeneous linear equations among the frequency vectors. For rank, use the list of which linear combinations of the differences vanish. Expand the indicator as a fixed linear combination of indicators of systems of equations. For one such system impose each equation by averaging its sign character on a fresh uniform primal point. Then summing each frequency independently gives by inversion one value of $f$ at a sum of some of the primal points. The product is bounded by $C^{2j}$. This proves (3) without taking absolute values before summing. The expectation over the split has the **same factor on the whole rank class**.

## From two small coefficients to a cap

For a real list $z_i$ of squared norm at most one write $E_j=e_j(z)$. For fixed integer $s\ge1$, if both $E_{s+1},E_{s+2}$ tend to zero then
$$
                          \limsup |E_1|\le\sqrt s.                    \tag{4}
$$
This is uniform in the list lengths. Indeed the power sums of orders two and above have magnitude at most one. Newton's recursion $j E_j=\sum_{l=1}^j(-1)^{l-1}E_{j-l}\sum_i z_i^l$ shows that if $|E_1|$ tends to infinity then $E_j\sim E_1^j/j!$ for every fixed $j$. Thus $E_1$ is bounded and so are all fixed coefficients. Pass to a subsequence with every fixed coefficient convergent. Let $l\le s$ be the highest nonzero limiting coefficient up to $s$, counting $E_0=1$.

Differentiate $\prod_i(1+z_i w)$ exactly $l$ times and divide by its new constant. This real-rooted polynomial has linear and quadratic coefficients tending to zero, so the sum of squares of its reciprocal roots tends to zero. Newton's recursion on these roots' reciprocals gives convergence of every fixed positive-degree coefficient to zero. Thus the original polynomials have limiting coefficients of a polynomial of degree $l$. Convergence is locally uniform in the complex plane since
$$
       \big|\prod_i(1+z_i w)\big|\le
       \exp(\operatorname{Re}(E_1 w)+|w|^2/2)
$$
by $1+u\le e^u$ on squared factors. For example the coefficient tail on a disk is controlled by the Cauchy bound on twice that disk. The limit has only real roots, since a small disk around a nonreal root would then contain roots of the approximants by Rouché's theorem. Its reciprocal roots have squared sum $\lim(E_1^2-2E_2)\le1$. Cauchy–Schwarz proves (4), including the constant case.

Put $L=\ln n$, $u=L^{-6}$. For each $s\in\{2,4,8,16,32\}$ call the split good at $s$ if for $j=s+1,s+2$ all $|e_j(y,b)|\le L^{-300}$. Then (4) applied after dividing each list by $\sqrt{\max(p_b,u)}$ gives, for sufficiently large $n$,
$$
              a_{yb}^2\le(s+1/8)\max(p_b,u)\qquad\text{for all }y,b.    \tag{5}
$$
Indeed the scaled coefficients are at most $L^{-300+3j}=o(1)$. By (3), failure of goodness at $s=2^r$ has probability $O(C^{2(s+2)}L^{600} n^{-r/2})$, since $j>s$.

## Balancing the frequency assignments

Given a split good at $s$, associate the variance factor
$$
\begin{array}{c|ccccc}
 s&2&4&8&16&32\\ \hline
 v&1&6/5&9/5&3&6 .
\end{array}
$$
For $p_b\ge u$ the moment of order $2j$ of $a_{yb}$ under uniform $y$ is at most $(s+1/8)^{j-1}p_b^j$. This is at most $(2j-1)!!\,v^j p_b^j$ for every $j\ge1$, by direct comparison for $j=1,2,3$ and then using $(2j+1)v\ge s+1$ for $j\ge3$. In particular at $s=4$, $4+1/8<3(6/5)^2$. Thus for $|\theta|=O(\sqrt L)$,
$$
    \mathbb E_y\cosh(\theta a_{yb})\le
                 \exp\big((v+O(Lu))\theta^2p_b/2\big).               \tag{6}
$$
When $p_b<u$ use (5) in the Taylor series after the quadratic term. The remainder is $O(\theta^4 u p_b)$, giving the same formula.

Conditional on $\pi$ the exponential moment of $\langle f,q\rangle/\sqrt n$ at $z$ is the product of $\cosh(z a_{y,\pi(y)}/\sqrt R)$ over $y$. To average, use $R$ slots per frequency and assign the $N$ points $y$ by a uniform permutation. Write $\theta=z/\sqrt R$, and expand each factor as one plus its nonnegative excess over one. If the slots had independent uniform choices, the expected product would be at most $\exp((v+O(Lu))z^2/2)$ by (6). For any subset of $j$ excesses the actual expectation is at most the independent one times
$$
                  \frac{N^j}{N(N-1)\cdots(N-j+1)} .
$$
This conditions on distinctness. For $j\le L^2$ the ratio is $1+o(1)$ uniformly. For all $j$ it is at most $e^j$, since the first $j$ log factors have average at most the average over all $N$ and $N!\ge(N/e)^N$. The terms with $j>L^2$ thus cost at most $e^{-L^2}$ times the independent product expectation with all excesses multiplied by $e^2$. This last expectation is at most the original independent bound raised to $e^2$, by $1+e^2 a\le(1+a)^{e^2}$ for $a\ge0$. It is $\exp(O(L))$.

Take $\lambda=\sqrt{2\ln(4J)}$, $z=\lambda/v$. The conditional two-sided failure probability is at most
$$
                        (2+o(1))(4J)^{-1/v}.
$$
Use the first good $s$ for each test individually. At $s=2$ the sum over all tests is at most $1/2+o(1)$. At $s=2^r$ with $2\le r\le5$ the additional sum is at most
$$
             O\big(C^{s+4}L^{600} n^{-(r-1)/2} J^{1-1/v}\big)=o(1)
$$
by $J\le n^2$ and the displayed factors. Indeed $(s+4)/256-(r-1)/2+2(1-1/v)<0$ in these four cases. The case with none good costs $O(C^{68}J L^{600} n^{-5/2})=o(1)$. This proves (2). Independence between different tests would be an unjustified assumption and is unnecessary here.

## A worst-case saving on paired columns

Use $n$ pairs at width $2n$ as in [the motivating example](../hs-transcripts/pairs.md), one active entry in each pair. Write $B=\sqrt{2n\ln(8n)}$. Leave a fixed set $U$ of
$$
                    u=\lfloor B-N-n^{1/3}\rfloor
$$
orientations unknown. Any set of that size works, for example the final $u$ labels of the learned order. Read all other orientations $\omega$ and extend the observed sign word arbitrarily on $U$. We will take $z=\omega q$ on all active entries. Every actual remaining orientation is still allowed.

Use (2) with the $n$ rows of Walsh multiplied by this extended $\omega$ and $J=n$. This gives $\|W_n z\|_\infty\le B$ with probability at least $1/2-o(1)$. We also need the deleted part of $q$ to have small Walsh peak. Let $c_y$ count the omitted labels in each fiber under the random split. Then
$$
 \mathbb E\sum_y c_y^2=u+u(u-1)\frac{M-1}{n-1}=O(\sqrt n\ln n).
$$
This follows by considering the difference of two distinct omitted labels. Hence $\sum_y c_y^2\le n^{7/12}$ with probability tending to one by Markov. Conditional on such a split and any $\pi$, in each Walsh coefficient of $1_U q$ the independent signs $\epsilon_y$ have squared coefficient sum at most $\sum_y c_y^2$. The sign tail bound and a union bound give
$$
                   \|W_n(1_U q)\|_\infty\le n^{1/3}
$$
with probability tending to one. Both events therefore hold for some seed. For the odd half the worst raw peak before input normalization is at most
$$
              u+\|W_n(1_{U^c}q)\|_\infty\le u+N+n^{1/3}\le B .
$$
The certificate is uniform over all omitted orientations. The set and the observed answers are fixed before the random seed. This includes any transcript of the given size, without needing a special physical order.

On even $k$ the **maximum guaranteed saving** is therefore $B-\sqrt n+o(\sqrt n)$ by the [necessary bound](../hs-transcripts/pairs.md). The earlier sharp asymptotic example used favorable answers. Here every assignment on the read pairs works. On odd $k$ the bound uses $\sqrt{2n}$ in place of $\sqrt n$ and leaves a second-order gap. The leading saving is still asymptotically $B$. No improved constant at width 1,024 follows from the estimates.

For a deterministic probe result enumerate the finite seeds and check the two Walsh peaks. A random seed and exact Walsh verification instead give expected near-linear work in the exact-real model by independent retries at sufficiently large widths. Generate the binary coordinate change by drawing binary matrices until invertible (constant success probability by independent column exposure), and the balanced map by shuffling its repeated values. The preliminary pair labels are assumed public. Neither interpretation gives deterministic near-linear work on arbitrary raw tables.

## A small obstruction to omitting the split

At $n=16$, $M=N=4$, fix the split and take $f(x,y)=(-1)^{x\cdot y}$. Then $a_{yb}=1_{b=y}$. The identity permutation gives conditional normalized variance four, while any derangement gives zero. Even though the average is one, a bound uniform in the permutation would be false. In the proof the split controls which large coefficients can occur and the permutation estimate averages the remaining coincidences.

For all sufficiently large even $k$ and any **fixed** split with $M=N=\sqrt n$, some $n$ sign tests defeat every candidate (1) at the threshold (2). Sample the $n$ tests independently from (1) in that same split. Against any fixed candidate, put $h=\lfloor\sqrt{2\ln(4n)}\rfloor+1$. If a test's permutation agrees at exactly $h$ positions and those signs agree, the normalized inner product is $h$. This event has probability at least $1/(3\cdot2^h h!)=n^{-o(1)}$ since the derangement fraction on the remaining positions is at least $1/3$ for at least two positions by the alternating series. The probability any candidate survives is at most
$$
                  M!\,2^M\exp\big(-n/(3\cdot2^h h!)\big)=o(1).
$$
These are arbitrary tests. They need not form an orthogonal table.
