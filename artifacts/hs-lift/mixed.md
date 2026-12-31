# Mixing large entries with a diffuse remainder

The [test theorem](bent.md) can dispense with its bound on the largest entry. A random split disperses concentrated input entries among rows of an array and concentrated Fourier coefficients among its columns. We assign the permutation only after the split.

Use $n=2^k$, $M,N,R,q$ as in (1) there and $n\le J\le n^2$. For **arbitrary** fixed real tests $f$ of norm at most one,
$$
       \Pr\big[\max_f|\langle f,q\rangle|>\lambda\big]=o(1),
       \qquad\lambda=\sqrt{2\ln(4J)}
$$
uniformly over lists of $J$ tests. In particular for $n=4^\ell$ the same mask meets any **one** fixed quadratic score at most its trace with constant joint probability by [the fourth moment argument](score.md). This works on arbitrary real banks with $m\le n$ and every supplied sign Hadamard by testing each normalized input times each raw row. The law has only $\exp(O(\sqrt n\log n))$ possible masks and all have the stated Walsh peak. This is a distributional theorem. We have no fast deterministic way to choose such a seed from scalar observations.

## Two exceptional ranks

Consider one test. Split it on disjoint supports as $f=g+h+w$ according to absolute size
$$
 g:\ [0,n^{-1/2+1/256}],\qquad
 h:\ (n^{-\alpha},1],\qquad
 w:\ (n^{-1/2+1/256},n^{-\alpha}],\qquad \alpha=1/1024.
$$
Use the array $C_{yb}=\sum_x f(x,y)(-1)^{b\cdot x}$ and denote its three summands by $G,H,D$. Repeat each frequency column $R$ times so assignment is a uniform permutation on $N$ slots. Thus $\langle f,q\rangle$ is a signed sum along a uniform matching. The sum of squares over the whole array divided by $N$ is $\|f\|^2$ by Parseval.

**Middle sizes.** Except with probability $o(n^{-2})$, $|D_{yb}|\le n^{-\alpha/3}$ everywhere. Indeed split the middle entries into $O(\ln n)$ levels with size in $(a/2,a]$, $a\le n^{-\alpha}$ and $a\ge n^{-1/2+1/256}$. At most $4/a^2$ labels belong to a level. Put $P=n^{-\alpha/2}/a$. If a fiber over $y$ has at least $P$ such labels it has at least $(P/2)^{j+1}$ ordered affinely independent tuples of length $j+1$ for fixed $j=2048$ and sufficiently large $n$, by successive choices excluding the current affine span. A fixed such tuple projects to one point with probability at most $N^{-j}$ by the random kernel count in (3) of the test theorem, exchanging the dimensions. Hence the failure probability per level is at most
$$
 (8n^{\alpha/2}/a)\big(8n^{\alpha/2}/(a N)\big)^j=o(n^{-3}).
$$
Sum the $\ell_1$ bounds of the levels in each fiber.

**Large entries.** Let $t$ be the dimension spanned by differences of pairs of labels in the support of $h$ projecting to the same $y$. The probability $t\ge j$ is at most $(n^{4\alpha}/N)^j$ by a union bound on $j$ independent differences. Discard $t\ge5$ at cost $o(n^{-2})$. Put $u_y=\sum_x h(x,y)^2$. A uniform column in row $y$ has $\mathbb E_b H_{yb}^2=u_y$ and $H_{yb}^2\le 2^t u_y$, since the contributing labels lie in a translate of this span.

**Diffuse entries.** Apply (3)–(6) of the test theorem to $\sqrt n\,g$. Use its first good $s=2,4,8,16,32$ and put $v_b=\mathbb E_y G_{yb}^2=p_b/R$. Indeed $a=\sqrt R\,G$ in that notation. Thus $\sum_b v_b=\|g\|^2$ counting repeated slots. Writing $L=\ln n$ we may strengthen its floor $L^{-6}$ to $L^{-24}$ by using goodness cutoff $L^{-1000}$ instead of $L^{-300}$, since $-1000+12j<0$ through $j=34$. All exceptional bounds there hold with $L^{2000}$ replacing $L^{600}$. In particular
$$
              G_{yb}^2\le (s+1/8)\max(v_b,L^{-24}/R).
$$
Failure to find any good $s$ costs $o(n^{-2})$.

## One budget for both sides

Use the larger of $s$ and $2^t$, and let $V$ be the corresponding variance factor from the table in [the test theorem](bent.md#balancing-the-frequency-assignments). For $z=\lambda/V$ either array on its own gives
$$
 \mathbb E_b\cosh(zH_{yb})\le e^{Vz^2u_y/2},\qquad
 \mathbb E_y\cosh(zG_{yb})\le e^{Vz^2v_b/2}\quad\text{if }v_b\ge L^{-24}.
$$
This uses the same comparison of even moments, including when $t=0$.

Call rows with $u_y\ge L^{-4}$ and slots with $v_b\ge L^{-4}$ large. Partition the array as follows.

* In a large row take the cells with $v_b<L^{-20}$ as a row group.
* In a large slot take the cells with $u_y<L^{-20}$ as a column group.
* Of the remaining cells call those with both $u_y,v_b\ge L^{-20}$ exceptional.
* All other cells have $u_y,v_b<L^{-4}$ and $|C_{yb}|=O(L^{-2})$.

In each row group $C=H+O(L^{-10})$, in each column group $C=G+O(L^{-10})$. There are $O(L^4)$ such groups. The exceptional cells number $O(L^{40})$, all with $|C|=O(1)$.

Write $a_{yb}=\cosh(zC_{yb})-1\ge0$, reusing the letter for the excess. Compare the matching moment to the independent product
$$
 P(z)=\prod_{\mathcal G}\left(1+\frac1N\sum_{(y,b)\in\mathcal G}a_{yb}\right),
$$
where each remaining cell outside the row and column groups is a singleton group. Indeed a matching uses at most one edge per group. In the expansion by excesses, each compatible selection of $j$ edges has probability $1/(N)_j$ with falling factorial notation. In the product it has coefficient $N^{-j}$ and even incompatible choices contribute nonnegatively. The [permutation comparison](bent.md#balancing-the-frequency-assignments) therefore gives an upper bound $(1+o(1))P(z)+e^{-L^2}P(z)^{e^2}$ on the moment. The same estimate applies with one specified edge forced and its factor omitted, using the remaining subarray with $N-1$ as denominator. Its independent product is at most $P(z)^{N/(N-1)}$ by Bernoulli's inequality.

A row group contributes at most $Vz^2u_y/2+O(z L^{-10})$ to $\log P$ by extending the average to the whole row for $H$ and using $|\log\cosh x-\log\cosh y|\le |x-y|$. The corresponding column estimate uses $v_b$. Also the squared entries on these groups, summed and divided by $N$, total **at least**
$$
             \sum_{\text{large rows}}u_y+\sum_{\text{large slots}}v_b
                -O(L^4(L^{-10}+L^{20}/N)).
$$
Indeed each group excludes at most $L^{20}$ cells of its row or column, and $H,G$ are uniformly bounded. The exceptional cells cost $O(L^{40}e^{O(z)}/N)=o(1)$ in $\log P$. On the small cells, Taylor expansion gives $a_{yb}\le (1+O(L^{-3}))z^2 C_{yb}^2/2$. Using the **total** squared mass at most one now gives
$$
                         \log P(z)\le Vz^2/2+o(1).
$$
In particular we did not count the variance of a cross term twice.

Chernoff costs $O(J^{-1/V})$ conditional on this split. Beyond the base level $V=1$ the sum over $J$ tests is $o(1)$. Indeed for each level $2^r$ with $2\le r\le5$ the diffuse exception is paid as in the test theorem. For $2\le r\le4$ the extra large-entry cost is $O(n^{-r(1/2-4\alpha)}J^{1-1/V})=o(1)$. This uses a union bound on the two ranks and never assumes that they are independent.

## At the base level

Take $z=\lambda$. On this level $H^2\le2u_y$ and $G^2\le(17/8)v_b$ on large slots. A matched exceptional cell can be discarded **on the tail event** at cost $o(1/J)$. For each such edge use Chernoff with its factor bounded by $e^{O(\lambda)}$, its probability $1/N$, and the forced-edge comparison above on the rest, then sum.

Call rows or slots of mass at least $1/(4\lambda^2)$ hot. If their total mass is at least $1/8$, the strict fourth moment saving from [the score proof](score.md#losing-vanishing-probability-on-linear-tests) applies on each hot group to $H$ or $G$. It saves $\Omega(\lambda^2)$ in $\log P$ and gives $o(1/J)$ failure. Otherwise on a matching with no exceptional cells the hot groups contribute at most $17/64+o(1)$ to the conditional variance. All other matched entries have magnitude at most $1/\lambda$. Apply the same [tilted sign bound](score.md#losing-vanishing-probability-on-linear-tests), using the comparison for $P(\lambda)$ to average over matchings. This gives $o(1/J)$ uniformly and proves the result.

For a small illustration, a point mass has $u_y=1$ in one row and zero elsewhere. A normalized flat character has $v_b=1/R$ in each of $R$ repeated slots of one frequency and zeros elsewhere. In a test containing both kinds of concentration it matters that a single matched edge can occupy both a heavy row and a heavy slot. This is the exceptional cell calculation above.
