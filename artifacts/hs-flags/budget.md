# A limit on correcting arbitrary sparse coefficient errors

The [positive reduction](lift.md#the-sparse-correction-lemma) absorbs large errors by changing the region that shrinks around an affine slice. Could a better linear image of a box give the same proof with an inverse-log fraction of corruptions, or even a small constant fraction? There is an obstruction already in the correction step. It allows dense maps, nonuniform repetition and unbounded computation. It does **not** bound all possible flag reductions.

## The geometric requirement

Let $P$ have $n$ rows and $m$ columns, let $\mathcal B=P[-1,1]^m$, and assume
$$
             [-1,1]^n\subseteq\mathcal B\subseteq[-G,G]^n.
$$
Give column $j$ positive cost $w_j$, with sum $M$. For $0<E\le M$ require
$$
 \|e\|_\infty\le1,\quad\sum_{j:e_j\ne0}w_j\le E
               \quad\Longrightarrow\quad Pe\in\gamma\mathcal B      \tag{1}
$$
for $0<\gamma<1$. For example, if a coefficient grid has $w_j$ flags including all its copies, losing all of them can cost this much. An argument absorbing all such errors of height $A$ within a new radius $r$ requires (1) with $\gamma=r/A$. The height in the [changing-slice proof](lift.md#a-changing-witness-at-a-shrinking-radius) is $2T$ and one can take $r=1/2$. There, $P=\Psi$ and the number of repetitions alone already upper-bounds the number of wholly erased coordinates at each level by the allowance for (1) of that proof.

For any integer $b\ge2$ let
$$
     \theta=\gamma+\sqrt{2M\gamma/(bE)},\qquad
     h=\max\left(0,\left\lfloor
                  \log_b\frac{n}{1+\lfloor 2M/E\rfloor}
                           \right\rfloor\right).
$$
Then
$$
                             G\ \ge\ \theta^{-h}.                    \tag{2}
$$

In particular if $G=\operatorname{polylog}(n)$ and $\gamma\le (\log n)^{-a}$ for a constant $a>0$, then $E/M\le n^{-\epsilon'}$ for some $\epsilon'>0$ depending only on the exponents. To see this, weaken the requirement to $\gamma=(\log n)^{-a}$ and take $b=\lceil 2M/(\gamma E)\rceil$. Now $\theta\le2\gamma$, so $h$ is bounded. From the definition of $h$,
$n<(1+\lfloor 2M/E\rfloor)b^{h+1}$, forcing $M/E$ to grow at least as a fixed power. This matches the **type** of error budget in the positive reduction, which handles every fixed power saving and has $T$ growing as a log power. The proof does not optimize the exponents.

Even for $\gamma$ a fixed constant below one, an inverse-polylogarithmic **fraction** is impossible at polylogarithmic $G$. Choose $b\ge 8M\gamma/(E(1-\gamma)^2)$, rounding up to at least two. At $M/E=\operatorname{polylog}(n)$ this gives $\theta\le (1+\gamma)/2$ and $h=\Omega(\log n/\log\log n)$. The required $G$ is then superpolylogarithmic.

## Why each group of tests loses a factor

Write $F(y)=\|P^\top y\|_1$. The support functions of the boxes and (1) give
$$
 \|y\|_1\le F(y)\le G\|y\|_1,\qquad
 \sum_{j\in I}|(P^\top y)_j|\le\gamma F(y)
                     \quad\text{if }\sum_{j\in I}w_j\le E .         \tag{3}
$$
At most $\lfloor 2M/E\rfloor$ columns have cost above $E/2$. Starting with disjoint groups of $1+\lfloor2M/E\rfloor$ row indices, take one vector of unit $\ell_1$ norm supported in each group annihilating all these columns. Existence follows by dimension. For $h>0$ there are at least $b^h$ such vectors, with $F\le G$. The $h=0$ assertion is immediate.

For one such vector $y$, order the remaining columns by decreasing $|(P^\top y)_j|/w_j$. Split $P^\top y$ into a head on the longest prefix of cost at most $E$ and the remaining tail $t$. The head has absolute sum at most $\gamma F(y)$. If the tail is nonempty the prefix costs more than $E/2$, so
$$
        \sum_j t_j^2/w_j\le (2\gamma F(y)/E)\sum_j |t_j|
                             \le 2\gamma F(y)^2/E .
$$

Group $b$ disjoint vectors $y_i$ with $F(y_i)\le L$. Their average with any signs has unit $\ell_1$ norm and still annihilates the expensive columns. Under independent fair signs the expected contribution of the heads is at most $\gamma L$. For the tails it is at most
$$
   \frac1b\sum_j\sqrt{\sum_i t_{ij}^2}
      \le \frac{\sqrt M}b\sqrt{\sum_{i,j} t_{ij}^2/w_j}
      \le L\sqrt{2M\gamma/(bE)} .
$$
Some signed average thus has $F\le\theta L$. Groups after replacement still have disjoint supports. Iterate $h$ times to get one vector of unit $\ell_1$ norm with $1\le F\le\theta^hG$, proving (2).

## Where this matters

For $P$ the identity with $w_j=1$, even $E=1$ forces $\gamma\ge1$ by testing a coordinate. Repeating each column $l$ times with weight $1/l$ in the map and unit corruption cost per copy allows $\gamma=E/l$ when $E<l$, but then $M=nl$. The hierarchical construction breaks this particular repetition cost by admitting larger $G$.

The lower bound tests **arbitrary sparse perturbations**. An actual corrupt transcript can have less freedom. For example exact linear ties, another observation depending jointly on several coefficients, or restrictions imposed by the affine slice itself might allow a decoder to rule out some perturbations. The estimate also permits a slow contraction with $\gamma$ tending to one. The conclusion is about a uniform proof by (1), without any assumption that the selector has to use that proof.
