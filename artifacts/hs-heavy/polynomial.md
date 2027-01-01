# Linear combinations of all the iterates can still fail

The [clipping example](repair.md) has one small positive eigenvalue on the seed and an adaptive line search removes it. Would keeping every iterate, optimizing all coefficients after seeing all products, and using many disjoint seeds remove that problem? Here the number of required powers can grow as $n^{1/8}$, even for legal sharp starting words on Walsh. [Using the individual entries of the very first responses](classes.md) avoids the obstruction.

## Scope

Write $n=r^2=16^k$. Use $U,V,G$ as in the [localization example](local.md), and put
$$
             K=G^\top G/2,\qquad \mu=1/r .
$$
For all sufficiently large $n$ and each power of two $t\le r^{1/4}$ there are disjoint $R,T$ of size $r$, a balanced $D$, and $t$ sign words $s_j$ on disjoint parts of size $n/t$ partitioning the columns, zero outside, with these properties.

1. Each word has **both** raw peaks, through $F$ and $FD$, at most an absolute constant times $\sqrt{n/t}$. Thus they even satisfy a sharp single normalized indicator request on the [two-table lift](steer.md#a-sharp-half-indicator-already-gives-the-pair) for all sufficiently large orders. Their individual $K$-energy is exactly four times the mean on the support.
2. For $d=\lfloor r^{1/4}/128\rfloor$, every nonzero vector
   $$
                    v=\sum_{j=1}^t p_j(K)s_j,\qquad \deg p_j\le d,           \tag{1}
   $$
   obeys $v^\top K v>2\mu\|v\|^2$. In particular this entire span fails even before a box or length condition. It includes every adaptive choice of real coefficients, including arbitrary separate line searches and products of polynomial filters of combined degree at most $d$ on each word. The example fixes the starting words. It does not constrain a new input chosen using the entries of a response, applying a nonlinear function coordinatewise, or using different products altogether.

## Integer interpolation nodes

Use $X,Y$ and $\chi_q$ as before, identifying each with binary labels $0,\ldots,r-1$ and taking $q$ to test the least significant bit. Set $a=2\sqrt r$, $m_i=a(1+1024 i^2)$ for $0\le i\le d$, and $\lambda_i=m_i/r$. These are distinct, $m_i$ is even and $a\le m_i\le r/2$ for large $r$.

On each of the $t$ consecutive equal parts of $X$, of length $M=r/t$, assign to each $1\le i\le d$ a consecutive run of $\lceil M/(32 i^{5/2})\rceil$ labels. Assign all remaining labels in one run to 0. Write $\pi_i$ for the proportions within a part. Then
$$
          \pi_0\ge 9/10,\qquad
          \sum_i\sqrt{\pi_i}=O(1).
$$
Indeed $\sum_{i\ge1}i^{-5/2}\le1+2/3$, $d/M=o(1)$, $\sum_{i\ge1}i^{-5/4}\le5$ and $d/\sqrt M=o(1)$.

For Lagrange interpolation at zero on these nodes let $l_i=\prod_{j\ne i}\lambda_j/(\lambda_j-\lambda_i)$. Then
$$
     l_0\le e^{2/1024},\qquad
      |l_i|/l_0=
        \frac{2}{1+1024i^2}
           \frac{(d!)^2}{(d-i)!(d+i)!}
             \le\frac{2}{1024 i^2}\quad (i>0).
$$
The first follows from $\sum_{i\ge1}i^{-2}\le2$. For the second, cancel common numerators and factor each difference $j^2-i^2$ as $(j-i)(j+i)$. Thus
$$
   \sum_i l_i^2/\pi_i
       \le e^{4/1024}\left(10/9+
          \frac{128}{1024^2}\sum_{i\ge1} i^{-3/2}\right)< 3/2.
$$
By Cauchy–Schwarz every polynomial of degree at most $d$ satisfies
$$
             p(0)^2\le(3/2)\sum_i\pi_i p(\lambda_i)^2.                    \tag{2}
$$

## Words, signs and the quotient

Use $F$ raw Walsh on $X\times Y$, $R=X\times\{0\}$, $T=X\times\{q\}$. At $x$ of index $i=i(x)$ set
$$
       A_x=[0,m_i),\qquad D(x,y)=\chi_q(y)(-1)^{1_{A_x}(y)}.
$$
The diagonal is balanced by the parity of $m_i$. On each $x$-fiber, $K$ is the direct sum of two all-ones squares divided by $r$, on $A_x$ and its complement. This follows from orthogonality in $x$, or (1) of [the previous example](local.md) with $A$ varying by fiber.

Take a sign $b_i$ on $Y$ with subtotal $a$ on $[0,m_i)$ and subtotal zero on $[m_i,r)$. Below we choose it with controlled peaks. On each part $j$ set $s_j(x,y)=c(x)b_{i(x)}(y)$ for signs $c(x)$, zero off the part. On one fiber the starting word has squared length $r$. Its constant component on $A_x$ has squared length $a^2/m_i$ and eigenvalue $\lambda_i$. The remainder lies in the kernel. Thus the original energy is $a^2/r=4$ there.

Write $\mathbb E_i$ for averaging in the proportions $\pi_i$. The filtered vector on a part using $p=p_j$ has energy $4M\mathbb E_i p(\lambda_i)^2$, while $\mu$ times its squared length is
$$
      M \mathbb E_i\left[(1-4/m_i)p(0)^2+(4/m_i)p(\lambda_i)^2\right]
           \le M(3/2+4/a)\mathbb E_i p(\lambda_i)^2
$$
by (2). Since $3/2+4/a<2$ eventually, the claimed gap follows by summing over disjoint parts. Conversely the polynomial $\prod_{i=0}^d(1-x/\lambda_i)$ kills the energy on every part with degree $d+1$, retaining a squared length fraction at least $1-4/a$. Thus this family has a precise transition for the linear space in (1).

## Ensuring the peaks

Here is a simultaneous construction with no randomness. On $2k$ bits pair consecutive bits from the low end and use the sign $(-1)^{\sum_{i=0}^{k-1} x_{2i}x_{2i+1}}$. Its Walsh sum restricted to any aligned interval of length $2^j$ is bounded by $\sqrt{2\cdot2^j}$, by summing over each of the $\lfloor j/2\rfloor$ free pairs and at most one other bit. On any consecutive interval of length $b$ this gives $O(\sqrt b)$, uniformly over the Walsh frequencies. Decompose the interval into maximal aligned dyadic intervals. At most two of a size can occur and the bounds form a geometric sum.

Use this sign as $c$ on $X$. On $Y$ start $b_i$ with the same construction and edit it to the two requested subtotals. Both lengths are even and the target on the first is feasible. At most $O(\sqrt r)$ signs need changing by the interval estimate and $a=2\sqrt r$. Restricted to either of the two intervals, every Walsh coefficient is still $O(\sqrt r)$. Thus $b_i$ has peak $O(\sqrt r)$, also after multiplying by $D$ within that run. Each run of $M\pi_i$ consecutive $x$ labels contributes a product of two sums to a Walsh coefficient of a part, of magnitude at most $O(\sqrt{M\pi_i}\sqrt r)$. Summing proves the stated peaks by the bound on $\sum_i\sqrt{\pi_i}$.

The obstruction costs no query lower bound against general selection. It concerns only the possible outputs in (1) for these returned words. In particular the partition, the signs, or even one intermediate vector can be changed by nonlinear postprocessing.
