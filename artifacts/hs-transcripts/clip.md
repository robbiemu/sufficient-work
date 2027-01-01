# Correcting the total overshoot

[HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) asks for one mask with every output below $\lambda=\sqrt{2\ln(4md)}$. This note gives a different sufficient condition. One can start from signs with **total excess** much larger than a constant, identify and undo the few large errors by products, then round the correction. There are two ways to round. The first uses a loose signing algorithm in charged time. The second needs only products and a bound on the number of possible systems of tests in the probe model.

Use unit bank vectors $u_i$ (omit zeros from the tests), $m\le d$, and a supplied raw sign Hadamard $A$. Let
$$
 T_{(i,p),j}=A_{pj}u_{ij},\qquad N=md,\qquad
 h=1/(100\lambda),\qquad b=\lambda-4h .
$$
There are at most $N$ tests. A product by $T$ or $T^\top$ to any fixed inverse-polynomial precision in max norm uses $O(m)$ forward or transpose products by $A$ on polynomially bounded integers, for polynomially bounded arguments. Round each input to the raw products on a sufficiently fine inverse-polynomial grid and use the triangle inequality. For the transpose sum the $m$ outputs after multiplying by $u_i$. All operations besides products cost $\widetilde O(md)$ per application in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement).

Assume access to a correction matrix $S$ with
$$
       \|S\|_{\max}\le \nu,\qquad \|TS-I\|_{\max}\le\mu,             \tag{1}
$$
where max is entrywise, and similarly cheap approximate products by $S$. These can be promises. Two examples are useful.

* On one nonvanishing input take $S=\operatorname{diag}(1/u)A^\top/d$. Then $\mu=0$ and $\nu=1/(d\min_j|u_j|)$.
* Take $S=T^\top$. Now $\nu=\max_{ij}|u_{ij}|$ and $\mu$ is the largest absolute correlation of distinct tests. For flat inputs each individual basis is orthonormal. For a pair of different flat inputs the cross correlations are signed row-pair sums divided by $d$. A known bound suffices. There is no claim that checking every correlation is cheap.

## From a large error to small changes in the mask

Suppose $s$ is a sign vector with
$$
            \sum_a (|(Ts)_a|-b)_+\le R,\qquad R\ge1.
$$
Assume $\mu R\le h/10$ and $\delta=4\nu R\le1/8$. Increase $\nu$ to at least $1/d$ if needed. Compute $z$ approximating $Ts$, put $e=z-\operatorname{clip}_{[-b,b]} z$, and compute $c$ approximating $Se$. With errors at most $h/(100Nd)$ per coordinate,
$$
 \|e\|_1\le 2R,\qquad \|c\|_\infty\le\delta,\qquad
 \|T(s-c)\|_\infty\le b+h .
$$
Indeed the residual besides the clipped vector consists of $Ts-z$, $(I-TS)e$ and $T(Se-c)$, with $\|T\|_{\infty\to\infty}\le\sqrt d$. Thus
$$
        w=(s-c)/(1+\delta)\in[-1,1]^d,\qquad
        \|w-s\|_\infty\le 2\delta,\qquad
        \|Tw\|_\infty\le\lambda-3h.                                 \tag{2}
$$
All these statements hold on every completion giving the same product replies and satisfying the premises. A known bound on the overshoot can also be implemented with rounded tests, allowing extra room in $R$.

## Fast rounding from a loose selector

On every requested set $J$ suppose we can find signs on $J$ with
$$
       |(A(u_{i,J}\odot s_J))_p|\le B\|u_{i,J}\|_2
$$
for every test, using zero padding. Different requests may use new observations. A list with one good option and inexpensive products also works, increasing $B\ge1$ by a constant factor. Put $\gamma_j=\max_i u_{ij}^2$ and $G=\sum_j\gamma_j$. For any $w$ with (2), one can round to signs $s'$ with
$$
             \|T(s'-w)\|_\infty\le h+5B\sqrt{G\delta}.             \tag{3}
$$
Consequently $5B\sqrt{G\delta}\le h$ suffices to attain sharp HS with $O(\log d)$ selector calls. With $\widetilde O(md)$ costs per selector and correction, the same total work bound applies, plus the cost of obtaining $s$. This reduction uses **no enumeration**.

To prove (3), write $w_j=s_j(1-2p_j)$, $0\le p_j\le\delta$. Round $p$ down to a dyadic grid of mesh at most $h/(2\sqrt d)$, at cost at most $h$ in the peak. At place $a=2^{-k}$, starting with the finest and ending at $1/2$, select $J$ where $p_j/a$ is odd. Move by $a$ in either direction at these positions. In the signed coordinates these changes can use the loose signs with a factor $2a$ and either global orientation. Choose the orientation for which $\sum_j\gamma_j p_j$ does not increase. All probabilities stay in the unit interval. On $J$, $p_j\ge a$, so $\|u_{i,J}\|^2\le G\delta/a$. The total peak cost after the grid step is at most
$$
        2B\sqrt{G\delta}\sum_{k\ge1}2^{-k/2}<5B\sqrt{G\delta}.
$$

For instance for one flat input $\nu=1/\sqrt d$, $\mu=0$, $G=1$. Even $R=\sqrt d/(10^8 B^2\lambda^2)$ works for large $d$ and polylogarithmic $B$. A single error of this order would defeat any direct use of a small additive allowance in the peak. The cost of producing a suitable initial mask is a separate issue.

There is also a bound independent of $G$ if the selector handles twice as many inputs. Read one raw row $r_0$. At each step include $(r_0\odot s\odot u_i^2)_J$ as additional inputs. Write $M=\max_i\sum_j u_{ij}^2 p_j$ and $U=\max_{ij}|u_{ij}|$. The additional test at row $r_0$ gives, for either orientation,
$$
 M_{\rm new}\le M+aB U\sqrt{M/a},\qquad
 \sqrt{M_{\rm new}}\le\sqrt M+B U\sqrt a/2.
$$
At the start $M\le\delta$, so throughout $\sqrt M\le\sqrt\delta+2BU$. Thus (3) also holds with $\sqrt{G\delta}$ replaced by $\sqrt\delta+2BU$ under this stronger oracle. This proof works for a general fractional starting point if the initial second-moment budget $M$ is small enough, with no correction matrix required.

## A product-only consequence for a small family

Here the cost counts only deterministic scalar probes, with unlimited computation between them. Let the remaining known finite promise have at most $e^E$ different test systems up to signed permutations of the **tests**. No constraint on their distribution is imposed. Suppose (1) holds on all of them and $\|T\|_{2\to2}\le M$, $M\ge1$. Put
$$
 L=\lceil\ln(16d^2)\rceil,\quad a=h/(10L),\quad
 R_0=100M^2(E+1)/h,\qquad U=\max_{ij}|u_{ij}|.
$$
The following conditions suffice at large widths:
$$
 \mu R_0\le a/100,\qquad
 (U+\nu M^2) R_0 L\le 10^{-6}a^2 .                                 \tag{4}
$$
Use $\nu\ge 1/d$. Assuming access to the precision products above, $O(\log d)$ rounds of products suffice for a mask at the HS peak. This is an upper bound on **additional** probes after reaching the promise. In particular for one input with all magnitudes between $1/(K\sqrt d)$ and $K/\sqrt d$ for polylogarithmic $K$, take $\mu=0$, $\nu=K/\sqrt d$, $M=K$. The result allows $E=\sqrt d/\log^C(2d)$ for sufficiently large fixed $C$ depending on the growth of $K$.

First find by enumeration one sign vector with total overshoot at $b$ at most $R_0$ **simultaneously**. To see existence let $x$ be fair signs, $f(x)$ the Euclidean distance from $Tx$ to the box of radius $b-h$. Then
$$
 \mathbb Ef^2\le 4N\int_0^\infty t e^{-(b-h+t)^2/2}\,dt\le 4
$$
at large widths by the usual sign tail. The function is a maximum of affine forms with coefficient norm at most $M$, by the supporting hyperplanes of Euclidean distance.

Thus the [two-point entropy estimate](single-defect.md#public-row-signs-preserve-support) gives $\Pr[f>2+4M\sqrt{E+1}]\le e^{-2(E+1)}$. Sum over the promise. Each scalar overshoot beyond $b$ costs at most its squared overshoot beyond $b-h$ divided by $h$, giving the required $R_0$.

At round $j$ maintain signs with overshoot at most $R_j=R_0/2^j$ beyond $b_j=b+ja$. Stop as soon as $R_j\le h$. This needs at most $10L$ rounds by (4), and $b_j+h<\lambda$. In an active round abbreviate $R_j$ to $r$. Use the correction of (2) at this threshold and budget, with $\delta=4\nu r$, using accuracy $d^{-10}$. Equations (4) and $r>h$ ensure
$$
           \|Tw\|_\infty\le b_j+a/4,\qquad
           \|w-s\|_\infty\le 2\delta .
$$
Although $w$ is obtained from observations, these bounds hold for every surviving table.

Consider independent signs $x$ with means $w$. If the overshoot of $Tx$ beyond $b_j+a$ exceeds $r/2$, there is a set of $1\le k\le\lceil r/a\rceil$ tests with orientations $\sigma_i$ such that
$$
             \sum_{i=1}^k \sigma_i T_i(x-w)\ge ka/2+r/4 .            \tag{5}
$$
Take all exceeding tests with their observed orientations if there are at most that many, and otherwise take $\lceil r/a\rceil$ of them. The latter case uses $ka\ge r$.

For a fixed oriented set, the independent centered summands by coordinate have absolute bound $2kU$ and total variance at most $4\delta M^2 k=16\nu r M^2k$. Indeed $1-w_j^2\le 4\delta$ and the squared norm of an oriented sum of $k$ tests is at most $M^2 k$. Bernstein's inequality bounds the probability of (5) by
$$
               \exp[-a/(128(U+\nu M^2))].
$$
Use $(ka/2+r/4)^2\ge kar/2$ in the variance term and $ka/2+r/4\ge ka/2$ in the range term. There are at most $\exp(E+4L R_0/a)$ oriented choices over the whole promise, using $r/a>1$. This is affordable by (4). Hence some outcome satisfies the next overshoot budget simultaneously. Find it by enumeration. No product is needed on each enumerated alternative. Repeating proves the claim. The final mask passes on every consistent table.

**Scope.** The correction uses the physical products on the realized transcript. The enumeration proof counts systems of tests, and does not bound the work of searching over them. Small entropy alone is insufficient for the proof unless the correction is also available. On a bank with a vanishing coordinate the single-input inverse formula fails, and repeated or highly correlated tests can defeat the stated Gram estimate. Identical tests up to sign can first be removed if known. We have no general bound giving (4) at cheap leaves of the unrestricted problem.
