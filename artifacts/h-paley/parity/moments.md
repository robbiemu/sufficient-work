# One ratio in one list suffices

Use the [signed collision count](ratio-levels.md#the-collision-being-counted) with $k=7,8$ and put $h=k-4$. For $p>3$ prime, $p\equiv3\bmod4$, write $A_t$ for the [positive triple list](classes.md#the-exact-level-sizes). Define
$$
 d_t(r)=|\{x\in A_t:rx\in A_t\}|,\qquad
 Q_h=\max_t\sum_{\substack{r\in\mathbb F_p^\times\\ r\ne1}}d_t(r)^h.
$$
Assume $k\le p$ and full histogram identification of **every** ordered panel of $k$ distinct finite rows up to common square-affine change, including those arising from incorrect prefixes. Then the marked prime decoder takes
$$
                   \widetilde O(p+Q_h)
$$
indexed exact-real work. It is enough to maximize over levels coming from observed four-mark moments, including their negatives. In particular the **third** moment suffices at seven rows, the **fourth** at eight. The diagonal $r=1$ is excluded. This is an upper bound on the search using the [existing packed procedure](ratio-levels.md#decoder-consequence), without paying for matching or simultaneous construction of these lists. The target $Q_h=\widetilde O(p)$ is open.

Here is a stronger version. As in [the assignment argument](ratio-levels.md) we may first give some pairs to any of their three ratios with capacity $D\ge1$ at each vertex of each list. Use oriented pairs $(x,y)$ with $y-x$ square. Define $Q_j'$ by the same maximum of $j$-th power sums, counting only **unassigned oriented pairs** with $y/x=r$. Different levels may have different assignments. For $s=4,5$ as needed, the resulting signed child-pair counts obey
$$
 B_s\ \ll\ (p+L^2)D^{s-1}+
                  \sum_{m=4}^{s+1}D^{s+1-m}Q_{m-2}' ,               \tag{1}
$$
where the implied constant is absolute and $L$ bounds first lists. Thus $D$ polylogarithmic and $Q_h'=\widetilde O(p)$ suffice. With $D=1$ and nothing assigned, (1) proves the first assertion by $L=\widetilde O(\sqrt p)$ and monotonicity in the exponent for integer degrees. The previous bounds in terms of the **number** left over may still be used at any seed size where they are better.

## The two outer ratios are interchangeable

Write $(\lambda,\mu,\nu)=(y/x,(y-1)/(x-1),\mu/\lambda)$. The involution $f(x)=x/(x-1)$ takes $A_t$ to $A_{-t}$. Both positive signs are preserved. In the cubic character sum for $f(x)$ put $R=(X-x)/(1-x)$. The new product is $X(X-1)(X-x)/(1-x)^3$, so the sign reverses. Applying $f$ and interchanging the two children gives an oriented pair
$$
               (f(y),f(x)),\qquad(\lambda',\mu',\nu')=(\nu,\mu,\lambda).
$$
Indeed $f(x)-f(y)=(y-x)/((x-1)(y-1))$. Take the union of the assignment with the one transported from the negative level and keep only one owner where both exist. The capacity is at most $2D$, even at zero. The unassigned degrees at **either** outer projection now have $j$-th power sum at most the original $Q_j'$. This constant factor in capacity is absorbed in (1). The middle projection is allowed for ownership but never needs a moment bound.

## The entropy argument

Fix the history and sign guess, the order of disputed labels $z,w$ and the induced tournament on the $s+1$ common marks. Use an inclusion-minimal generating seed as in [the previous proof](ratio-levels.md#count-small-generating-sets-first), now with the combined assignment. There are constantly many choices of seed names and schedules. The two- and three-seed terms cost at most the first term in (1). For $m\ge4$ seeds **every transitive seed triple uses an unassigned pair** since otherwise one seed could be regenerated first.

Take the uniform distribution on the distinct seed configurations including $z,w$, up to square projectivity. Ignore an empty family. For each transitive triple $T$ of seed marks in transitive order let $Y_T$ be the oriented pair of disputed labels in the frame sending $T$ to $\infty,0,1$. The list $A_t$ is fixed for that triple. Choose a triple $T_0$ minimizing the entropy $H(Y_T)$, possible because any four marks have a transitive triple.

For **each** seed $v$ outside $T_0$ choose two marks of $T_0$ with the same direction to $v$. They and $v$ form a transitive triple $T_v$ with $v$ first or last. The retained two marks are adjacent in transitive order. They and $z,w$ give an outer ratio $X_v$ in $Y_{T_v}$ by [the projection identities](ratio-levels.md#why-just-the-positive-class-suffices). Thus $X_v$ is a function of $Y_{T_0}$. Given $Y_{T_0}$ and $Y_{T_v}$, the label $v$ in the root frame is determined, since three of the four common positions specify the frame change.

Put $a=m-3$. With natural logarithms the number $M$ of configurations therefore satisfies
$$
 \log M\le H(Y_{T_0})+\sum_{v\notin T_0} H(Y_{T_v}\mid X_v)
 \le\frac1a\sum_{v\notin T_0}\bigl(H(Y_{T_v})+aH(Y_{T_v}\mid X_v)\bigr).
$$
The sums extend over the other seeds only. For each child triple put $Y=Y_{T_v}$, $X=X_v$ and write $d(r)$ for the residual degree at its chosen outer coordinate $r$. Since $X$ is determined by $Y$,
$$
 H(Y)+aH(Y\mid X)
 \le H(X)+(a+1)\mathbb E\log d(X)
 \le\log\sum_r d(r)^{a+1}\le\log Q_{m-2}' .
$$
The second inequality is Jensen applied to $d(X)^{a+1}/\Pr[X]$ on its support. Thus $M\le Q_{m-2}'$. Each remaining position has at most $2D$ options in the fixed schedule, proving (1). No independence of the ratios, signs or levels is needed. Using the minimum entropy among **all** transitive triples avoids needing the shared pair to be adjacent on the root side.

## Why list size and signs alone do not prove the estimate

Here is a family of synthetic lists at every sufficiently large prime in scope. Write $g$ for a generator of the square subgroup, $n=(p-1)/2$, $b=\lceil 2p^{3/4}\rceil$ and $W=\{g^i:0\le i<b\}$. For independent uniform squares $u,v$ the expected size of
$$
                         uW\cap(1+vW)
$$
is $(p-3)(b/n)^2/4$ by counting positive labels. Some choice contains a subset $A$ of $\lfloor\sqrt p\rfloor$ elements, all with the required signs. The first two ratios of its pairs are powers with exponents between $1-b$ and $b-1$, and the third ranges from $2-2b$ to $2b-2$ in exponent. Thus there are $O(p^{3/4})$ destinations for $\Theta(p)$ pairs. Even allowing $o(p)$ exceptions requires capacity $\Omega(p^{1/4})$. The first-ratio power sum for any polylogarithmic capacity is at least a constant times $p^{1+(h-1)/4}$ by convexity.

At $p=4091$ one may use $g=3$, $b=491$ and $u=v=1$. The intersection has 64 elements with 2016 pairs and projection supports of sizes 426, 441 and 584. This is **not** one actual level. The [finite checks](moments.py) compare it with genuine levels in the same field. Any proof exploiting small support must use arithmetic beyond membership in the positive class.

## A lower bound for the genuine levels

For every sufficiently large prime in scope, on at least $p^{1/2-o(1)}$ levels, [the class number argument](classes.md) gives
$$
   \sum_{r\ne0,1} d_t(r)^h \ \ge\
        \left(2^{h-1}(e^\gamma/\pi)^{2h}-o(1)\right)
              p(\log\log p)^{2h}.
$$
Indeed the sum of the degrees is $|A_t|(|A_t|-1)$ and all ratios are among $(p-3)/2$ nonidentity squares. Apply convexity. Exactly half of each total moment remains when orienting the pairs, since inversion preserves degree and switches the sign of $r-1$. Even after allowing capacity $D=o((\log\log p)^2)$ the oriented residual lower bound keeps the same leading constant $2^{h-2}(e^\gamma/\pi)^{2h}$. At most $3D(p-3)/4$ pairs can be assigned, and at most $(p-3)/4$ oriented ratio values are available. Thus a linear bound with constant independent of $p$ is too strong for this test. The polylogarithmic allowance matters.

## Finite check

These are raw sums over **both** directions of every pair. Excluding $r=1$ matters, since that degree alone would be $|A_t|$. The table displays one maximizing level for each moment.

| $p$ | $t$ for $Q_3$ | $Q_3$ | $t$ for $Q_4$ | $Q_4$ |
|---:|---:|---:|---:|---:|
| 31 | 0 | 6 | 0 | 6 |
| 127 | 8 | 176 | 8 | 380 |
| 191 | 0 | 1152 | 0 | 3820 |
| 1031 | 0 | 12878 | 0 | 50070 |
| 4091 | 60 | 59484 | −60 | 267564 |
| 8191 | −8 | 60672 | −8 | 226644 |
| 131071 | 40 | 2748444 | 40 | 13701632 |
| 524287 | 232 | 55208484 | 232 | 420973516 |

The [synthetic example](#why-list-size-and-signs-alone-do-not-prove-the-estimate) at 4091 splits across 26 real levels with at most six labels in any one. In the same field, reversing the sign of the restored moment interchanges the two outer ratios. The first-ratio moments themselves need not be equal at the two signs.

The [program](moments.cpp) prints one line per level with prime, $t$, level size, number of nonidentity ratios, largest degree and the first four power sums. From this directory run

~~~sh
work=$(mktemp -d)
c++ -std=c++17 -O3 -Wall -Wextra -pedantic moments.cpp -o "$work/moments"
"$work/moments" 31 127 191 1031 4091 8191 131071 524287 > "$work/raw"
python3 -B moments.py "$work/raw"
~~~

The [checker](moments.py) compares every entry through 8191 in this selection using row products. The [replay](replay.py) compares the full [digest](digests.txt).
