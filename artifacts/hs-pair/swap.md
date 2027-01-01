# A transposition can restore exact product difficulty inside balanced blocks

Here the two inputs disagree on exactly half of every block, **in both arrangements**. This is true even along either index of each block, holding the other fixed. A public swap of just two positions of one index changes how much it costs to sign the pair. It preserves the rank and singular values of the relative sign matrix on each block. The cheaper arrangement still has dense disagreements. Its key property is how they interact with the accessible row combinations.

## The two tasks

Take large dyadic $n$, dyadic $r$ between $n\log_2^4(2n)$ and a fixed polynomial in $n$, $B$ the first dyadic at least $rn\log_2^6(2rn)$, and $d=Brn$. All comparisons are uniform across these orders, also if one such $r$ is specified for every $n$. All tables have public addresses
$$
 M[(a,y,u),(v,j,b)] = W_r[a,v] A_{a,b}[y,j] W_B[u,b],
                 \qquad A_{a,b}\in\mathcal H_n .                       \tag{1}
$$
Here $\mathcal H_n$ is the set of labelled raw sign Hadamards. The factors $A_{a,b}$ are arbitrary, unknown and potentially unrelated. $W$ denotes raw binary Walsh. The sizes of $(a,y,u)$ are $(r,n,B)$, likewise $(v,j,b)$. Orthogonality follows by summing first over $v$, then over $j$, then over $b$. This is a public subfamily of [aligned private tables](profile.md) of width $rn$. Only (1) and scalar sign access are given.

Write $j_0\in\{0,1\}$ for the low bit of $j$, $c_j=(-1)^{\mathrm{popcount}(j)}$, and $e_0,e_1$ for the first two bit vectors of the $r$-axis. The inputs are $\mathbf1/\sqrt d$ and $D/\sqrt d$ where
$$
   D(v,j,b)=c_j W_r[e_{j_0},\pi(v)].
$$
In the first task $\pi$ is the identity. In the second it interchanges $0$ and $e_0$. The **same swap** is used for all $j,b$. We seek one mask at the [sharp HS bound](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md), with all setup charged.

| Task | Deterministic scalar reads | Charged algorithm |
|---|---|---|
| Original pair | at most $3Bn^2$ | $O(d\log(2d))$ |
| After the swap | $\Omega(d\log^2 d/\log\log d)$, near-linear feasible **iff** arbitrary row sums are near-linear in probes | $O(d\log(2d)+Br\,R(n))$ given a charged row-sum algorithm of cost $R(n)$ |

The reverse implication allows arbitrary computation between probes. For example at $r=n^2$ the original read cost is at most $3d/n$, even though writing a mask still takes $d$ operations. At $r$ just above the lower end the ratio of the two read bounds is also unbounded. Neither is a super-near-linear lower bound.

For each $b$ the $r$-by-$n$ relative pattern has two orthogonal column directions, each used $n/2$ times. Both nonzero singular values are $\sqrt{rn/2}$. Column Grams are unchanged. Both patterns are balanced in $v$ at every $j$, and in $j$ at every $v$. Even fixing any of the other indices and all but two bits of $j$ preserves balance, since some bit other than $j_0$ remains free. Yet they differ on just $n$ positions per block, a fraction $1/r$ of the bank's second input. The distinction depends on keeping the **table promise** fixed. Arbitrary tables with both axes unrestricted absorb any input permutation.

## Three measured tables per block suffice before the swap

Assign each block $b$ a label $p_b$ so every label is used $B/r$ times. Choose the mask
$$
                   s(v,j,b)=W_r[p_b,v]\, z_{bj}\xi_b
$$
with signs $z_{bj}$ chosen first and $\xi_b$ last. For each $(a,y)$ and each input consider the length-$B$ vector of raw coefficients of $\xi_b$, before division by $\sqrt d$ and the outer Walsh. On the first input block $b$ contributes only at $a=p_b$, with value
$$
                      r\sum_j A_{a,b}[y,j] z_{bj}.
$$
On the original second input, at $a=p_b\oplus e_g$ for $g=0,1$, it contributes
$$
                      r\sum_{j_0=g} A_{a,b}[y,j] c_j z_{bj},
$$
and zero elsewhere. We can read all three tables at $v=u=0$. These formulas describe **all** the coefficients needed before the swap.

For precision here is a deterministic choice of $z$. Write $f=(i,a,y)$ for a test. Write $X_{fb}$ for the coefficient above squared and divided by $r^2 n^2$. It is in $[0,1]$. Under independent uniform signs the means $\mu_{fb}$ are $1/n$ on a first-input occurrence and $1/(2n)$ on a second-input occurrence, zero elsewhere. At each test $\sum_b\mu_{fb}=H=B/(rn)$.

Process blocks successively. Set $\eta=1/\lceil\log_2(2d)\rceil^2$ and start all $w_f$ at one. Choose the signs in the block so the update
$$
                 w_f\gets w_f (1+\eta X_{fb})/(1+\eta\mu_{fb})
$$
does not increase their sum. This holds in expectation. Choose each sign by conditional expectation, maintaining all partial signed sums. Their expected completed squares are the partial squares plus the remaining number of terms. Only $3n$ tests participate per block. Each step takes $O(n)$ arithmetic so the work is $O(B n^2)$ including updates. The final $w_f\le2rn$, hence
$$
           (1-\eta/2)\sum_b X_{fb}\le H+\ln(2rn)/\eta
$$
by the logarithm bounds on $[0,\eta]$. Thus every actual coefficient vector has squared norm divided by $d$ at most $1+O(1/\log^2 d)$ since $H=\Omega(\log^6 d)$. Filling the coefficient arrays and writing the mask cost $O(d\log(2d))$ or less.

## Pay for just one correction on each private factor

After the swap, keep $z$ unchanged. At $(a,y)$ block $b$ needs just the following addition on the second input:
$$
       \sum_{j_0=0} 2c_j z_{bj}
       \big((-1)^{a_0+(p_b)_0}-1\big) A_{a,b}[y,j].                 \tag{2}
$$
Indeed the two changes of sign are at $v=0$ and $e_0$. This is zero or $-4$ times a signed subset product. A half-difference of two column-signed row sums evaluates that product. Its multiplier included, the absolute correction on each block is at most $2n$, so the increase in the Euclidean norm after normalization is at most $2\sqrt{n/r}=O(1/\log^2 d)$.

For either task, run [shared Walsh signing](../../drafts/deterministic-walsh-sign-selection.tex) on the $2rn$ actual coefficient vectors of length $B$ divided by $\sqrt d$, choosing $\xi$ simultaneously. The peak is bounded by
$$
         \sqrt{2\ln(4d)}\big(1+O(1/\log^2 d)\big)
                          <\sqrt{2\ln(8d)}
$$
eventually. The sign choices use ordinary arithmetic in the project model. This proves both algorithmic claims. Only the swapped bound pays for products on potentially all $Br$ factors.

## Why a different mask cannot simply avoid this cost

Let $Q$ be the deterministic depth for the swapped task, $T=\sqrt{2d\ln(8d)}$. The following calculation applies to **any** legal answer $s$, including words completely unrelated to the construction. Partition $a$ into quartets $K$ with a common high part and all four low-bit values. In each quartet and each $b$, repeat a common $A_{K,b}$ in all four slots of (1). Different $(K,b)$ have independent choices. Take the half-difference of the two raw sign responses (remove $1/\sqrt d$), at $u=0$. Then average these differences over the four $a$ in $K$. The magnitude at each $y$ is at most $T$. The combined coefficient on $s(v,j,b)$ is
$$
        A_{K,b}[y,j]\,1_{\{D(v,j,b)=-1\}}\,
                W_r[a^*,v]\,1_{\{v_0=v_1=0\}},
        \qquad a^*\in K.                                             \tag{3}
$$
Only the last test used the four copies. Among **positive** $c_j$ the combined selection is empty before the swap. Afterwards it selects exactly
$$
                        j_0=0,\quad v=0 .
$$
Thus of the $n/2$ positive positions in $j$, half give one unrestricted sign and half give zero. Terms with $c_j=-1$ can be public. There is no residual unknown coefficient on any inactive positive position.

For $p$ equal to $n/2$ or $n/4$, put an arbitrary private table $F_{K,b}$ of order $p$ into
$$
          (W_{n/p}\otimes I_p)
            \operatorname{diag}(P_{K,b} F_{K,b},W_p,\ldots,W_p).
$$
Here $P_{K,b}$ permutes rows. Permute the private columns into positive positions, leaving all other columns public. This gives a valid $A_{K,b}$ and one entry costs at most one private probe. Use the first $p$ output rows in (3).

At a leaf the surviving private choices form a Cartesian product, including if the measurement maps depended on previous answers. All public terms in (3) are fixed, as are the words. At one $K,y$ the ranges across $b$ add and their sum has width at most $2T$. Each nonconstant signed private product there costs width at least two by parity. So **at most $T$ blocks per quartet and position** have a variable private answer.

* Take $p=n/2$ and fill all positive positions. With $P=I$, one call certifies at least half the output rows in at least $B-2T$ blocks of each quartet. On a certified block the word and the common exact hits on a fixed half-support are available with unlimited computation. The [partial reporting theorem](../hs-safe/repeat.md) charges $\Omega(p\log^2 p/\log\log p)$ probes in each such block, using the independent adversary that preserves the optimal remaining depth up to one per probe. At a successful local leaf the current word and hits work for every local survivor. Since $T=o(B)$ and $r/4$ quartets contribute, this gives the unconditional lower bound.
* Take $p=n/4$. Let $J=1+\log_2 p$, $\ell=\lceil\log_2(2p+1)\rceil$. In each of $J$ passes restart from the private target $\mathbf1$. At every digit permute its odd coordinates into the singleton positions of (3) and even coordinates into the empty positions. There are $p$ of each available. The selected private signs, zero elsewhere, give $z$. Replace the target $w$ by $(w-z)/2$. After $\ell$ digits the signed products modulo $2^\ell$ determine the original row sum uniquely in $[-p,p]$.

For the second calculation apply [realignment](../hs-safe/align.md#repeat-on-the-unresolved-rows) separately in each quartet. In a pass with $h$ positions still allowed to be unresolved per retained private table, put them first with $P$ and hold $P$ fixed throughout the pass. At most $h\ell T$ private row sums per quartet can still vary, by union over those positions and digits. Discard tables with more than $h/2$ such positions, losing at most $2\ell T$ tables. Halve $h$ from $p$ down through one. Discarded tables can remain in the simulations. With $P_{\rm sums}(p)$ the optimal row-sum depth, independent remaining-depth adversaries therefore give
$$
              \frac r4(B-2J\ell T)P_{\rm sums}(p)\le J\ell Q .           \tag{4}
$$
Here $2J\ell T=o(B)$ by the chosen logarithmic overhead. This proves the equivalence across dyadic orders. Determining which row sums are fixed could require enormous computation. In particular (4) transfers **probe** lower bounds.

## The two-bit check

Take $r=8$, $n=4$. The positive $c_j$ positions are $j=0,3$. Averaging a quartet keeps just $v=0,4$. Originally both surviving signs of $D$ at both columns are positive. After the swap only the entry at $(v,j)=(0,0)$ is negative among these four. Thus the average contains one sign at column zero, vanishing at column three. The other two columns have known public factors in the reduction. No similar change is obtained by swapping two $v$'s that have the same two low bits. [The replay](swap.py) checks the table formulas, loads, quartet identity and the correction on small examples. It does not test asymptotic costs.

For a physical interpretation, the table need never change when moving between the two placements. The cheap solution depends on concentrating each input on a few accessible row groups. The swap puts a single site into a previously empty private test. It is that site that the converse extracts. A stronger criterion for unrestricted HS would need to control the cost of such isolated contributions even when useful groupings are absent.
