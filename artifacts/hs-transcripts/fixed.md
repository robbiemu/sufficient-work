# One fixed input and one fixed comparison

The [indicator construction](indicator.md) used a programmable subset, local support counts and products of differences. The following sufficient task for [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) takes **only the raw sign Hadamard as input**. Both the bank and the quadratic test are fixed by the order. The quadratic uses ordinary squared outputs. The same word of signs is used throughout one call. One bounded integer product on the original table per input per candidate suffices to check the consequences we need from an answer.

* For **one arbitrary real input**, or a bank with polylogarithmic coordinate envelope, it suffices to get a loose ordinary peak and one weighted total no larger than its fair-sign mean.
* For **all banks**, use a fixed indicator and instead bound each consecutive output difference in units of its own norm. Keep the same weighted total of **ordinary** squared outputs. The norms need not be provided. On the reduction instances they can also be supplied cheaply.

The conversion is deterministic. In probes it uses unrestricted computation. In [charged exact-real time](../kh-sprint-2026-12-19/h1/scan.md#statement) it assumes cheap forward bounded-integer products separately. There is no general algorithm for either of the fixed tasks here.

## Two tasks with no bank argument

Use sufficiently large dyadic $D=2^L$, put $b=2^{\lceil\log_2(16L)\rceil}$ and $M=D/(8b)$. Split the output into $b$ consecutive bands of $8M$ rows, numbered $l=0,\ldots,b-1$. On the first half of each band set $c_p=2^l$, elsewhere $c_p=0$. Thus $c_p\le D^{32}$. On a raw sign Hadamard $H$ of this order set $z=H(w\odot s)$. Require
$$
                \sum_p c_p(z_p^2-\|w\|^2)\le0 .                      \tag{1}
$$
The vector $w$ is zero outside the first $M$ positions, numbered from one within this support. Use either of the following specifications with known $B=\mathrm{polylog}(2D)$.

1. Take $w_j=2^{-\lceil(\log_2 j)/2\rceil}$. Require $\max_p |z_p|\le B\|w\|$.
2. Take $w_j=1$ on this support. For the disjoint consecutive row pairs $(p,p')=(1,2),(3,4),\ldots$ require
$$
            |z_p-z_{p'}|\le B\|(H[p,:]-H[p',:])\odot w\| .             \tag{2}
$$

Allow a list of polylogarithmically many masks, with one meeting both requirements on the actual table. The good mask can differ by completion. All costs count setup. On a known table these specifications are consistent for $B\ge 12\sqrt{\ln(2D)}$. Fair signs fail a linear bound with probability at most $2D e^{-B^2/2}$ in total. The left side of (1) has mean zero, magnitude below $D^{36}$ and any positive value is at least $1/(4D)$ because the common squared denominator divides $4D$. If every linearly good mask had positive value, these bounds would force a positive mean.

**Claim.** Deterministic $\widetilde O(D)$ probes for task 1 give sharp HS in $\widetilde O(md)$ probes whenever the normalized inputs (take zeros for zero inputs) satisfy
$$
                    E=\sum_j \max_i |u_{ij}|^2
                   \le \mathrm{polylog}(2d).                          \tag{3}
$$
This includes any polylogarithmic number of inputs and arbitrarily many flat inputs. Task 2 gives the same conclusion for every real bank. For charged time, require the corresponding task at that cost in charged time, plus $\widetilde O(d)$ charged forward products by the supplied table on polynomially bounded integers. The claim concerns dyadic orders throughout.

## A request on the original matrix

Write $A$ for the supplied order-$d$ sign Hadamard. Take $n\le2d$ known real vectors $f_i$ of norm at most one and nonnegative weights $w_{ip}^*$ of sum at most one on their outputs. These are unrelated to the fixed input $w$ above. Write
$$
    q_{ij}=\operatorname{trunc}(d^2 f_{ij}),\qquad
    n_{ip}=\lceil d^4 w_{ip}^*\rceil,\qquad
    E_f=\sum_j\max_i |f_{ij}|^2 .
$$
Zero columns can be kept. We will obtain signs $s$ with
$$
 \sum_{ip} n_{ip}\left[(A(q_i\odot s))_p^2-\|q_i\|^2\right]\le0,
 \qquad |(A(q_i\odot s))_p|\le d^2 B_0\quad\text{for all }i,p .       \tag{4}
$$
Take $B_0=8B\sqrt{(1+\ln D)(1+E_f)}$ for task 1, and $B_0=B\sqrt K$ for task 2, where $K=\lceil 4\log_2(2d)\rceil$. The first guarantee grows with $E_f$. The second is uniform in the bank. We can get a list before testing (4). The intended overhead is $\widetilde O(nd)$.

Order the $d$ original columns by decreasing $\max_i|f_{ij}|$. Apply the same public permutation to the supplied table. Use positions $1,\ldots,d$ of the fixed vector for these columns. In either task $|q_{ij}|/w_j$ is a nonnegative integer below $2^K$. For input $i$ let $\sigma_j$ be its sign (use positive at zero), and let $T_k$ be the set where digit $k$ of this integer is one, starting at $k=0$. Put
$$
               Y_p(T)=\sum_{j\in T}\sigma_j A_{pj} w_j s_j .
$$
Then the signed integer output equals $\sum_k 2^k Y_p(T_k)$. Use the [intersection split](indicator.md#the-lift) on each ordered pair of digits. With $C=T_k\cap T_{k'}$, $U=T_k\setminus C$, $V=T_{k'}\setminus C$, its product without the powers of two is
$$
              Y(U)Y(V)+Y(U)Y(C)+Y(C)Y(V)+Y(C)^2 .
$$
Double the product. Replace twice a disjoint product by $Y(U\cup V)^2-Y(U)^2-Y(V)^2$ with the corresponding sets. Center each square by its fair expectation $\|w_T\|^2$. The identity holds for centered quantities by linearity. We have thus expressed twice the left sum of (4) as at most $12nK^2$ terms of the form
$$
              \sum_p a_p(Y_p(T)^2-\|w_T\|^2),\qquad
              a_p\in\{\pm n_{ip}2^{k+k'},\ 2 n_{ip}2^{k+k'}\}.       \tag{5}
$$
Retain zero-weight terms, in particular the square on every $T_k$.

Choose the least sufficiently large dyadic $D$ with $M\ge12nK^2 d$. Thus $D=\widetilde O(nd)$ since $b=O(\log D)$. Write $M=hd$. One slot among $h$ is reserved for each term (5), with dummy terms on the empty set to fill all slots. Each slot occurs in every band.

## Encoding a subtotal by shifting rows

For a term (5) let $y_p=Y_p(T)^2$, with $p$ taken cyclically modulo $d$. By orthogonality $\sum_p y_p=d\|w_T\|^2$. Find nonnegative integers $r_p$ satisfying
$$
                r_p-r_{p-1}=d a_p-\sum_q a_q .
$$
Take prefix sums and subtract their minimum. They are at most $2d^2\max_p|a_p|<2^b$ for large $d$, by $n_{ip}\le d^4$ and the choice of $K,b$. Write $\eta_{lp}\in\{0,1\}$ for their binary digits. Then
$$
 \sum_{l,p}2^l\eta_{lp}(y_p-y_{p+1})
             =d\sum_p a_p(y_p-\|w_T\|^2).                             \tag{6}
$$

We realize (6) inside one raw sign Hadamard. Write $W_s$ for raw Walsh of order $s$. For each band $l$, slot $t$ and shift $a=0,1$ make an order-$2d$ Hadamard
$$
                  Q_{lta}=\begin{pmatrix} A_a&W_d\\-A_a&W_d\end{pmatrix},
                 \qquad A_a[p,j]=A[p+a,j] .
$$
Permute its columns so that in physical position $j\le d$ we use column $j$ of the first block, multiplied by $\sigma_j$, if $j\in T$, and column $j$ of the second block otherwise. Put each unused partner at $j+d$. Each block of $d$ rows is indexed by $p$. Denote the sign of its first half of columns before permutation by $e=\pm1$.

Put $g=2bh$ and $R=2dg=D/2$. Using outer row index $u=(l,t,a)$, define
$$
          N[(u,e,p),(v,j)]=W_g[u,v] Q_u[(e,p),j].
$$
For distinct $u$ orthogonality follows by summing over $v$, and within $u$ by $Q_u$. Use the first $d$ columns at $v=0$ for the original positions. In the full order-$D$ table take rows
$$
      (N[(u,e,p),:],\ f W_R[(l,a,e,t,p),:]), \qquad f=\pm1 .
$$
This is again Hadamard by the two-block calculation. Identify $e=\pm1$ with a binary index in the Walsh factor. In the second block assign the remaining active positions $d+1,\ldots,M$ to distinct columns with zero bits opposite $l,a,e$. There are $hd=M$ available. Fill all other positions by the unused columns in any fixed order. Thus, for every choice of signs including the fillers, the output at these indices is
$$
                   eY_{p+a}(T)+Z_p+f F_{tp},
$$
where $Z_p$ is the complement contribution in $Q_u$ for this slot, independent of shift and band. The filler $F_{tp}$ is independent of band, shift and $e$.

For each $t,p$ put the four rows for shift $a=1-\eta_{lp}$ in the first half of band $l$ and the four for the other shift in its second half. Keep the two $e$ values consecutive at each $f$. The weighted half has exactly $4M$ rows. Summing squares over $e,f$ gives four times
$$
               y_{p+1}+\eta_{lp}(y_p-y_{p+1})+Z_p^2+F_{tp}^2 .
$$
In a slot $\sum_p(y_{p+1}+Z_p^2)=d\|w_{[d]}\|^2$. Over all slots in a band $\sum_{t,p} F_{tp}^2=M\|w_{d+1:M}\|^2$ by Walsh orthogonality on the remaining bits. Thus the constant part of this sum over the weighted half is exactly $4M\|w\|^2$ for **every signing**. Summing the rest over all bands gives (6) times four per slot. Hence the left side of (1) is **exactly $8d$ times the left sum of (4)**.

Each entry of this table is public or one signed entry of $A$. Storing the public permutations, digit sets, prefix sums and row orders, or computing addresses as needed, costs $\widetilde O(nd)$ including setup, with logarithmic overhead per simulated read. No full lifted table is constructed.

## Why these two peak requests work

Subtract the two outputs for $e=\pm1$ at the same $f$. Their difference is $2Y_{p+a}(T)$. Both shifts exist whether or not they contribute to (1).

* In task 2, (2) gives $|Y_p(T_k)|\le B\|w_{T_k}\|$. By Cauchy–Schwarz,
$$
         \sum_k 2^k\|w_{T_k}\|\le \sqrt K\|q_i\|\le \sqrt K d^2.
$$
* In task 1, subtraction gives $|Y_p(T_k)|\le B\|w\|$, with $\|w\|\le\sqrt{1+\ln D}$.
  By the sorting, $|f_{ij}|\le\sqrt{E_f/j}$, while $w_j\ge1/(2\sqrt j)$. The largest used power of two is at most $2d^2\sqrt{E_f}$. Their sum is at most twice that. This proves the stated ordinary bound, including when the input vanishes.

Project the returned list onto the original $d$ positions, undoing the column permutation. The consequences (4) hold for at least one word on this list. Nothing requires computing which returned word passed the lifted task.

## Using the result in the walk

In probes both tasks already give cheap bounded integer products. Take $n=1$, zero weights and $f$ a unit half-indicator. Rounding loses at most $1/d$ per output after division by $d^2$. Thus we have [loose lists on a prescribed half](list.md) at all sufficiently large dyadic widths. This gives the product implication with unrestricted computation. For charged time use the separate product premise.

Take a known common polylogarithmic upper bound $B_0$ in (4) on the coming requests. Test (4) with exact products. On the actual passing word the $f_i$ projections have magnitude at most $B_0+1$ and
$$
 \sum_{ip}w_{ip}^*
       \left[(A(f_i\odot s))_p^2-\|f_i\|^2\right]\le
             nd/d^4+(2B_0+4)/d .                                      \tag{7}
$$
Indeed $n_{ip}/d^4$ rounds upwards, and each centered square at $q_i/d^2$ is at least $-1$. The change from $q_i/d^2$ to $f_i$ is at most $1/d$ per projection and at most $2/d$ in squared norm. The test remains valid on all completions with the observed replies.

Use the [relative walk with heavy columns separated](partial-energy.md#spending-one-response-in-the-walk) for $m\le d$ (pay for a scan otherwise). Keep its $\epsilon$, set $B_1=B_0+1$ and $\zeta=\epsilon/(100 B_1^2)$.
 Read a row $r_0$ and all columns with some $|u_{ij}|>\zeta/\lambda$. On the remaining set $J$ take the $2m$ vectors
$$
                  V_{i,J},\qquad r_0\odot U_{i,J}/\zeta
$$
with zero extension. Here the normalized tests are $U_i+\sigma V_i\odot A[p,:]$. The formula $U_{ij}=-t_{ij}s^{\rm walk}_j V_{ij}$ gives $|U_{ij}|\le\zeta |V_{ij}|$ on $J$. Hence $E_f\le E$, justifying the choice of $B_0$ without circularity. Use the product estimates there of the probabilities for the $V_i$ tests within total absolute error $\zeta$, and zero weight on the rest.

Use the signs satisfying (4) on $J$, zero elsewhere. The offset has signed projection at most $\zeta B_1$ by row $r_0$. Replacing the estimated probabilities costs at most $2\zeta B_1^2$ in (7). Restoring the offset costs at most $3\zeta B_1^2$ in the square and $3\zeta$ in the diagonal term, by the triangle inequality and Cauchy–Schwarz. Thus the weighted excess for the actual normalized affine tests on $J$ is at most $\epsilon$ at large widths. The projections are bounded by $2B_1$ and the coordinate squares on $J$ are one. This is precisely the light-list conclusion (4) in the cited walk with a single direction. Use its heavy list, combine and round as there. The number of calls is polylogarithmic and every call costs $\widetilde O(md)$, including verification.

## Example and boundary

At inner order four take $a=(1,0,0,0)$, so $r=(3,2,1,0)$ works. Then
$$
           3(y_0-y_1)+2(y_1-y_2)+(y_2-y_3)
              =4y_0-\sum_p y_p .
$$
For two active unit coordinates in different columns of Walsh, with signs chosen so $y_0=4$, the four squared outputs sum to eight. The two active binary bands contribute eight before the factor four from the signs $e,f$. Their total is therefore 32, four times $d$ times the centered value $4-2$ for this one term.

The two tasks differ in where the normalization comes from. If the bank contains $m$ disjoint flat supports, $E=m$. Under a single ordinary peak the argument can lose a factor $\sqrt m$ even though this particular bank separates into independent problems. The local threshold in (2) avoids that loss even for overlapping supports. Conversely, knowing only the loose peak does not determine which side of (1) the answer lies on. Acquiring an answer to either task within budget remains open.
