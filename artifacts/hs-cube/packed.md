# Many separated row sums pass two incomplete tests

For a raw sign Hadamard $A$ of order $d$, how many entries force $A\mathbf1$ among all sign Hadamards? The [fixed-center certificate](../hs-structure/certificates.md) asks for the smallest set of such entries. Here we investigate two relaxations of the competing tables. The arguments for packing reflections, the sparse distance bound and the batch criterion are from §4 of the guidance by ChatGPT 6.3 Pro identified in the [brief](../../records/7725d63d-4908-428d-8d3e-359e672a6b75.md). This derivation adds a restriction on every column correlation of a reflection vector and uses it to bound how much of any genuine change must lie outside the span of the reflections.

## Statement

Let $d=4^b$ be sufficiently large and put
$$
 m=2^{\lfloor(\log_2 d)/16\rfloor},\qquad
 t=2^{\lceil3(\log_2 d)/8\rceil},\qquad
 Q=c_0 d^{25/24}/(\ln d)^{1/6}
$$
for a sufficiently small absolute $c_0>0$. For each such order one can fix a sign Hadamard $A$ with no zero row or column sums as follows. Reveal its column sums $c=A^\top\mathbf1$ and its row sums modulo $m$. For **every** set of at most $Q$ observed entries at $A$, there are $\exp(\Omega(d))$ integral proposals $s$ for its row sums. Each differs from $A\mathbf1$, has the given residues, the correct total, squared norm $d^2$ and peak $O(\sqrt{d\ln d})$. They are pairwise at Euclidean distance $\Omega(d)$.

Each proposal passes both tests from [the single-reflection result](../hs-structure/geometry.md#result-and-limits). Both require the observations and the equations
$$
 B\mathbf1=s,\quad B^\top s=d\mathbf1,\quad
 B^\top\mathbf1=c,\quad Bc=d\mathbf1.                              \tag{1}
$$

* A degree-four sum-of-squares pseudoexpectation satisfies these equations, both Gram identities and the sign squares, with all polynomial multipliers allowed by its degree.
* One odd integer matrix satisfies (1) and the Gram equations against every row or column at least half observed. It agrees with $A$ entrywise modulo $m$.

The two witnesses are separate. Every **actual sign matrix** with row sums $s$ would require $\Omega(d^{3/2})$ entry changes. We will locate at least a $(1/2-o(1))$ fraction of its squared change outside the reflection span. For the same center and each observation set one can instead keep just $2t$ changed sums. For that proposal any realizing **sign Hadamard** requires $\Omega(d\sqrt t/\ln d)$ edits.

The observation bound counts scalar entries, including those on any adaptive path at the center. The proof is existential with no bound on the cost of finding or checking the witnesses. It produces no genuine alternative at large orders. A large edit set can be easy to hit. Neither the certificate question nor [unrestricted HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) is settled.

## Inputs and sign choices

Use the symmetric partial spread $F$ and $H=F/\sqrt d$ from [the two rank estimates](../hs-structure/geometry.md#choosing-a-spread-with-two-rank-properties). Write $q=\sqrt d$ and $n=\lfloor c_1d^{1/4}/\ln d\rfloor$ for small fixed $c_1$. We use three properties of this table.

* $F\mathbf1=q\mathbf1$ and $\|H_{D,J}\|_{\rm op}\le2(|D|/d)^{1/4}$ for every $D$ and $|J|\le n$, by the [fourth moment estimate](../kh-sprint-2026-12-19/h1/spread.md#what-a-sparse-vector-can-do).
* There are $\exp(o(d))$ possible vectors $F\sigma\bmod 4tm$ for sign words $\sigma$.
* The binary rank of $N=(\mathbf1\mathbf1^\top-F)/2$ is $\Omega(d^{3/4}/\ln d)$. Reserve a fixed set $I_0$ of $\lceil d^{0.8}\rceil$ rows carrying this much rank by taking independent rows and padding.

Take $A=\operatorname{diag}(\tau)F\operatorname{diag}(\sigma)$ and write $z=F^\top\tau$, $g=F\sigma$. Choose $\tau$ with an odd number of minuses and $\|z\|_\infty=O(\sqrt{d\ln d})$. For independent fair $\sigma$, with probability bounded away from zero the number of minuses is odd, $\|g\|_\infty=O(\sqrt{d\ln d})$ and $|\sigma^\top z|=O(d\sqrt{\ln d})$. These follow from the sign tail bound, using $\|z\|_2=d$. Since $4\mid q$, changing an odd number of signs gives $g_i,z_j\equiv2\bmod4$. We will impose additional conditions that fail with probability $o(1)$ under the unconditioned draw of $\sigma$.

Use the [asymmetric strips](../kh-sprint-2026-12-19/h1/joint_gram.md#asymmetric-strips) with a small fixed $\delta>0$ and $Q\le\delta d n^{1/6}$. Set
$$
 \ell=n^{5/6},\qquad h=\delta d n^{-5/6},\qquad a=\delta d n^{-2/3}.
$$
Let $R,C$ be the rows with more than $\ell$ observations and columns with more than $h$, respectively. Let $R_0$ be the rows at least half observed and $C_*$ the columns with more than $d^{11/16}$ observations. Then
$$
 R_0\subset R,\quad C\subset C_*,\quad
 |R|\le a=o(d),\quad |C|\le n,\quad
 |R_0|=O(d^{1/24}),\quad |C_*|\le d^{17/48}.
$$
In particular $|C_*|\ln d=o(t)$. The estimates below are uniform over sets of these sizes. To return from stripped coordinates $B'$ to (1), put $B=\operatorname{diag}(\tau)B'\operatorname{diag}(\sigma)$ and $s=\operatorname{diag}(\tau)y$. The four required equations become
$$
 B'\sigma=y,\quad (B')^\top y=d\sigma,\quad
 (B')^\top\tau=z,\quad B'z=d\tau.                                 \tag{2}
$$

## A large reflection after arbitrary exclusions

Fix $\varepsilon=10^{-3}$. We can require that for every $R,C_*$ as above and every $Z$ of size at most $\varepsilon d$, there is a difference $w$ of two disjoint $t$-set indicators outside $R\cup I_0\cup Z$ with
$$
 w^\top F_{:,C_*}=0,\qquad w^\top\tau=0,\qquad
 w^\top g\equiv0\bmod 4tm,\qquad |w^\top g|\ge t\sqrt d/128.        \tag{3}
$$
We impose the additional condition
$$
                     \|F^\top w\|_\infty\le 10\sqrt{t\ln d}.         \tag{4}
$$

**The conditions that depend only on residues.** Fix the excluded sets and $g\bmod 4tm$. On any $6t$ available positions $P$ we can get the first three conditions in (3) and all of (4). In the [intersection argument](../hs-structure/geometry.md#changing-the-output-by-an-integral-reflection) restrict attention to $(2t-1)$-subsets $X$ of $P$ with
$$
 \left|\sum_{i\in X} F_{ij}
   -\frac{2t-1}{6t}\sum_{i\in P}F_{ij}\right|\le5\sqrt{t\ln d}
 \qquad\text{for every } j .
$$
A $1-o(1)$ fraction qualify. Indeed reveal a uniform sample without replacement one index at a time. Conditional means of the final sum for two choices of the next index differ by at most two, by coupling the remaining samples by transposing the two indices. The bounded-differences tail at distance $u$ is at most $2\exp(-u^2/(2(2t-1)))$, enough to sum over $d$ columns.

Color each qualifying $X$ by its sums on $F_{:,C_*}$ and $\tau$ and its sum on $g$ modulo $4tm$. There are at most $(4t)^{|C_*|+1}4tm=\exp(o(t))$ colors. In a color with no intersection of size $t-1$ the matrix with entries $\binom{|X\cap Y|}{t-1}$ modulo two is the identity. Indeed $t$ is a power of two, so the coefficient of $x^{t-1}$ in $(1+x)^j$ for $0\le j\le 2t-1$ is odd only at $t-1,2t-1$, by factoring into binary powers. The matrix factors through the inclusion vectors of $(t-1)$-subsets and has rank at most $\binom{6t}{t-1}$. Since
$$
 \binom{6t}{2t-1}/\binom{6t}{t-1}\ \ge\ 2^t ,
$$
some same-color pair meets in $t-1$ places. Its indicator difference gives the desired $w$, with (4) by subtraction.

**Getting a large scalar product.** For the fixed data call a sign word bad if it has the fixed residues and the required peak bound on $g$, yet no $w$ satisfies (3) and (4). Suppose there are at least $2^{0.9d}$ bad words. On the visible coordinates outside $R\cup I_0\cup Z$, divide $g_i/\sqrt d$ into bins of width $1/8$ with an independent uniform offset per coordinate. Retain words at distance at least $1/128$ from every visible bin edge. By averaging some common offsets retain at least a $(7/8)^d$ fraction.

The omitted coordinates of $g/\sqrt d$ lie in a ball of radius $\sqrt d$ in at most $\varepsilon d+o(d)$ dimensions. A maximal $\sqrt d/8$-separated subset covers this ball at that radius and has size at most $17^{\varepsilon d+o(d)}$ by comparing volumes of disjoint half-radius balls. Two retained words having the same visible bins and assigned to the same covering point differ by at most $3\sqrt d/8$ in Euclidean norm after normalization. The normalized transform $H$ preserves this distance. Their signs therefore differ in at most $9d/256$ positions. Such a class has size at most $2^{0.23d}$ by the binary entropy bound, since $H_2(9/256)<0.23$. This leaves at least
$$
 2^{(0.9+\log_2(7/8)-\varepsilon\log_2 17-0.23-o(1))d}
$$
distinct visible bin words, an exponential number.

All bin labels are determined by $O(\sqrt{\ln d})$ binary comparisons with integer bin thresholds, by the peak bound. At some threshold the comparison patterns must realize all binary assignments on some $6t$ positions. Otherwise each pattern family has size at most $\sum_{j<6t}\binom dj$, giving only $\exp(o(d))$ possible bin words even after multiplication over the thresholds. For this elementary bound, split the family by the last bit. Its size is the sum of sizes of the union and intersection of the two projected families. If the original family realizes every pattern on at most $p$ positions, the union has the same bound, and the intersection has bound $p-1$ since the last bit can be appended. Induction and Pascal's identity give the sum.

On these $6t$ positions use the residue construction. Choose one retained word high on the positive support of $w$ and low on its negative support and another word with the assignments reversed. The offsets are common to both words. The normalized values differ in the prescribed direction by at least $1/64$ at each of the $2t$ positions. The two scalar products with $w$ thus differ by at least $2t\sqrt d/64$, contradicting badness.

There are $\exp(o(d))$ choices of $R,C_*$ and the residue vector together. The choices of $Z$ cost at most $2^{0.012d}$ since $H_2(10^{-3})<0.012$. Hence the probability of any bad case is $o(1)$.

## Reserve rows for the integer corrections

Write $L=[F_{:,C_*},\tau]$ and $K=[F_{R_0,:}^\top,z]$. We require the following two conclusions uniformly in these sets and after arbitrary deletions of at most $d^{0.74}$ coordinates in each domain.

1. On the remaining columns there is an integer $p$ with $K^\top p=0$ and $\sigma^\top p=2$.
2. On the remaining rows **of $I_0$** there is an integer $u$ with $L^\top u=0$ and $g^\top u=4$.

Vectors are extended by zero. The second conclusion confines the [integer corrections](../hs-structure/geometry.md#one-integer-witness-for-both-axes) to rows disjoint from every reflection, even when the reflected rows occupy a constant fraction of the table.

For either domain of remaining size $D$, the integer kernel is a direct summand in $\mathbb Z^D$ since its quotient is free. Its reduction at every prime therefore has dimension $D-r$, with $r$ the rational rank of the constraints. At an odd prime the probability of all pairings vanishing is at most $2^{-D+r}$. Indeed the pairings impose $D-r$ independent linear constraints on $\sigma$, using invertibility of $F$ at odd primes in the second case. Project the solution space onto independent coordinates to count sign words.

If adjoining the restricted pairing vector increases rational rank, a prime annihilating every pairing must divide a nonzero augmented minor of order $r+1$, since the reduced kernel still has dimension $D-r$. All such primes are bounded by $\exp(O((r+1)\ln d))$ by the determinant bound, with entries bounded by $d$. If rank stays unchanged the obstruction is already detected at three. Thus the union over odd primes is harmless even though the minor can depend on $\sigma$.

Write $\sigma=\mathbf1-2x$ with independent fair bits $x$. For the first kernel, divisibility of every pairing by four is impossible if some kernel vector has odd sum. Otherwise it prescribes all pairings with $x$ modulo two, with probability at most $2^{-D+r}$. For the second kernel, $\tau^\top u=0$ forces even coordinate sum, so $F^\top u$ is even. Since $8\mid q$, divisibility of all $g^\top u$ by eight requires
$$
                    x^\top(F^\top u/2)=0\bmod 2
$$
on the whole kernel. Modulo the constant vector the map $u\mapsto F^\top u/2\bmod 2$ equals $-N^\top u$. The rank on the reserve drops by at most the deletions, $r$ further dimensions from the kernel and one for constants. Thus at least $\Omega(d^{3/4}/\ln d)-O(d^{0.74})$ independent constraints remain.

The domains have $D\ge\lceil d^{0.8}\rceil-O(d^{0.74})$ and $r=O(d^{17/48})$. The failure probabilities absorb all $\exp(O(d^{0.74}\ln d))$ choices of sets, since $d^{0.74}\ln d=o(d^{3/4}/\ln d)$. With probability $1-o(1)$ the respective integer pairing ideals therefore contain two and four.

## Packing and the two witnesses

Choose disjoint $w_\nu$ from (3)–(4) by adding all earlier supports to the forbidden set $Z$, while its size stays within the bound. Put
$$
 O=I-\sum_\nu w_\nu w_\nu^\top/t,\qquad
 \alpha_\nu=w_\nu^\top g/t,\qquad y=Og=g-\sum_\nu\alpha_\nu w_\nu .
$$
The vectors have disjoint supports and squared norms $2t$, so $O$ is orthogonal. Every $\alpha_\nu$ is a multiple of $4m$ with $\sqrt d/128\le|\alpha_\nu|\le2\|g\|_\infty$. Hence $y$ is integral, congruent to $g$ modulo $m$ and has peak at most $3\|g\|_\infty$. Also $O\tau=\tau$, so the total after restoring row signs agrees with the original. The squared norm remains $d^2$.

**Degree four.** For coordinate inclusions $E_D$ define
$$
 T=OH,\quad X=[E_C,\sigma/\sqrt d,z/d],\quad
 U=[X,T^\top E_R],\quad V=TU.
$$
The support and orthogonality conditions in (3) give
$$
 T^\top E_R=H^\top E_R,\qquad TX=[H E_C,y/d,\tau/\sqrt d].
$$
Thus the [two-direction interpolation](../hs-structure/geometry.md#saturating-the-two-extra-directions) still has just two extra columns regardless of the number of reflections. Specifically $X^\top X-I$ has norm $O(\sqrt{n\ln d/d})$ by the bounds on $z,\sigma^\top z$. The cross block $E_R^\top TX$ has norm $O((a/d)^{1/4}+\sqrt{a\ln d/d})$ by the spread estimate and the peak of $y$. Outside $R$, a row of $TX$ has norm $O(\sqrt{n/d})$. Outside $C$, rows of $X$ and $T^\top E_R$ have norms $O(\sqrt{\ln d/d})$ and at most $\sqrt{a/d}$ respectively. The restricted estimates follow as in that proof using $H_{D,C}$ for $|D|\le h$ and $H_{R,J}$ for $|J|\le n$ with the same peak bounds for the extra columns. The inverse of $U^\top U$ is therefore bounded, and
$$
                 M_0=\sqrt d\,V(U^\top U)^{-1}U^\top
$$
implements (2) and the fixed strips. The interpolating correction and centered slots act from the complement of $U$ into the complement of $V$, preserving (2).

For clarity, the estimates used by that proof are uniform in $O$ subject to these frame images and bounds. Off the strips the observed row and column degrees are at most $\ell,h$, with $\ell h=\delta d$. The [joint Gram correction](../kh-sprint-2026-12-19/h1/joint_gram.md#exact-positive-covariance) in the two-direction proof gives a mean correction of operator norm $O(\sqrt{\delta d})$, free means $O(\delta^{3/4})+o(1)$ and covariance within $O(\delta)+o(1)$ of the projection on allowed centered slots. The projection error parameter is $O(\sqrt{(a+n+h+\ell)/d})=o(1)$. These suffice for the [degree-four lift through positivity](../kh-sprint-2026-12-19/h1/degree_four.md#input-from-the-degree-two-proof) by taking $\delta$ sufficiently small and then $d$ large. In particular every centered slot annihilates the prescribed directions, so all allowed multiples of (2) hold.

**Integer witness.** For each block take $p_\nu$ from the first kernel property, omitting $C_*$ and all columns probed on $\operatorname{supp} w_\nu$. This excludes at most $d^{17/48}+2t\ell<d^{0.74}$ coordinates. Set
$$
 D_0=-\sum_\nu\frac{\alpha_\nu}2 w_\nu p_\nu^\top,\qquad
 v_\nu=F^\top w_\nu-\frac{\alpha_\nu t}2 p_\nu .
$$
We have $D_0K=0$, $D_0^\top L=0$, $D_0\sigma=y-g$. Each $v_\nu$ vanishes on $C_*$ and satisfies $K^\top v_\nu=0$, $\sigma^\top v_\nu=0$ by (3), $Fz=d\tau$ and $FF^\top=dI$. Since $w_\nu^\top y=-\alpha_\nu t$, the transpose deficit is
$$
                  d\sigma-(F+D_0)^\top y=\sum_\nu\alpha_\nu v_\nu .
$$

As in the [single integer witness](../hs-structure/geometry.md#one-integer-witness-for-both-axes), split $v_\nu=\sum_j v_{\nu j}$ into integer vectors in the same kernel outside $C_*$ with supports of size $O(d^{1/24}\ln d)$. Indeed take a rational basis among the allowed columns of $[K,\sigma]^\top$, of rank $r=O(d^{1/24})$. Its lattice has index at most $(d\sqrt r)^r$ in the generated lattice by projection to a nonsingular minor. Each column added to enlarge its integer span reduces the index by a factor of at least two. Express every remaining column in the resulting $O(r\ln d)$ generators, splitting off its coefficient in $v_\nu$ as a kernel vector. The residual is supported on the generators.

For each $v_{\nu j}$ choose $u_{\nu j}$ in the second kernel on $I_0$, excluding $R_0$ and every row probed on $\operatorname{supp} v_{\nu j}$. This costs only
$$
             |R_0|+O(d^{11/16+1/24}\ln d)<d^{0.74}
$$
deletions. The larger strip $R$ could exhaust the reserve. The integer test needs only $R_0$ fixed on this axis. All reflections vanish on the reserve, so $y^\top u_{\nu j}=g^\top u_{\nu j}=4$. Thus
$$
           B'=F+D_0+\sum_{\nu,j}\frac{\alpha_\nu}4 u_{\nu j}v_{\nu j}^\top
$$
repairs the whole deficit while preserving $B'\sigma=y$, $B'K=FK$ and $(B')^\top L=F^\top L$. This proves (2). The corrections vanish on the observations, on all of $R_0,C_*$ and modulo $m$. The unchanged lines and the two identities with $K,L$ give the required Gram equations. Restoring signs finishes the two tests.

## Exponentially many proposals

Start with any $Z$ of size $\lfloor\varepsilon d/2\rfloor$. Stop the packing as soon as the new supports have union $S$ of size at least $\varepsilon d/4$. A step adds $2t=o(d)$ indices, so $|S|\le\varepsilon d/2$ for large $d$ and all exclusions were allowed. Every initial $Z$ can be avoided. A uniformly chosen such $Z$ misses any fixed such $S$ with probability at most
$$
 (1-|S|/d)^{\lfloor\varepsilon d/2\rfloor}=\exp(-\Omega(d)).
$$
A union bound forces exponentially many distinct supports. Greedily pick supports and discard those within Hamming radius $\rho d$ of each pick. Each step discards at most $2^{H_2(\rho)d}$ possibilities, so for sufficiently small fixed $\rho>0$ exponentially many picks remain. On the symmetric difference the two outputs differ by at least $\sqrt d/128$ in each coordinate. This gives Euclidean separation $\Omega(d)$, also after restoring signs.

## What a genuine realization would have to change

Let $B'$ now be any **sign** table satisfying $B'\sigma=y$ and put $D=F-B'$. We have
$$
 2\operatorname{dist}_{\rm Ham}(F,B')\ge\|D\sigma\|_1
        =\sum_\nu 2t|\alpha_\nu|\ge |S|\sqrt d/128.
$$
For the packed outputs the required distance is $\Omega(d^{3/2})$. This uses no Gram equation.

Here is the additional obstruction obtained from (4). Let $P$ project onto the span of the $w_\nu$ and put $k=2t$. In a fixed block and column, count the changed entries with $F_{ij}(w_\nu)_i=+1$ and $-1$ as $p$ and $n_-$, respectively. By (4) each count is at most $(k+10\sqrt{t\ln d})/2$. The squared norm of the change in this block is $4(p+n_-)$ and its squared projection on $w_\nu$ is $4(p-n_-)^2/k$. Since
$$
               (p-n_-)^2\le\max(p,n_-)(p+n_-),
$$
summing over the disjoint blocks and all columns gives
$$
 \|PD\|_F^2\le (1/2+O(\sqrt{\ln d/t}))\|D\|_F^2,\qquad
                         (I-P)D\sigma=0.                             \tag{5}
$$
Thus any genuine realization requires changes of squared norm $\Omega(d^{3/2})$ outside the reflection span, all cancelling exactly on $\sigma$. In particular $OF$ cannot itself serve, nor can any replacement whose changes lie wholly in this span. Diagonal signs carry (5) to the original coordinates by taking the span of $\operatorname{diag}(\tau)w_\nu$ there.

**Small example and boundary.** For $w=(1,1,-1,-1)$ a column of four plus signs is balanced against $w$. Flip the first two entries. The squared change is eight and its squared projection is four, giving equality at one half. A column equal to $w$ can instead flip all four entries and keep the whole change in the span. Its correlation is four, illustrating the need for control relative to the block size. These calculations test the projection step alone. In the [order-16 example](../hs-structure/geometry.md#small-example-and-boundary) the real reflection fails to give signs, yet the [exact replay](../hs-structure/certificates_check.py) finds a different sign table realizing the output with 44 edits. This is why excluding the displayed real matrix alone would leave the main issue open.

## Keeping only one block

Retain a single $w$ from (3)–(4). The same witness arguments hold with $2t$ changed sums. Here the elementary edit bound loses strength, and we use the [local cofactor count](../kh-sprint-2026-12-19/h1/cofactors.md#bounds) for sign Hadamards.

For a fixed sign Hadamard $B'$ within $rd$ cell changes of $F$, set $D_1=(F-B')/2$ and $M=D_1^\top D_1/d$. Then $0\preceq M\preceq I$ by the operator norm bound on each table, and $\operatorname{tr}M\le r$ by the change count. For fair $\sigma$ and an independent standard Gaussian vector $\gamma$,
$$
 \mathbb E\exp(\sigma^\top M\sigma/4)
 =\mathbb E\exp(\gamma^\top M^{1/2}\sigma/\sqrt2)
 \le\det(I-M/2)^{-1/2}\le e^{r/2}.
$$
Indeed integrate over the Gaussian first for the identity. For the inequality average over the signs using $\cosh u\le e^{u^2/2}$, then integrate in an eigenbasis of $M$ and use $-\ln(1-x/2)\le x$ for $0\le x\le1$.

Realizing **any** single block as above would give
$$
 \sigma^\top M\sigma=\|\alpha w\|^2/(4d)\ge t/(2\cdot128^2).
$$
Its probability for this $B'$ is at most $\exp(r/2-t/(8\cdot128^2))$. The cofactor bound with all $d^2$ cells available gives at most $\exp(O(r^2\ln^2(2d)))$ competing tables for $1\le r\le d$. Choose $r=c'\sqrt t/\ln(2d)$ with $c'>0$ sufficiently small. The union costs $o(1)$ probability, uniform over all later choices of observations and reflections. We may thus choose $\sigma$ satisfying this exclusion together with all previous requirements, proving the sparse distance bound at the same center.

## The remaining hitting question

For a center $A$ let $\mathcal F$ be all genuine sign Hadamards with different row sums. Let $W$ range over nonempty residual families of all survivors after fixing any set of entries to the values in $A$. Write $W_T$ for the survivors after fixing the additional addresses $T$. For nonempty $\mathcal F$ define
$$
 H(W)=\ln(1+|W|),\qquad
 \lambda(W)=\max_{T\ne\varnothing}
      \frac{H(W)-H(W_T)}{|T|},\qquad
 G=\max_W \frac{H(W)}{\lambda(W)} .
$$
The exact hitting size $\tau(A)$ satisfies
$$
 G\le \tau(A)\le G\left(1+\ln\frac{H(\mathcal F)}{\ln 2}\right).
$$
Indeed any hitting set kills every residual, giving the lower bound. At each step take a batch attaining $\lambda(W)$. Its cost is at most $G$ times the decrease in $H$ divided by the current $H$. Until the last nonempty residual, sum by integrating $1/x$ from the last positive value of $H$, at least $\ln2$, up to $H(\mathcal F)$. The final batch costs at most $G$. The overhead is $O(\ln d)$ since there are at most $2^{d^2}$ sign matrices.

This suggests looking for one family $W$ of genuine alternatives for which every batch leaves
$$
                  1+|W_T|\ge(1+|W|)^{1-|T|/G_0}
$$
for a super-near-linear $G_0$. Even for a subfamily this would force at least $G_0$ probes to hit it. The separate witnesses above give no such family. Can genuine changes with the cancellation in (5) survive all small batches, or does that cancellation force an inexpensive common set of hits?
