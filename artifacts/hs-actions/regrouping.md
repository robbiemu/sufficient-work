# Adaptive sparse compression still forces identification

The [prefix argument](compression.md) used a fixed grouping and just one input. In its example, pairing corresponding positions across the halves defeats the reduction. Here we let the grouping itself be learned, allow different overlapping supports at every output coordinate, and use **one common map for two input words**. One flat word with a prescribed half support also suffices. On variable large supports the map need only make enough progress in total. The new construction reassigns the still ambiguous positions between calls. It applies only to an intermediate guarantee. It gives no lower bound on the final HS mask.

## Statement

All access here is deterministic scalar probes with free computation between probes. Use dyadic $t$ sufficiently large and set
$$
        s=t^8,\qquad L=t^{32},\qquad B=t^{100},\qquad d=sBt.
$$
These powers give slack. Suppose a procedure works on every supplied raw order-$d$ sign Hadamard $M$ and every bank of $m=2$ flat words $\epsilon_i/\sqrt d$, $\epsilon_i\in\{\pm1\}^d$. The procedure can stop at any transcript admitting a common real linear map $T$ with

* at most $q\le gd/L$ output coordinates and at most $L$ nonzeros **per output**,
* $\|T e_j\|_2\ge\eta$ at every physical column,
* $\|T(\epsilon_i\odot M[p,:])\|_2\le\Lambda\sqrt d$ for every bank member and every row of every compatible table.

Here $g,\Lambda,1/\eta$ are at most polylogarithmic in $d$. We take $g,\Lambda\ge1$, $0<\eta\le1$. The pattern, coefficients and signs of $T$ can depend on everything read. We need no norm lower bound at the physical rows. We also need no upper bound at individual columns.

**Claim.** Depth $\widetilde O(d)$ for this problem implies $\widetilde O(t)$ depth for exact identification of arbitrary labelled sign Hadamards of order $t$. In particular this applies to reaching the first two-word rotation prefix at group size $L$ even if every pairing and initial grouping is adaptive. Conversely identification at near-linear depth at all dyadic orders supplies the maps for the parameters of that prefix by free computation. All implications are between probe costs. No charged implementation of the compressor or identification is assumed in the conclusion.

Two ingredients are used. The bank prevents a large collection of repeated coordinates from carrying information in just one outer frequency. The partitions prevent an adaptive map from consistently cancelling a change against another changing position of the same private table.

## Two words for spreading

Write $W$ for raw Walsh of order $s$. There exist **two** public sign words $a_1=\mathbf1,a_2=\sigma$ for which every real vector $v$ satisfies
$$
 \frac1{2s}\sum_{i=1}^2\sum_r\left|\sum_\ell W[r,\ell]a_{i\ell}v_\ell\right|
                      \ge\kappa\|v\|_2,\qquad \kappa\ge c(\ln s)^{-3/2}. \tag{1}
$$
Here is a direct counting proof. We have to choose $\sigma$ before $v$ is known.

Write $J=\lceil\log_2(4s)\rceil$, $a=1/(1000J^{3/2})$ and $F(v)=\|Wv\|_1/s$. If $F(v)\le a$, then $v$ is an average in expectation of signed Walsh rows scaled by $a$ and the zero vector, by $v=W^\top Wv/s$. Explicitly use row $r$ with probability $|(Wv)_r|/(as)$ and its coefficient sign, putting spare mass on zero. In particular $\|v\|_\infty\le a$.

Suppose $\|v\|_2=1$ and both $F(v),F(\sigma\odot v)\le a$. Some $r\in[1,s]$ has at least $r$ entries of $v$ with magnitude at least $b=(rJ)^{-1/2}$, or the sum of the squares in decreasing order is less than $\sum_{r=1}^s 1/(rJ)<1$. Thus $b\le a$ and $r\ge 10^6 J^2$.

Approximate each of $v,\sigma\odot v$ uniformly within $b/4$ by the mean of
$$
                         p=\lceil128(a/b)^2 J\rceil
$$
samples as above. Such a mean exists by the bounded sign tail estimate (each coordinate has range at most $2a$, giving total failure probability at most $2s\exp(-pb^2/(32a^2))<1$). Each mean has at most $(2s+1)^p$ descriptions, independent of $\sigma$.

Fix two such approximants $u,w$. On the set $|u_j|\ge 3b/4$, the true magnitude is at least $b/2$, so both approximants have the corresponding true signs. There are at least $r$ positions in this set for any successful description. Therefore the pair forces $\sigma_j=\operatorname{sgn}(u_j w_j)$ on at least $r$ **specified** positions. A uniform $\sigma$ has probability at most $2^{-r}$ of permitting this pair. For $b\le a$ we have $2p\log_2(2s+1)\le 258r/10^6$. The sum over all eligible $r$ and all pairs is less than one. Thus some $\sigma$ gives (1) with $\kappa=a/2$ by homogeneity. A public choice can even be found by exhaustive search rejecting the finitely many forced patterns, which uses no table reads.

The proof uses only a square orthogonal sign system with the indicated normalization. It gives no inexpensive uniform search algorithm for $\sigma$ in charged work.

## Putting the remaining uncertainty in common positions

Take $sB$ independent private order-$t$ sign Hadamards. The compatible set remains a product across tables, since each read below uses one private sign. A column of a table is active if two choices remain for its full vector. Compute this set by enumeration.

At the start of a pass put the tables into $s$ layers of $B$ tables each, indexed $(r,b)$. Within each table put the active columns first, with counts $h_{rb}$. Order the tables so these counts are nonincreasing in $b s+r$ using zero-based indices. Let $h_b=\max_r h_{rb}$, $H_*=\sum_b h_b$, and $V=\sum_{r,b}h_{rb}$. Use $Bt$ abstract positions $x$ with a common designated subset $X$ of size $H_*$. In each layer send $X$ bijectively to the positions $(b,j)$ with $j<h_b$, and the other positions bijectively to the rest. Call this labelling $\phi_r$. Every active position lies in $X$, and
$$
                  0\le sH_*-V\le s t.                            \tag{3}
$$
Indeed the within-batch ranges of counts sum to at most $t$. While at least half the private tables are variable, $H_*\ge B/2$.

Choose the labellings so for every $U\subseteq X$ of size at most $L$,
$$
       \sum_r\sum_b\binom{|U\cap X_{rb}|}{2}\le 3t |U|,
       \qquad X_{rb}=\{x\in X:\phi_r(x)=(b,j)\text{ for some }j\}.   \tag{4}
$$
Choose independent uniform bijections on $X$. For fixed $U$ of size $u>0$, reveal its images in order in each layer. The probability of meeting an already used $b$ in this layer at each exposure given the past is at most $u t/(H_*-u)\le 4Lt/B$. The probability that at least $3u$ exposures do so is at most $\binom{su}{3u}(4Lt/B)^{3u}$. Sum over $u$ and at most $(Bt)^u$ choices for each. Since $Bt(4esLt/(3B))^3=o(1)$ this sum is less than one. Each collision adds at most $t$ pairs. This proves (4). Integrating the level sets of any nonnegative weights $w_x$ supported on at most $L$ positions gives
$$
             \sum_{r,b}\sum_{\{x,x'\}\subset X_{rb}}
                       \min(w_x,w_{x'})\le 3t\sum_x w_x.           \tag{5}
$$

Use rows $(r,a,y)$ and columns $(x,\ell)$ and build
$$
     M[(r,a,y),(x,\ell)]=W[r,\ell]W_B[a,b] A_{rb}[y,j],
                       \qquad (b,j)=\phi_r(x).                   \tag{6}
$$
Here $A_{rb}$ are the reordered private tables and $W_B$ is raw Walsh. Rows of distinct layers are orthogonal by summing over $\ell$, and within a layer by summing over $j$ then $b$. The input word $\epsilon_i$ repeats $a_i$ from (1) on each $x$. Thus the bank is fixed independently of the observations. Each simulated probe costs one private read.

## What survives one pass?

Take any admissible common $T$ after this pass. Index its outputs by $e$. For $x\in X$ put
$$
 c_{ex}=\|(T_{e,x,\ell})_\ell\|_2,\qquad
 w_{ex}=\sum_\ell|T_{e,x,\ell}|,\qquad C_x=\sum_e c_{ex},
 \qquad f_{exri}=\sum_\ell W[r,\ell]a_{i\ell}T_{e,x,\ell}.
$$
The coordinate requirement gives $C_x\ge\eta\sqrt s$. By (1),
$$
          \sum_{e,r,i}|f_{exri}|/C_x\ge ms\kappa.                 \tag{7}
$$
We need a bound on the *total* absolute mass in the sparse map. The signed rows of $M/\sqrt d$ for one word form an orthonormal basis, so $\|T\|_F^2\le\Lambda^2 d$. There are at most $qL\le gd$ nonzero entries, giving
$$
                      \sum_{e,x} w_{ex}\le\Lambda\sqrt g\,d.      \tag{8}
$$
Discard from (7) positions $x$ occurring in more than $s t^2$ different outputs. This costs at most $gd/(s t^2)=gB/t=o(H_*)$ positions. Call the others light.

For $x\in X_{rb}$ subtract all possible interference from the same private table and keep
$$
 u_{exri}=\left(|f_{exri}|-
                 \sum_{x'\in X_{rb}\setminus\{x\}}|f_{ex'ri}|\right)_+ .
$$
The loss from replacing $|f|$ by $u$ in (7), summed over light $x$, is at most
$$
       \frac{6mt}{\eta\sqrt s}\sum_{e,x}w_{ex}
       \le \frac{6mt\Lambda\sqrt g}{\eta\sqrt s}d
       =o(ms\kappa H_*).                                        \tag{9}
$$
Indeed for one summand the loss is at most the sum over partners of $\min(w_{ex},w_{ex'})$. Apply (5) to each output, where the support restriction is needed. The last comparison uses $H_*\ge B/2$ and $t^2/\sqrt s=t^{-2}$.

For each layer let $Y_r\subseteq X$ be the positions whose columns are **still** active after the pass. For $x\in Y_r\cap X_{rb}$, some surviving pair in table $(r,b)$ differs at that column on a row $y$. Put $D$ equal to half this pair's difference. With bank word $i$ the contribution of that table to a half-difference of the compressed row at $a=0$ is
$$
           z_e=\sum_{x'\in X_{rb}}D[y,j_r(x')] f_{ex'ri},
               \qquad (b,j_r(x'))=\phi_r(x').
$$
Positions outside $X$ cannot differ. Since the selected coefficient has magnitude one, $|z_e|\ge u_{exri}$ for every $e$. For light $x$,
$$
                 \sum_e u_{exri}/C_x\le(t/\eta)\|z\|_2.            \tag{10}
$$
This uses at most $s t^2$ nonzero entries in the sum and $C_x\ge\eta\sqrt s$.

At fixed $r,i,y$, maximize $\|z\|$ over surviving pairs independently for each $b$, with zero allowed. Every signed sum of the maximizing vectors has norm at most $\Lambda\sqrt d$ by the two opposite corners of the Cartesian product. As in the [fixed-group proof](compression.md#proof), test against independent signs divided by $\sqrt q$ and orient each vector to add absolute projections. The expected absolute projection is at least $\|z\|/\sqrt{3q}$ by the second and fourth moments. Thus the sum over $b$ of the maxima is at most $\Lambda\sqrt{3qd}$. Each $b$ accounts for at most $t$ positions, and any of $t$ rows can witness a change. Summing (10) gives
$$
    \sum_{r,i}\ \sum_{\substack{x\in Y_r\\ x\ \mathrm{light}}}
                 \sum_e u_{exri}/C_x
        \le ms\,\frac{t^3}{\eta}\Lambda\sqrt{3qd}
        =o(ms\kappa H_*),                                        \tag{11}
$$
since $s t^4/\sqrt L=t^{-4}$.

By (7), (9) and (11), at least $ms\kappa H_*/2$ of the normalized absolute mass must be outside the surviving positions. If $x$ is outside $Y_r$ in $d_x$ layers, this mass at $x$ is at most $m\sqrt{s d_x}$. Indeed $\sum_r f_{exri}^2=s c_{ex}^2$ by orthogonality, and $\sum_e c_{ex}/C_x=1$. Cauchy–Schwarz over $x$ gives
$$
                         \sum_x d_x\ge \kappa^2 sH_*/4.           \tag{12}
$$
Subtract the initially inactive positions in (3). At least $\kappa^2 V/8$ active columns have ceased to vary for large $t$. The column values need only be forced by the transcript. Recovering them by enumeration has no charged-time guarantee.

## Identification and relevance to HS

Rebuild (6) with the remaining active columns after each pass. All observed private signs stay in force. While at least half the tables are variable we have $V\ge sB/2$, so starting at $sBt$ at most $O(\kappa^{-2}\log(2t))$ calls are needed to identify half the tables.

Let $D(t)$ be optimal deterministic scalar identification depth at order $t$ and $P(d)$ the maximum compressor depth. Answer each new probe to decrease the optimal remaining identification depth in its private table by at most one, as permitted by the decision tree recurrence. At least $sB/2$ private depths have fallen from $D(t)$ to zero. Therefore
$$
           D(t)\le O\big(\kappa^{-2}\log(2t)P(d)/(sB)\big).
$$
This proves the claim. In particular the power enlargement does not appear as a polynomial overhead in the final bound.

At the first iteration of the [rotation construction](../kh-sprint-2026-12-19/h1/contrast.md#a-finite-list-of-directions-with-preserved-second-moments) use the same flat bank. The initial physical tests are the modulated rows divided by $\sqrt d$ and scaled up to sign by $\sqrt d\,\tanh(\lambda/\sqrt d)/C$, bounded away from zero. Coordinate tests are present. After reducing to $g$ outputs per $L$ inputs, the length invariant gives precisely the two required estimates with $\eta=1/2$ and constant $\Lambda$ for large widths. The rank $g$ there is a power of two and polylogarithmic, so this stage exists. Group identities need not be fixed in advance. Even sparse maps with overlapping supports qualify if they meet the displayed bounds. Conversely a known table admits such maps by running that construction, using exact evaluations with free computation.

## One word and cumulative progress

There are two further versions. Both keep the sparsity, output count and deterministic transcript requirements. They ask for only one input. The direction of implication is from a cheap procedure for the indicated inputs at the large orders to cheap identification at the smaller orders.

**A single fixed half.** Take any one prescribed set of $d/2$ columns with equal positive entries there and zero elsewhere. Require $\|Te_j\|\ge\eta$ only on that support. For each compatible $M$ require the upper bound $\Lambda\sqrt d$ on the compressed physical rows restricted to the support, before normalizing the input. Equivalently take $T$ zero outside the support.

From the two words of (1), fix $E$ of size $s/2$ inside the larger sign class of $\sigma$. On words supported on $E$, $F(\sigma\odot v)=F(v)$. Therefore
$$
          F(v)\ge\kappa\|v\|_2 \qquad(\operatorname{supp}v\subseteq E). \tag{2}
$$
Place the fixed input support at $(x,\ell)$ with $\ell\in E$ by a public column permutation of (6). The same proof works with the single word $a_1=\mathbf1$, all other columns of $T$ zero. We have $C_x\ge\eta\sqrt{s/2}$ and use (2) for (7). In (8) use $T M^\top$ on the full rows with the off-support coefficients already zero. The estimates change only by absolute constants. At the corresponding first rotation step the scalar factor for the nonzero positions is now $\sqrt d\,\tanh(\lambda\sqrt{2/d})/C$. Its positive lower bound and the coordinate tests still suffice.

**An arbitrary large support, with progress measured in total.** For every prescribed support $S$ with $d/(4t)\le |S|\le d/2$, require $T$ zero elsewhere and replace the coordinate lower bounds by
$$
           \sum_{j\in S}\min(1,\|T e_j\|_2^2)\ge\eta^2 |S|.       \tag{13}
$$
The upper bound stays $\Lambda\sqrt d$ on every physical row. The stronger bound $\Lambda\sqrt{|S|}$ works too. No individual coordinate must move. The cap counts contributions to progress only. It does not restrict large entries of the map.

In each pass use $S=X\times E$, which is in range since $B/2\le H_*\le Bt$. At least $\eta^2 H_*/2$ positions $x\in X$ have their inner sum in (13) at least $\eta^2 s/4$, since each contributes at most $s/2$. Use just those positions in (7), with $C_x\ge\eta\sqrt s/2$. We still lose only $gB/t=o(\eta^2 H_*)$ to the incidence cutoff. Both (9) and (11) are $o(ms\kappa\eta^2 H_*)$ with the changed constant since $\eta^{-1}$ is polylogarithmic. Thus the mass outside the survivors is at least $ms\kappa\eta^2 H_*/4$. The same Cauchy–Schwarz estimate gives
$$
                   \sum_x d_x\ge\kappa^2\eta^4 sH_*/16 .
$$
The $st$ extra slots are negligible. Even after allowing arbitrary inactive coordinates in $T$, the number of passes is still polylogarithmic.

For example suppose a procedure at a common transcript can select at most $gd/L$ **disjoint** partial directions in the unit box on this support, each supported on at most $L$ positions. Suppose their total squared length is at least $\eta^2 |S|$ and the sum of squares of their raw responses at each physical row is at most $\Lambda^2 d$. Stacking the directions gives exactly such a $T$. One way to meet the latter requirement is to keep each peak within $\Lambda$ times the square root of its support size. The bound on the sum of squares allows more variation. For overlapping directions (13) prevents counting progress on one position repeatedly. Without the cap, concentrating all the energy on a single coordinate of magnitude $\sqrt{|S|}$ would work without reading anything.

### Choice of intermediate scale

Any fixed exponent $0<\beta<1$ works in place of $32/109$ for the support scale. Keep $s=t^8$, put $B=t^{b_0}$ for an integer
$$
 b_0>\max\{24/\beta-9,\ (10+9\beta)/(1-\beta)\}
$$
and take $L=2^{\lfloor\beta\log_2 d\rfloor}=\Theta(t^\ell)$ with $\ell=\beta(b_0+9)$. In the collision proof take an integer $c_*>\max\{1,(b_0+1)/(b_0-\ell-9)\}$ in place of three. The union factor is then $O(t^{b_0+1-c_*(b_0-\ell-9)})=o(1)$. Replace three in (4) and (5) by $c_*$ and six in (9) by $2c_*$. The factor in (11) becomes $O(t^{12-\ell/2})$ before logarithms. All polynomial inequalities still have strict slack. The same reasoning works for the cap $\lfloor d^\beta\rfloor$, absorbing a factor two in $g$ if the actual rotation uses the dyadic scale. Taking $b_0$ large also lets the supports in (13) have size at least $d^{1-\epsilon}$ for any fixed $\epsilon>0$.

## Small cases and boundary

At $s=4$ the vector $(1,1,1,1)$ has only one nonzero Walsh response. Modulation by $(1,1,1,-1)$ gives four responses of magnitude two. This pair has $\kappa=1/\sqrt2$. Indeed $Q=W\operatorname{diag}(\sigma) W^\top/4$ has entries of magnitude $1/2$, so for $u=Wv/2$ we have $\|u\|^2=\langle Qu,Qu\rangle\le\|u\|_1\|Qu\|_1/2$. The arithmetic and geometric means give the claim, attained on $(1,0,1,0)$. For the accounting in (3), counts $4,3,2,2,1,0,0,0$ at $s=4$ give $H_*=5,V=12$ and eight extra slots.

A **single fully supported flat input** allows a shortcut on the structured promise (6). Its signs can be undone. Assign each $x$ a layer $\rho(x)$ with $Bt/s$ positions per layer. Sum its $s$ copies using Walsh row $\rho(x)$. Each physical column maps to a signed unit coordinate. Each physical row at layer $r$ maps to entries $s W_B[a,b] A_{rb}[y,j]$ on the positions assigned to $r$, zero elsewhere. Its squared length is $d$. The needed entries are determined in $Bt(t+\log_2 B)$ reads. At each $x$, read $\ell=0,r=\rho(x),a=0$ for all $y$, then $y=0$ on each unit-bit address $a$ to learn $b$. The compressed rows are now known under the promise. Compress them again on groups of size $L/s$ by one sign row per group. Independent random signs attain peak within $\sqrt{2\ln(4d^2)}$ times each group's row norm simultaneously by the sign tail bound and a union bound. Use free search. The composition has $d/L$ outputs, support $L$, unit column norms and a polylogarithmic $\Lambda$. This explains why we used either a second word or a support restriction. This shortcut need only work on the structured completions, with the displayed coordinates public. It supplies no general one-word algorithm.

The result concerns an intermediate guarantee. A single dense direction or final mask can avoid the hypotheses. A lower bound excluding near-linear identification in probes would exclude this compression strategy and would leave unrestricted HS open. Can one choose a long dense direction directly from a few observed actions without such a stage?
