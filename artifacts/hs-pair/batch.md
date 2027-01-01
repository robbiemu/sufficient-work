# One simultaneous signing batch on square grids

Use $d=t^2$, $t$ dyadic, $\lambda=\sqrt{2\ln(4d)}$. A deterministic algorithm must sign one flat input, so a raw sign mask $f$ must satisfy $\|Mf\|_\infty\le t\lambda$. Arbitrary computation between receiving the public data and issuing the batch, and after receiving the answers, is free. Every address must be fixed before any answer to the batch.

Even on the [square grid](grid.md) with both axes hidden, this needs super-near-linear scalar access. The lower bounds hold **even given** the full contents of $t/q$ positions of one row group and a partition of the physical columns into bins of $q$ whole true blocks. There are dyadic choices with

| $q$ | Necessary batch size |
| --- | --- |
| $\Theta(\lambda)$ | $d\,2^{\Omega(\sqrt{\log d})}$ |
| $\Theta(\lambda\log^6 d)$ | $\widetilde\Omega(d^{11/10})$ |

All $2t$ displayed factors can be required to be inequivalent to Walsh under signed permutations. The examples themselves have other structure that allows near-linear deterministic **adaptive** recovery. This is a barrier to a fixed batch, leaving the unrestricted adaptive question open.

We use the [flat concentration argument](../hs-safe/flat.md). Two points need attention. A rectangular pilot wider than $t$ must admit a **square** grid even after the modification selected against the returned word. To bring that width within a constant factor of $t\lambda$, we also use a family of quadratic labels with a constant probability of detecting every incorrect label by an affine test.

## A row of large correlation away from the measured labels

Let $n=2^\ell$. Take $S\subset\mathbb F_2^\ell$ containing zero, with no sum of two, four or six distinct elements equal to zero. Suppose a distribution on affine flats disjoint from $S$ covers each point of its complement with probability at least $p$. Empty tests are harmless. Require the nonempty flats to have at least $q$ points.

For each sign word $f$ of length $n$, there is a sign Hadamard $H$ agreeing with Walsh on $S$ with
$$
                     \|Hf\|_\infty\ge pn/1024.
$$
It is either Walsh or Walsh with all rows on one such flat $v+V$ multiplied pointwise by one sign word.

Indeed if a normalized Walsh coefficient has magnitude at least $1/2$ keep Walsh. Otherwise the squared Fourier mass outside $S$ is at least $1/1024$ by the [fourth and sixth moment estimate](../hs-transcripts/saturated.md#a-different-set-of-characters), (3) at $\delta=1/2$. For a direct check, write $P$ for the projection to $S$ and $e=1-\mathbb E P^2$. Only paired multiplicities survive, so $\mathbb E P^4=3(1-e)^2-2\sum_{S}\widehat f^4\ge 5/2-6e$ and $\mathbb E P^6\le15$. Factoring $P^4-f^4$ and using Cauchy gives $|\mathbb E P^4-1|\le 8\sqrt e$, incompatible with $e<1/1024$.

Averaging gives a flat with mass at least $p/1024$. Its projection of $f$ is $\chi_v g$, where $g$ is the average of $\chi_v f$ on cosets of $V^\perp$. Multiply all rows of the flat by $\operatorname{sign}g$, taking positive at zero. The multiplier has spectrum in $V$, keeping all those rows in their old span and preserving orthogonality. Since $|g|\le1$, row $v$ has normalized correlation $\mathbb E|g|\ge\mathbb E g^2\ge p/1024$.

### Constant coverage

For $m=\lfloor\sqrt\ell\rfloor$ take the graph
$$
             (x,(x_i x_j)_{i<j},0,\ldots,0),\qquad x\in\mathbb F_2^m .
$$
If $r=2,4,6$ distinct labels sum to zero, the $r$ by $(1+m)$ matrix with rows $(1,x)$ has pairwise orthogonal columns including each column with itself. Thus its row rank is at most $r/2$. Since the first bit of every row is one, this permits at most $2^{r/2-1}<r$ distinct rows, impossible.

Use a fair choice of two tests. In the first, require a random linear form of the padding to be one. In the second, let $Z$ be the symmetric binary matrix with diagonal $x$ and upper entries given by the alleged quadratic labels. Take independent uniform $a,b\in\mathbb F_2^m$ and bits $u,v$. Require
$$
               a^\top x=u,\qquad b^\top x=v,\qquad a^\top Z b=uv+1.
$$
These are three affine conditions on the supplied label and they never hold on the graph. If $Z-xx^\top\ne0$, its pairing against $a,b$ is one with probability at least $1/4$, by exposing the two vectors in succession. The correct two bits then cost probability $1/4$. Thus $p=1/32$ works, and every nonempty flat has at least $n/8$ points. The pool size is $2^{\lfloor\sqrt\ell\rfloor}$.

### Larger pool

Alternatively use the [finite-field product graph](../hs-safe/flat.md#a-large-set-with-cheap-tests-for-exclusion). It contains zero, has size $n^{1/5}/\ell^{O(1)}$ or larger, and has the same six-term property. Uniform choice from its covering flats gives $p\ge\ell^{-6}$. Each nonempty flat has codimension at most $2\lceil\log_2\ell\rceil+1$ because a gate test specifies the two inputs and one output bit.

## Embed after seeing the batch

Set $c=16$, $T=t/c$, $n=qT$, $B=T/q$, with $q$ a power of two. In the first case take the least such power exceeding $2^{15} c\lambda$, in the second the least exceeding $1024 c\lambda(\log_2 d)^6$. For sufficiently large orders $q$ divides $T$, all needed flats have at least $q$ points, and $pn/1024>t\lambda$.

The core has order $T^2=Bn$. Its physical rows are in hidden order $(a,u)\in[B]\times[n]$ and columns in public order $(b,j)\in[B]\times[n]$. Use binary indices and
$$
                    A[(a,u),(b,j)]=W_B[a,b]H_b[u,j],
$$
where $W$ denotes raw Walsh. The supplied table is $M=A\otimes D\otimes D$ for a fixed public non-Walsh sign Hadamard $D$ of order $c$. Denote the extra row indices by $r,s$ and column indices by $x,y$. Supply the column bins at fixed $(b,x)$ and all rows at $u=0,s=0$, in fixed known positions with all $a,r$. The tensor indices and the correspondence between the copies of each core row are public. The corresponding $u=0$ rows at other $s$ are then also known. Their answers use ordinary Walsh in the core.

Each batch query sees one core entry times known signs. If there are at most $B^2(|S|-1)$ queries, some $b_*$ sees at most $B(|S|-1)$ of them. Assign all core rows queried at $b_*$ other than the fixed hint rows injectively to slots with $u\in S\setminus\{0\}$. Complete the row labeling arbitrarily and answer using ordinary Walsh for every $H_b$.

After receiving the returned word, restrict it to $(b_*,j,0,0)$ as $j$ varies. Use the preceding completion for $H_{b_*}$ on this word. This preserves every answer including all advice. For fixed $u$, average the full raw response over $a,r,s$ against $W_B[a,b_*]D[r,0]D[s,0]$. By orthogonality this isolates the corresponding response of $H_{b_*}$ on the restricted word. An average with sign multipliers cannot increase maximum magnitude. Thus some output exceeds $t\lambda$. Since $B^2=d/(c^2q^2)$, the two stated lower bounds follow.

## Why this is a square grid

In the modified case take any subspace $Z\le V$ of size $q$ in the row frequency space. In the ordinary case take any such $Z$. Use the square row groups indexed by $(u+Z,s)$ and column groups by $(b,j+Z^\perp,x)$. Each group has $t$ positions. The given bins each comprise $q$ column groups, and the $Bc=t/q$ supplied rows are all in the same row group.

Write $u=u_0+z$, $j=j_0+w$ using fixed linear complements and $z\in Z$, $w\in Z^\perp$. The ordinary inner sign is $(-1)^{z\cdot j_0+u_0\cdot j}$. Membership of $u$ in the modified flat depends only on $u_0$. The modifying sign therefore depends on $u_0,b,j$ alone. On every indicated rectangle the dependence on the row position $(a,z,r)$ is exactly
$$
                         W_B[a,b](-1)^{z\cdot j_0}D[r,x].
$$
Everything else depends on the group names and the column position $(w,y)$. Thus each rectangle is rank one. The outer factors are Walsh tensored with $D$ and the inner factors have form $Q\otimes D$. They are Hadamards by summing row or column inner products within a group of the full Hadamard.

For an explicit $D$ take $W_{16}$ and change signs at $i<4$, $j\bmod4=0$. Across the switched and unswitched row sets the old inner product on those columns alone is zero by summing over the high two column bits. Hence this preserves orthogonality. Rows $4,8,12$ multiply to the constant row, absent even projectively in $D$. Closure under triple products up to sign is invariant under signed permutations and holds for Walsh. Fixing one row in the other tensor factor transfers the failure to every displayed factor.

The same family permits near-linear adaptive recovery. In the core, relative to a row permutation of Walsh the extra binary term is the product of the indicator of one row flat (with arbitrary $a$) and a bit on the columns supported at $b_*$. Dephased binary rank is at most $\log_2(T^2)+1$. Read the core via the fixed tensor coordinates and use the [adaptive low-rank procedure](../kh-sprint-2026-12-19/h1/rank2.md). The recovered Walsh embedding and two constant factors give a near-linear circuit and hence [charged signing](../kh-sprint-2026-12-19/h1/circuit.md). This also shows why the batch obstruction cannot be applied after arbitrary earlier scalar queries.

## A small boundary

For $m=2$ the illegal label $(x_1,x_2,z)=(1,1,0)$ fails the product constraint. Taking $a=(1,0)$, $b=(0,1)$, $u=v=1$ isolates it by three affine equations. The modification proof needs enough free dimensions to choose $Z$. When $q=1$, the public bins are already full blocks and the public rows a whole group. In that case a single batch can read a representative row on each block if given the matching, and in any event each isolated inner response is at most $t$, too small for this lower bound.

## A stronger bound if the output must be a full pilot

For a different task, **without** the advice, even producing one whole group belonging to *some* compatible square-grid presentation needs $\Omega(t^3\ln t)$ deterministic scalar probes in one batch. The algorithm may choose the axis. This statement concerns pilot discovery alone. The examples here may have Walsh factors.

First, any batch of at most $t^3\ln(t)/16$ probes misses a rectangle of $2t$ rows by $2t$ columns for sufficiently large $t$. At least $d/2$ columns have degree at most $t\ln(t)/8$. For a uniformly random $2t$-subset of rows, each such column is missed with probability at least
$$
 \left(1-\frac{t\ln(t)}{8(d-2t)}\right)^{2t}\ge t^{-3/4}
$$
eventually, using $\ln(1-x)\ge-2x$ for small $x$. Thus the expected number missed exceeds $2t$.

Work on $\mathbb F_2^{2\log_2 t}$ with the Walsh pairing. Choose two different coordinate subspaces $U_1,U_2$ of size $t$ meeting in size $t/2$. Relabel the baseline Walsh rows so $U_1\cup U_2$ falls in the empty rows and the columns so $U_1^\perp\cup U_2^\perp$ falls in the empty columns. Besides the baseline, either single change of sign on $U_i\times U_i^\perp$ remains possible. These are square grids in the corresponding coset partitions, since flipping a whole rectangle changes only one interstage sign.

Any baseline row group $R$ of a compatible grid is an affine translate of an $r=\log_2 t$ dimensional subspace $A$. Indeed the number of projective signatures on $R$ is two to the dimension of its difference span, is at most $t$ by the grid, and is at least $t$ since $|R|=t$. The column groups are then forced to be the cosets of $A^\perp$. The same argument on any such column group forces all the row groups to be the cosets of $A$.

Suppose this $R$ is still a group after switching $U\times U^\perp$ for one of the two choices of $U$. If $A\cap U$ is nontrivial, some coset $D$ of $A^\perp$ misses $U^\perp$, since $A^\perp+U^\perp=(A\cap U)^\perp$ is proper. The $t$ columns of $D$ agree projectively on $R$ and must be a whole group. Indeed two different column groups have orthogonal signatures on a whole row group. The unchanged $D$ forces the baseline row partition, and the unchanged row group given by any coset of $A$ missing $U$ then forces the baseline column partition. Such a row coset exists since $A+U$ is proper. For the switch to preserve rank one on every cell of these partitions, either $U$ must be a union of row groups or $U^\perp$ must be a union of column groups. Otherwise taking a pair straddling each boundary inside one group gives a rectangle with negative sign product. Either possibility forces $A=U$.

If $A\cap U=\{0\}$, the switch changes entries on just one position of $R$. Different baseline signatures have projective distance $t/2$ on $R$, so none can merge when $t>4$. But each coset of $A^\perp$ meets $U^\perp$ in exactly one column. Thus every old class splits, impossible. By transposition any common column pilot must likewise have direction $U^\perp$. No group on either axis works on all three indistinguishable tables.

The [finite replay](nohint.py) also checks the order-16 factor and the quadratic labels at $m=3$ with one padding bit, obtaining minimum test probability $3/64$. With seed 203481 it verifies orthogonality and every square-grid rectangle on 12 order-64 core completions with $q=2$. On an order-64 Walsh baseline it checks all 11,160 affine row pilots of size eight. Only the eight parallel to the switched row set survive a single square switch. These are identity checks, leaving the asymptotic batch lower bounds to the arguments above.
