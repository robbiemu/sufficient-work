# How much alignment does copying actually require?

[One flat input](finish.md) can be signed by copying one row from each arbitrary inner table in an aligned layout. [Invariant column Grams](commute.md) also permit this with no alignment when the blocks are sufficiently small. Here is a transition in the size of the blocks with **no change of input**. It concerns copies and sparse local spectra. We do not require general HS algorithms to use either.

Use a dyadic order $d=Bn$, with $B=nL$, $1\le L\le\operatorname{polylog} n$ dyadic. On one flat input sharp HS asks for
$$
                      \|Ms/\sqrt d\|_\infty\le\lambda=\sqrt{2\ln(4d)}.
$$
Take $B$ column blocks of size $n$. In each, a physical row consists of one row of an arbitrary private raw sign Hadamard $F_b$ with a possible overall sign.
$$
                  M[r,(b,j)]=\sigma_b(r)F_b[\ell_b(r),j].
$$
Assume $M$ is a raw sign Hadamard. Every private label occurs exactly $B$ times by the column Gram on this block. The signs and label maps may be completely unaligned across blocks. We give them to the algorithm, or equivalently give the partitions and orientation signs, absorbing any common sign per class in the private rows. On a sign word $s$, write $x_b=F_b s_b/n$. Then $\|x_b\|_2=1$. One nonzero means exactly a signed row copy.

* For **every** such layout and arbitrary inner tables, if $L\ge C\ln n$, a single batch of $d$ probes suffices to produce a sharp final mask by copies, with computation between and after reads free.
* At $L\le c\ln n$, some layouts defeat **every** choice of copies. More generally if $K\ge1$ and $K L\le c\ln n$, there are layouts, valid for all private tables simultaneously, where sharp signing requires $\sum_b|\operatorname{supp}x_b|>KB$. Furthermore any word at or below that support budget has Hamming distance at least
$$
                  d\exp\{-O(\sqrt{K L\ln n}\,\ln(2+\sqrt{\ln n/(K L)}))\}
$$
  from every passing mask. For $KL=o(\ln n)$ this is $d^{1-o(1)}$. The upper and lower constants $C,c$ are different.
* If the private rows can be grouped into packets of $k$ admitting a signed sum of constant magnitude $\sqrt k$, with the grouping supplied, the positive result takes $kd$ probes at $kL\ge C\ln n$, for $k$ polylogarithmic. This matches the sparse threshold in order on Walsh private tables, where such a packet exists for every power of four $k$ dividing $n$. The obstruction holds even if the entire table is known. The upper bounds charge probes, **not** the search time.

## One batch, followed by a choice of signs

Allow $m\le n$ known flat inputs whose relative signs are constant within each column block. The simultaneous target is $\lambda_m=\sqrt{2\ln(4md)}$. Absorb the first input into the returned mask. Use $k=1$ for unrestricted private tables. Pick in each block one uniform packet independently. Its rows will contribute $k$ nonzeros of absolute value $1/\sqrt k$ in $x_b$. Indeed if their signed sum has all magnitudes $\sqrt k$, dividing that sum by $\sqrt k$ gives the required sign word by orthogonality. For Walsh packets fix all but an even number of low index bits. Tensor the four signs $(1,1,1,-1)$ on consecutive pairs of those bits, giving absolute transform $\sqrt k$.

For each physical row the number of contributions is binomial with mean $\mu=Bk/n=kL$ since the private label lies in one packet. For $\mu\ge C\ln n$ a deterministic choice with at most $5\mu/4$ contributions everywhere exists. Indeed the exponential moment at $\ln(5/4)$ bounds each failure probability by $(e^{1/4}/(5/4)^{5/4})^\mu$, enough to union over $d$. Choose such a list by enumeration. Read the chosen rows in one batch, using physical representatives. Find the required signs inside each packet. One overall sign per block is still free.

Under independent fair block signs each of the $md$ tests is a sum with coefficient magnitude $1/\sqrt\mu$ on the contributing blocks, so its failure probability is at most $p=2(4md)^{-4/5}$. Each test shares signs with at most
$$
                         \Delta=\lceil 5\mu/4\rceil\,mBk
$$
other tests since a packet touches only $Bk$ rows. Here $p(\Delta+1)=o(1)$ using $m\le n$ and polylogarithmic $k,L$. Thus some list of signs passes simultaneously. For a short proof, let $u=1/(\Delta+1)$, so $p\le u(1-u)^\Delta$. Conditional on avoiding any list of other failures, the probability of the given failure is at most $u$ by induction on list size. Condition first on avoiding its nonneighbors, which use disjoint variables from this test, then divide by the conditional probability of avoiding its at most $\Delta$ neighbors, at least $(1-u)^\Delta$ by the shorter-list assertions. This also proves positivity of avoiding the whole list by the chain rule. Search over the remaining signs uses no probes.

## A layout with unavoidable collisions

Factor $B=GH$ with $G$ the next dyadic at least $(\ln n)^4$. Write $b=(g,h)$ and the physical row as $(a,p)$, $a$ of length $G$, $p$ of length $N=nH$. For each $g$ independently permute the $N$ positions by $p\mapsto(y_g(p),u_g(p))$, of lengths $n,H$. Also take independent fair signs $\sigma_g(p)$. Use raw Walsh matrices $W$ in
$$
 M[(a,p),(g,h,j)]
     = W_G[a,g]\sigma_g(p) W_H[u_g(p),h] F_{gh}[y_g(p),j].             \tag{1}
$$
Summing first over $a$ in the column Gram, then over $u,y$ proves orthogonality. With identical permutations and no sign changes this is the aligned layout. The normalized response has the form
$$
 Z(a,p)=\frac1{\sqrt L}\sum_g W_G[a,g]\sigma_g(p)w_g(y_g(p),u_g(p)),
 \qquad
 w_g(y,u)=\sum_h W_H[u,h]x_{gh}(y).                                   \tag{2}
$$
The following proof chooses the layout before seeing any private tables.

Fix any unit vectors $x_{gh}$ with entries in $[-1,1]\cap n^{-1}\mathbb Z$ and total support at most $KB$. By Parseval and the support bound
$$
 \sum_{g,y,u} w_g(y,u)^2=GH^2,\qquad
 \sum_{g,y,u}1_{w_g(y,u)\ne0}\le KGH^2,\qquad
 \sum_{y,u} w_g(y,u)^2=H^2 .
$$
Let $P=\lambda\sqrt L$. If more than $1/4$ of the energy is on entries with $|w_g|>2P$, the squared distance from $Z$ to the box $[-\lambda,\lambda]^d$ is at least $d/16$. In fact inverting the $a$ transform of any point in the box gives magnitudes at most $P$. The inverse, with signs and permutations undone, scales squared norms by $L/G$, and $GH^2\cdot G/L=d$.

Otherwise the band $[1/(2\sqrt K),2P]$ contains at least half the energy. Use levels $u_j=2^j/(2\sqrt K)$ for $j\ge0$. Let $p_{gj}$ be the fraction of sites in group $g$ with
$$
                 u_j\le |w_g|<2u_j,\qquad |w_g|\le2P.
$$
For some $j$ with $2^j\le4P\sqrt K$,
$$
 \mu_j:=\sum_g p_{gj}\ge KL\,2^{-3j}/8,\qquad
           p_{gj}\le 4KL\,2^{-2j}/G .                               \tag{3}
$$
Indeed failure of the first inequality on all bands would bound their total energy divided by $N$ by $\sum_j 4u_j^2 KL\,2^{-3j}/8=L/4$, while it is at least $L/2$. The second is the per-group energy bound.

Fix that band. We seek $k_*=\lceil 2P/u_j\rceil$ or more groups landing in it at the same $p$. Write $V=\lambda\sqrt{K L}$, so $k_*\le 8V 2^{-j}$. By (3) the maximum $p_{gj}$ is at most $\mu_j/(2k_*)$ for large $n$ since $G\gg V$. First replace the hit indicators by independent Bernoulli variables across **all** $g,p$ with the specified means. At each $p$, greedily pack $k_*$ disjoint sets of groups, each with total success mean at least $\mu_j/(2k_*)$ and at most $\mu_j/k_*$. Each set contains a hit with probability at least $1-e^{-\mu_j/(2k_*)}$. Thus the probability of $k_*$ hits is at least
$$
      \left(c_0\min(1,\mu_j/k_*)\right)^{k_*}
       \ge \exp\{-C_0 V\ln(2+\lambda/\sqrt{KL})\}=:\theta             \tag{4}
$$
for absolute constants $c_0,C_0>0$. To see the last bound, $k_*/\mu_j\le64(\lambda/\sqrt{KL})2^{2j}$ and $(1+j)2^{-j}$ is bounded.

By the exponential bound for independent indicators, fewer than $N\theta/2$ such positions has probability at most $\exp(-N\theta/8)$. To restore the permutations, condition on each group having exactly $Np_{gj}$ hits. This costs a factor at most $(N+1)^G$, since the integer mean is a mode of each binomial, and the resulting sets are independent uniform subsets as required.

Condition on the full permutations. At each successful position $p$, choose the first $k_*$ hitting groups. For a fixed $a$, the independent signs make all those terms positive and the remaining sum nonnegative with probability at least $2^{-k_*-1}$. Then $Z(a,p)\ge 2\lambda$. These events are independent across $p$ for fixed $a$. Apply the same lower-tail bound and union over the $G$ choices of $a$. Increasing an absolute constant, write
$$
              \theta_*=\exp\{-C_* V\ln(2+\lambda/\sqrt{K L})\}.
$$
With probability at least $1-(N+1)^G\exp(-N\theta/8)-G\exp(-N\theta_*)$, at least $d\theta_*$ coordinates reach $2\lambda$. This uses $k_*=O(V)$ and $\theta_*\le\theta\,2^{-k_*-1}/16$.

Take the absolute constant $c$ in $KL\le c\ln n$ small enough that $\theta_*\ge n^{-1/4}$. This is possible since $\lambda=O(\sqrt{\ln n})$ and $\sqrt x\ln(2+1/\sqrt x)\to0$ as $x\to0$. There are at most $\exp(O(KB\ln d))=\exp(O(n\ln^2 n))$ sparse arrays, counting containing positions and the $2n+1$ possible numerators. Since $N=n^2 L/G$, even the union of the failure probabilities over **all** arrays tends to zero. Fix such a layout.

In either case the squared distance to the box is at least $d\theta_*/16$. Changing $h$ signs changes the squared Euclidean distance between normalized responses by exactly $4h$, by orthogonality. This proves the asserted Hamming bound.

## A cycle at order sixteen

Take $n=B=4$, $G=H=2$, every $F$ Walsh and every $\sigma$ positive. In group zero the four pairs of consecutive positions start at $0,2,4,6$. In group one shift the pairs around the eight-cycle by one. Each pair corresponds to one $y$ and has $u=0,1$. If the two blocks in a group copy the same row, one intermediate magnitude is two, precluding peak one by inversion in $a$. If they copy distinct rows, each group activates two pairs. To have peak one, the groups must never meet. Since their supports would partition the cycle, one support would have to be a union of pairs in **both** partitions. The cycle is connected, ruling out a proper nonempty union.

In the [exhaustive check](scramble.py), the minimum normalized peak among 4,096 copies goes from one to two after this change. Trying all 65,536 masks gives peak one in both layouts. In the shifted layout, repeating $(1,1,1,-1)$ works. Its inner image divided by four is the same word divided by two, distributing the mass across **four** rows. This small case separates optimum peaks. At this order peak two still meets HS. It takes the large-order proof to force failure at the HS threshold.

A common output alignment is therefore substantive even when all placements and partial Grams are public. At $L=1$ a fixed number of Walsh rows per block, even **on average**, is insufficient. Allowing order $\log n$ per block suffices with free search on the specified Walsh packets. The argument does not show such packets always exist or that the general cost of implementing the search is small.
