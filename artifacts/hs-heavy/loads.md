# One word on many noisy panels and many real inputs

The [graph method](dirty.md) permits one real modulation per panel. Its pairing step uses two incidences per physical site. Here we treat **every combination** of a polylogarithmic number of panels and real inputs, including when the inferred partitions disagree everywhere. The algorithm uses each group's member list without learning its common column.

Take the [shared splitter](dirty.md) hypotheses independently in each panel, using joint upper bounds $P,w$, and $n=r^2$. Suppose we have $b$ panels $A_l$ and $m_0$ prescribed vectors $x_i$ with $\|x_i\|_\infty\le 1$. Let $b,m_0,1/\eta$ be polylogarithmic with $0<\eta\le1$. In deterministic $\widetilde O(n)$ **total** work in the [exact-real model](../kh-sprint-2026-12-19/h1/scan.md#statement), with all scalar reads charged and no products granted, one can find one sign $z$ satisfying for all $l,i$
$$
              \frac{\|A_l(x_i\odot z)\|}{\sqrt n}
               \le\eta\sqrt r+\frac{(2R+10)w}{\sqrt r}.                   \tag{1}
$$
Using $\eta=1/4$ meets the two-set goal for flat inputs. Scaling handles arbitrary real amplitudes with the right side multiplied by the input's maximum absolute value. This is an absolute bound on the energy of selected rows. It may be weak for sparse inputs, and gives no sharp peak guarantee over all rows.

## A public sparse matrix

Suppose a **known** matrix $M$ supplied by a list of its nonzero entries has $n$ columns, at most $rL$ rows, at most $L$ nonzeros per column and $rL$ per row, and entry magnitudes at most one. Let $L\ge1$ and $0<\delta\le1$ with $L,1/\delta$ polylogarithmic. Use an integer upper bound for $L$, and round $\delta$ down to a dyadic power if needed. For large $n$ a full sign with
$$
                           \|M z\|^2\le \delta n                         \tag{2}
$$
can be obtained in near-linear charged work. We give details because packing will be used only on this public matrix.

Round entries of $M$ toward zero to a common dyadic grid of mesh at most $n^{-4}$, denoting the result by $D$. Keep the row count $g$ of $M$. A change of at most $\sqrt g\,n^{-3}$ in measured norm on any sign is negligible for (2). Handle the zero matrix directly.

For
$$
       \gamma=\delta/(128L),\quad a=\gamma/2,\quad
       T=\lceil 4096 L^3/(a\delta)\rceil
$$
and a dyadic number $k\ge an$ of active sites $J$, put
$$
        B=D_{:,J}/(\sqrt r L),\qquad K=B^\top B,\qquad P_T=(I-K)^T .
$$
Here $T$ denotes a power. The row and column absolute-sum bounds give $\|B\|\le1$ and every column has norm at most $1/\sqrt{rL}$. For each column $u$ of raw order-$k$ Walsh consider the cost
$$
           \|B u\|^2 + T\|B P_T u\|^2 .
$$
The full-set mean is $\operatorname{tr}K + T\operatorname{tr}(KP_T^2)\le2g$ by the rank bound and $T\lambda(1-\lambda)^{2T}\le1$ for $\lambda\in[0,1]$. We need only a column at most this mean.

Write $v=P_T u$. Then
$$
 \|v\|^2\ge k-2T\|Bu\|^2\ge k-4Tg\ge k/2,\qquad
 \|D_{:,J}v\|^2\le 2rL^2g/T\le (\delta/64)\|v\|^2 .
$$
The first estimate uses Bernoulli's inequality and $g\le rL$ with $k$ at least a fixed inverse-log power times $n$. For a coordinate, telescope $u-v$ into $T$ terms $B^\top B (I-K)^j u$. Since $\|B(I-K)^j u\|\le\|Bu\|$, the total cost in maximum norm is at most $T\sqrt{2g/(rL)}\le 2T$.

Start $x=0$ and consider $(\delta/16)\|x\|^2-\|Dx\|^2$. While at least $\gamma n$ coordinates have absolute value at most $1-\gamma$, take any largest dyadic count $k$ that fits. On such a $J$ add $\pm\gamma v/(1+2T)$, choosing the larger potential. The average potential gain is at least
$$
            (3\delta/64)\cdot(k/2)\cdot \gamma^2/(1+2T)^2 .
$$
Both signs stay in the cube. Hence only polylogarithmically many steps are needed since the potential is at most $\delta n/16$. Round the remaining fractions greedily using conditional expectation for independent signs of mean $x$. The expected squared cost before rounding is
$$
  \|Dx\|^2+\sum_j(1-x_j^2)\|D_{:,j}\|^2\le(\delta/16+3\gamma L)n .
$$
Each step evaluates only the incident rows of the sparse matrix, updating their totals for the conditional mean. This gives (2) with the stated margin for the initial grid.

### How to charge the column search

Use the [circuit packing idea](../hs-cube/shifts.md#selecting-after-the-weights-arrive) only inside the known sparse calculation. Scale the scores by $r L^2$ to remove the common normalization. For any half of the current candidate list we need its total score. For each selected Walsh column index $j$ encode its column once with factor $Z^j$ and a second time with $Z^{k-1-j}$, summing over those $j$ in each encoding. Raw Walsh on the two lists of powers with remaining entries zero gives the two packed inputs in $O(k\log(2k))$ operations. Consecutive powers can be built iteratively.

On each packed input evaluate $D_{:,J}$ and $D_{:,J}P_T$ by the indicated sparse products. Take the inner product of matching outputs between encodings, adding with weights $1,T$. Before substitution of the base $Z$, the coefficient at degree $k-1$ is exactly the desired sum in scaled units.

Let $D$ use denominator $Q$ with $\log Q=O(\log n)$. Multiply the packed sum by $H^2$, $H=Q(Q^2rL^2)^T$, so all coefficients become integers. Each coefficient has magnitude at most
$$
                         H^2(1+T)g k^3
$$
by counting at most $k$ pairs and bounding every unscaled-by-$H$ output coordinate by $k$ via the row norm and $\|P_T\|\le1$. Choose the first power-of-two base $Z$ at least eight times one plus this bound. Read coefficients from the top down to the middle, dividing by the corresponding power and finding the nearest integer by binary search in $[-Z,Z]$, then subtracting its contribution. Lower terms have absolute scaled sum less than $1/2$. This costs $O(k\log Z)$ operations. All large integers here use $\widetilde O(n)$ bits. Keep the half with lower total, using equal sizes, until one column remains. This charges the search, including its $O(\log k)$ comparisons of halves. The argument does not provide a way to use such packed inputs with an unknown physical product oracle limited to polynomial heights.

## Returning to the selected rows

Run the splitter separately in each panel. Call a bucket significant if its size is at least $r/(2P)$. Use a row of the public $M$ for every significant bucket $J$ in panel $l$ and every input $i$, with entries $\widehat\alpha_{lj} x_{ij}$ on $J$ and zero elsewhere. This provides the nonzero lists in near-linear work. The recovered bucket need not be a genuine class on its dirty sites.

Every significant bucket has at most $3r$ members for large $n$. Indeed, for a clean column of its underlying pattern $u$, the absolute inner product with $u/\sqrt r$ is at least $(r-2P)/\sqrt r$. By orthogonality the sum of the squares over all physical columns is $n$, so there are at most $2r$ such clean sites. The remaining dirty sites number at most $(R+2)w$. There are at most $rP$ significant buckets per panel. Thus $L=4bm_0P$ suffices for (2). Use $\delta=\eta^2/(2P)$.

For a fixed panel and input write $S_g$ for the corresponding subtotals in $Mz$. The analysis vector from [balancing without the patterns](dirty.md#balancing-without-the-patterns), now denoted $v'$, has
$$
        \|v'\|^2=\sum_g |S_g|^2/|C_g|
             \le(2P/r)\delta n=\eta^2 r .
$$
Its maximum entry is at most two since each significant bucket has at least half its members clean. The comparison with $\sum_g u_g S_g$ then loses at most $4w$ per physical row for the vector $v'$ and at most $2w+2(R+2)w$ for the real modulated sign. This proves (1).

One useful boundary is a singleton input of amplitude one. Its measured norm divided by $\sqrt n$ is exactly $\sqrt{r/n}$ in a panel, independently of the word. Our estimate is much larger. This extension removes the matching of one input to one panel, leaving a gap for general weights relative to the input's own energy.
