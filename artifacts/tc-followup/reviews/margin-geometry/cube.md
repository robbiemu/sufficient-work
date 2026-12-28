# What the explicit cube costs under the matching gap

Restrict [the three-query service](../../information/three-queries.md) to $T=\gamma U$ in the [symmetric cube](../../information/margin.md) of radius $\delta=1/320$ about $R$ with $\rho=4/5$, known $\gamma$, and every off-diagonal **cosine** at least $\delta$ away from $\rho$. There is an adaptive upper bound of **64 arbitrary linear measurements** or **94 squared norms**. The two costs count alternative protocols. The full public observations alone do not promise this cube.

Let $u_i$ denote the $r=63$ centered updates. First measure all $r$ squared lengths and divide by $\gamma$ to get $x_i=U_{ii}$. Write $h=\rho+\delta$, $d=\rho-\delta>0$. Every $z=U_{ij}$ lies in $[d,h]$. The gap requires $z\ge h\sqrt{x_ix_j}$ or $z\le d\sqrt{x_ix_j}$. Thus a product below one forces high, a product above one forces low, and a product of one forces $z\in\{d,h\}$. List the remaining pairs as $e_0,e_1,\dots$. The single linear reply $\sum_j 2^j U_{e_j}$ yields their bits by subtracting the all-low value and dividing by $h-d$.

## If only squared norms are available

Use weighted sums of the $u_i$ and divide squared norms by $\gamma$. The remaining pairs form disjoint blocks.

* All indices with $x_i=1$ form a clique. If there is an edge, one norm suffices with weights $w_i=2^{i+126i^2}$ for zero-based indices. Subtract the known diagonal terms and divide by two to get $\sum_{i<j} w_iw_j U_{ij}$. The pair exponents are distinct as in the [finite control](review.md#what-the-separation-buys).
* For each $a>1$, the classes with $x_i=a$ and $x_i=1/a$ form a complete bipartite block if both are nonempty. Take the weighted sum in each class with the same weights. Squared norms of their sum and difference isolate the cross term by polarization. This takes two replies for blocks of at least four vertices.
* A two-vertex block takes one norm of the sum. For a three-vertex block with center $i$ and neighbors $j,k$, take one squared norm of $3u_i+u_j+2u_k$. After subtracting diagonals, $6(U_{ij}+2U_{ik})$ has four possible values spaced $12\delta$ apart. The nuisance $4U_{jk}$ ranges over at most $8\delta$.

Each block costs at most half its vertex count, hence at most $\lfloor63/2\rfloor$ additional replies in total. The [exact replay](cube.py) tests all 1,024 assignments in one instance containing all four block cases. For the clique and four-vertex block it uses smaller powers of two whose exponent sums distinguish the required edges. These constructions allow exact reals with unrestricted coefficient sizes. They leave optimality and the same gap over all compatible Grams open.
