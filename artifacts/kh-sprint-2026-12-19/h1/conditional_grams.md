# Conditioning either Gram identity on any one sign still fails

For the hard inputs of [joint_gram.md](joint_gram.md), its degree-two witness admits genuine local sign laws on **all** subsets of up to $k=\lfloor c_* n^{4/3}\rfloor$ cells, with $c_*>0$ an absolute constant, agreeing exactly on overlaps, with the following stronger property. Both Gram identities hold in expectation after conditioning on **any one sign** of positive probability. Equivalently each Gram equation has expectation zero when its residual is multiplied by any affine polynomial in the cells. Each term is evaluated using its own local marginal. The normalized peak at a first moment still exceeds $n^{1/3}$.

Thus the power lower bound on probes survives these strengthened tests. The claim concerns affine multiples of the original equations. It does not include all higher-degree consequences of applying arbitrary additional substitutions, and the local distributions need not extend to a single global sign law.

## Third moments as a transportation problem

Keep the notation and violating means of [joint_gram.md](joint_gram.md). Use point masses if the table itself already violates the desired bound. In the bulk write $X=M+Y$ for formal signs with centered variables $Y$ of covariance $W$. On $\Omega$ the centered variables are zero. For a bulk cell $c$, denote by $W_c$ the column $W_{\cdot,c}$ reshaped into a bulk matrix, so $W_c=P W_c Q$.

Seek a symmetric array $D_{fgc}$ of third centered moments. Use zero if any variable is fixed. Repeated indices must satisfy
$$
 D_{ffc}=-2M_f W_{fc}
$$
by the sign squares, including when all indices are equal. To make both Gram identities hold after multiplication by $Y_c$, the remaining requirements are
$$
 \sum_j D_{(i,j),(u,j),c}=R_c(i,u),\quad
 \sum_i D_{(i,j),(i,v),c}=T_c(j,v),                                   \tag{1}
$$
where
$$
 R_c=-M W_c^\top-W_c M^\top,\qquad
 T_c=-M^\top W_c-W_c^\top M .
$$
Cross equations with the fixed strips already hold because $W_c=P W_c Q$. No extra third moments occur there. If $c$ is fixed the equations are automatic. Both diagonals in (1) hold by the repeated-index rule.

Let $B_*$ be the maximum of 2 and the absolute values of all entries of all $R_c,T_c$. First consider distinct rows $i,u$ and a free $c=(z,v)$ with $z\notin\{i,u\}$. Divide $R_c(i,u)$ equally among the terms with $j\ne v$ and both other cells free. There are at least $|J|-2l-1$ choices. The triple has only one pair in a common line, so it serves just this equation up to symmetry. Do the transposed construction for distinct columns and a third cell outside them. Give zero to triples of three distinct cells all in one line or with no pair in a common line.

The remaining triples each cover three corners of a rectangle. Group them by the missing corner $(u,v)$, whether or not that corner is free. Their coefficients are
$$
 x_{ij}=D_{(i,j),(u,j),(i,v)},\qquad i\ne u,\quad j\ne v.
$$
Take rows $i$ for which $(i,v)$ is free and columns $j$ for which $(u,j)$ is free, with the displayed exclusions. Inside this rectangle forbid positions $(i,j)\in\Omega$. The required row and column sums, after subtracting the repeated-index terms, are
$$
 r_i=R_{(i,v)}(i,u)+2M_{iv} W_{(i,v),(u,v)},\qquad
 b_j=T_{(u,j)}(j,v)+2M_{uj} W_{(u,j),(u,v)}.                           \tag{2}
$$
Each triple serves exactly these two equations. Each right side is bounded by $2B_*$.

The totals in (2) agree. Indeed summing the first terms over **all** $i$ and $j$ gives
$$
 \sum_i R_{(i,v)}(i,u)-\sum_j T_{(u,j)}(j,v)
   =\big[(dP-NN^\top)M-M(dQ-N^\top N)\big]_{uv}=0.
$$
In the first equality the sums containing $M_{ij} W_{(u,j),(i,v)}$ cancel and the two partial traces of $W$ give the remaining terms. In the second use $M=M_0+N$, $N=PNQ$ and $M_0=P_0M_0Q_0$. Fixed-cell terms vanish. Excluding $i=u$ and $j=v$ subtracts $R_{(u,v)}(u,u)$ and $T_{(u,v)}(v,v)$ respectively, exactly offset by the second terms of (2) because the two subtracted diagonal equations already hold.

For clarity, on an $s\times t$ complete rectangle with equal totals $L$ and demands bounded by $D_*$, set
$$
 x_{ij}=r_i/t+b_j/s-L/(st).
$$
Here $s,t\ge d-o(d)$, so each entry has magnitude at most $6D_*/d$. Set forbidden positions to zero. The resulting maximum residual demand is at most $6\max(l,h)D_*/d=o(D_*)$ and totals still agree. Iteration solves (2) with maximum entry at most $12D_*/d$ for large $d$. It follows that all **distinct-index** coefficients just constructed are $O(B_*/d)$.

## Size of the required corrections

The constant-size version needs only $B_*=O(\sqrt d)$ by Cauchy. For larger local marginals we show $B_*/d=O(n^{-8/3})$. Put
$$
 \zeta=\sqrt{(a+n+h+l)/d}=O(n^{-1/3}).
$$
All row and column Euclidean norms of $N$ are $O(\zeta\sqrt d)$. Indeed for $PZQ$ use
$\|e_i^\top PZQ\|\le3\sqrt l+\sqrt{2n/d}\,3\sqrt{\delta d}$ and the column analogue with $h,a$. The planted perturbation has operator norm at most $2n^{1/3}$. Also all entries of $N=M-M_0$ have magnitude at most two.

For every free $c$, the off-diagonal part of the covariance column $W_{\cdot,c}$ has Euclidean norm $O(\zeta)$. To verify this, (7) of [joint_gram.md](joint_gram.md) gives $\|(\Pi-I)e_c\|=O(\zeta)$. In the first correction there the matrices $F=dP-\operatorname{Tr}_J\Pi-NN^\top$ and $G=dQ-\operatorname{Tr}_I\Pi-N^\top N$ have column norms $O(\zeta d)$ by (8), the just proved bounds on $N$, and $\|N\|_{\rm op}=O(\sqrt d)$. Thus the first trial correction $T$ there has $T e_c=\xi_c e_c+O(\zeta)$ in Euclidean norm. Since $\|T\|_{\rm op}=O(1)$ the same holds for $\Pi T\Pi e_c$. The residual size after this first correction is $O(\zeta)$ by the explicit contraction bounds in that note. All later corrections together therefore have operator norm $O(\zeta)$, proving the column estimate.

Since $W_c=PW_cQ$, replace $M$ by $N$ in $R_c,T_c$. The diagonal entry of $W_{\cdot,c}$ costs $O(1)$ in each product entry, and all remaining entries cost $O(\zeta^2\sqrt d)$ by Cauchy. Thus
$$
 B_*/d=O(d^{-1}+\zeta^2 d^{-1/2})=O(n^{-8/3})
$$
since $n\le d^{1/4}$.

## Local positivity without a global law

On any set of at most $k$ free cells use a mixture with equal weights.

* In the first branch use [the local Gaussian construction](local_signs.md) with the same means but twice the off-diagonal covariances. The same proof works since the bound $.01$ there merely doubles. The centered third moments on distinct indices vanish. Indeed conditional on the Gaussians each centered sign has conditional mean $(1-|M_f|)\operatorname{sgn}G_f$, and the independent bias coins and simultaneous Gaussian sign symmetry give the assertion.
* In the second branch begin with independent biased signs of means $M_f$. Inject the cells uniformly into $k$ slots, grouped into disjoint triples with at most two leftover slots. For each fully occupied group with cells $f,g,c$ multiply its product density by
$$
 1+\frac{2D_{fgc}}{p}\,\psi_f(X_f)\psi_g(X_g)\psi_c(X_c),
 \qquad
 \psi_f(x)=\frac{x-M_f}{1-M_f^2},
 \qquad
 p=\frac{\lfloor k/3\rfloor}{\binom k3}.
$$
Here $p$ is the probability a given triple occupies a group. Since $|\psi_f|\le2$, $|D_{fgc}|=O(n^{-8/3})$ and $1/p=O(k^2)$, choosing $c_*$ sufficiently small makes every factor nonnegative. Each integrates to one and leaves all proper group marginals unchanged because $\mathbb E\psi_f=0$. Also $\mathbb E[(X_f-M_f)\psi_f]=1$ under the independent law. Thus after averaging over slots, pairwise centered moments on distinct cells vanish and the centered triple is $2D_{fgc}$.

Averaging the branches gives exactly the requested moments through degree three. In the second branch the restriction of a uniform injection is uniform, and deleting any member of a triple removes its factor. The first branch is also consistent under restriction. Fixed cells are inserted deterministically. This proves the claim, including conditioning since each single-sign event indicator is affine.

## A small check on the coupling

For a missing corner $(u,v)$, the three cells $(i,v),(u,j),(i,j)$ occur together once in the row equation for $(i,u)$ conditioned at $(i,v)$, and once in the column equation for $(j,v)$ conditioned at $(u,j)$. Independently filling the two families could assign incompatible values. The balance in (2) uses the exact second-moment identities on **both** axes. A [separate construction](degree_four.md) treats simultaneous conditioning on two cells with smaller local sets.

## Finite checks

Run `python3 -B conditional_grams_check.py` here. It takes moments from 13 order-eight Walsh tables with different column permutations sharing both positive anchors and five additional fixed observations. It checks all 49 corner balances (42 with nonzero demands), then constructs a new symmetric third-moment array with 5,164 altered distinct triples among the filled positions. Each small rectangle has a free row and column, so the finite example fills the demands by an exact star instead of the geometric bounded-entry proof for large orders. All 4,802 conditional Gram equations pass. The second test enumerates all 720 placements into six slots and checks 192 marginal events and 41 centered moments of the independent-sign correction branch with rational biases. These computations check the coupling and the distribution construction separately. In fact the first example cannot define consistent sign laws. The 13 input tables fix five additional entries of column 3. Its transported array has 281 nonzero centered triples touching at least one of these entries. In particular $D_{(1,3),(2,3),(3,4)}=-490/13^3$ although a genuine local law would give zero. The check retains this failure. With five diagonal observations instead, every purportedly free entry has both signs and 49 nonzero balances and 4,802 equations pass. Even then, the original all-negative event on $(1,2),(1,3),(1,4)$ has probability zero. Changing their centered triple from $-512/2197$ to zero while keeping the lower moments would give probability $-64/2197$ by expanding the three negative-sign indicators. See the [order-64 construction](finite-grams.md) for one instance with the planted violation and genuine five-cell marginals together.
