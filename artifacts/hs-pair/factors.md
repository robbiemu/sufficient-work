# Reading a product only at the returned word

Can a projection chosen after the signs recover a private product just for those signs? The [operator argument](after.md) assumes the projection works on every input vector once selected. Here we allow it to work on a single vector. The key is to decompose the part of the lift belonging to one private table using the Hadamard identities **in both orientations**.

## Statement

Use the [setup and parity requests](after.md#which-projections-are-allowed) there, with $D$ polynomial in $n$. In particular $M(F)$ is an order-$D$ sign Hadamard whose cells are constants or signed copies of single entries of independent order-$n$ sign Hadamards $F_b$, with $D\le Bn\log^a n$. Each private parity request has at least $n^\alpha$ sites of each kind for fixed $0<\alpha<1$.

Call $b$ usable at $s\in\{\pm1\}^D$ if there exist a real $n\times D$ matrix $L$, a vector $c$ and $z\in\mathbb Z^n$ of the requested parities with $\log_2(2+\|z\|_\infty)\le(\log n)^{c_0}$ for fixed $c_0>0$ such that
$$
                L M(F)s=c+F_b z                                      \tag{1}
$$
as $F_b$ varies, with the other tables fixed. The readout, offset and answer can depend arbitrarily on the word, separately for every factor. This includes extracting a sum of products by absorbing the other terms into the offset.

**Conclusion.** With probability $1-o(1)$ over a uniform sign word, only $o(B)$ factors are usable. This also holds jointly with goodness for any fixed table tuple, or with goodness for almost all tuples, by the [single-flat tail bound](oneflat.md#good-words-already-force-a-matrix-identity) when $D\to\infty$. We do not bound the work of finding a good word.

We first prove a structural statement independent of signs on the input vector. It is enough that $n\ge64h^2$ for $h=2\lceil\log_2(2D)\rceil+1$, so the polynomial bound on $D$ can be relaxed.

## The two ranks

Fix one factor and write its linear contribution as $A(X)=\sum_{ij}X_{ij} A_{ij}$ on formal real $n\times n$ matrices. Write $r$ for the maximum over real $x$ of the rank of $X\mapsto A(X)x$, $r'$ for the corresponding rank with $A(X)^\top$, and $\rho=r+r'$. Over the factors $\sum_b\rho_b\le2D$. Indeed in each orientation the ranges for different factors are orthogonal at each fixed input, by testing the squared norm against independent row and column signs. A generic input realizes all the maxima in that orientation, by taking a product of nonvanishing minors.

Suppose $\rho<n^2/32$ and put $q=\rho/n$. We will obtain the following description.

* There are $u$ matrices $R^a$ and $v$ matrices $T^a$ of size $n\times D$ with $u+v\le q$. All their rows together are orthonormal. For every physical coordinate $p$, at most $2q$ sites $j$ have $R^a_{jp}\ne0$ for some $a$.
* There is a fixed set $E$ of at most $\rho$ private cells such that, for **every** real $x$, the data
$$
      X R^a x\quad(1\le a\le u),\qquad
      X^\top T^a x\quad(1\le a\le v),\qquad (X_{ij})_{(i,j)\in E}       \tag{2}
$$
determine $A(X)x$ by linear maps that may depend on the fixed $x$.

The proof will give the two families of matrices as coordinate projections in orthonormal bases. For the parity consequence we only need the stated determination.

## Commuting squares

On the direct sum of the physical output and input spaces form
$$
 S_{ij}=\begin{pmatrix}0&A_{ij}\\A_{ij}^\top&0\end{pmatrix},\qquad
 D_{ij}=S_{ij}^2,\qquad S(X)=\sum_{ij} X_{ij}S_{ij}.
$$
For any real vector $w$ the map $X\mapsto S(X)w$ has rank at most $\rho$, by projecting onto its two parts. Write $[U,V]=UV-VU$ and $\{U,V\}=UV+VU$. By the [affine Gram identities](../hs-transcripts/affine-lift.md#a-gram-matrix-with-two-repeated-off-diagonal-patterns) in both orientations,
$$
 \{S_{ij},S_{kl}\}=0\ (i\ne k,\ j\ne l),\qquad
 \{S_{ij},S_{kj}\}=P_{ik},\qquad \{S_{ij},S_{il}\}=Q_{jl},             \tag{3}
$$
where $P_{ik}$ is independent of $j$ for $i\ne k$ and $Q_{jl}$ independent of $i$ for $j\ne l$. Briefly, average the two squared norms over independent row and column signs. For four distinct sign labels the two diagonals of a rectangle can have either relative product by permuting columns, forcing each coefficient to vanish. For two distinct row signs the coefficients across columns are orthogonal to every balanced word, hence equal. Interchanging the axes gives the column assertion. These identities for quadratic forms give (3) by polarization.

For $i\ne k,\ j\ne l$, anticommuting $S_{kj}$ past $S_{il}$ gives
$$
          [P_{ik},S_{il}]=[S_{kj},Q_{jl}].
$$
The common value $C_{kl}$ depends on neither $i$ nor $j$. Express $P_{ik}$ using column $l$, and $Q_{jl}$ using row $k$. The two sides then read $[S_{kl},D_{il}]$ and $[D_{kj},S_{kl}]$. Including the equal and disjoint cases yields
$$
           [D_{ij},S_{kl}]=(\delta_{ik}-\delta_{jl})C_{kl}.            \tag{4}
$$
In particular $[D_{ij},D_{il}]=\{C_{il},S_{il}\}$ is independent of $j\ne l$. For three distinct column labels these common values are pairwise negatives by antisymmetry, so all vanish. The same reasoning works in a shared column. Thus **all the squares commute**.

Decompose orthogonally into nonzero joint eigenspaces $H_\lambda$ of these real symmetric squares, with arrays $\lambda_{ij}\ge0$. Write $r_i$ for the indicator array of private row $i$, $c_j$ for that of column $j$. By taking the $(\mu,\lambda)$ block of (4), any nonzero block of $S_{ij}$ from $H_\lambda$ to a different $H_\mu$ requires
$$
                       \mu=\lambda+t(r_i-c_j),\qquad t\ne0.             \tag{5}
$$
We call this a move. Such a block has a nonzero reverse block by symmetry. Also $S_{ij}$ kills $H_\lambda$ if $\lambda_{ij}=0$, by its squared norm. For $t>0$ the entire column $j$ of $\lambda$ and row $i$ of $\mu$ must be positive, including the unchanged crossing. For $t<0$ the directions are reversed. We call a line with all entries positive full.

## How many full lines are possible?

At most $h$ symmetric pairwise anticommuting involutions can act on a common nonzero space of dimension at most $2D$. Indeed for $m$ such involutions $U_a$, complexify and pair them to obtain the commuting involutions $\mathrm i U_{2a-1}U_{2a}$. Starting with a simultaneous eigenvector, each $U_{2a-1}$ flips just the corresponding eigenvalue. This requires dimension at least $2^{\lfloor m/2\rfloor}$.

Fix $\lambda$. Take a maximal matching of positive cells, with no two sharing a line. Its size is at most $h$. On the joint eigenspace for **just the matched squares** at those positive values, the matched $S_{ij}$ preserve the space by (3), and become anticommuting involutions after rescaling. Hence the positive cells are covered by sets $I_0,J_0$ of at most $h$ rows and at most $h$ columns, the matching endpoints.

On any fixed row $i$, consider positive sites $j\notin J_0$ for which $S_{ij}$ admits no move out of $H_\lambda$. Their restrictions are scaled involutions there. For two such sites $j,l$, the anticommutator $Q_{jl}$ kills $H_\lambda$, using a row outside $I_0$ in (3). Thus there are at most $h$ such sites. Every move at a site $j\notin J_0$ must go from row $i$ to column $j$, since column $j$ has zeros. Consequently

* each line has at most $2h$ positive sites or is full,
* from a full line there are moves to all but at most $2h$ opposite labels.

The column assertions use the same argument with the axes exchanged. A full line other than the source of a move stays full. It loses at most one positive site, and $n-1>2h$.

**Two full lines would give large evaluation rank.** Suppose two distinct lines of $\lambda$ are full. Outside $I_0$ choose disjoint row sets $I,K$ of size $\lfloor n/3\rfloor$, and outside $J_0$ a column set $J$ of the same size. Reserve the unchosen rows and columns outside the cover for intermediate moves. There are more than $2h$ of each.

Starting afresh at $\lambda$ each time, construct $\lfloor n/4\rfloor$ arrays $\mu_d$. Move the first full line to a new row $a_d\in I$, via a reserved column if the first line is a row. Then move the second full line to a new column $j_d\in J$, via a reserved row if the second line is a column. The other full line survives each step. We can always avoid previously used final labels since $\lfloor n/3\rfloor-\lfloor n/4\rfloor>2h$. A move refers to the existence of a nonzero block, and we only use existence of each resulting eigenspace. No nonvanishing of products of successive blocks is needed.

In $\mu_d$ the entries on $((I\setminus\{a_d\})\cup K)\times(J\setminus\{j_d\})$ are still zero by (5). For all but at most $2h$ choices $k\in K$ a further move from $j_d$ to $k$ gives an eigenspace with precisely $a_d,k$ full among the rows in $I\cup K$. Pick one such target for each of these $(d,k)$. Take $w=\sum_d w_d$ with generic $w_d\in H_{\mu_d}$. The vector $S_{k j_d}w$ has a nonzero projection on its selected target, since $w_d$ can avoid finitely many proper kernels and all other $w_{d'}$ are killed at this cell. No other selected vector projects there. Indeed its possible targets can only have the corresponding two rows full in $I\cup K$, by the unchanged zeros. The rank at $w$ is at least
$$
                \lfloor n/4\rfloor(\lfloor n/3\rfloor-2h)>n^2/32 .
$$
This contradicts the bound by $\rho$.

## The remaining eigenspaces

If $\lambda$ has no full line there is no move. Its eigenspace is invariant under all the $S_{ij}$. On it $P_{ik}$ and $Q_{jl}$ vanish by choosing a common zero in the two lines in (3), since each has at most $2h$ positive entries. Consequently
$$
                   S(X)^2=\left(\sum_{ij}\lambda_{ij} X_{ij}^2\right)I
                                                                    \tag{6}
$$
on this space.

If $\lambda$ has a full row $i$, a move to column $j$ has the form $\mu=\lambda-\omega r_i+\omega c_j$ with $\omega>0$. The target row $i$ has at most $2h$ positives because column $j$ is full. Thus at least $n-2h$ entries of row $i$ of $\lambda$ equal $\omega$. This determines $\omega$ uniquely for every move from $\lambda$. For each site on the row there exists a move to a different site, so every entry on the row is at least $\omega$. The same reasoning applies to a full column. It follows that all these spaces split into invariant groups with a fixed $\omega>0$ and fixed nonnegative residual array $e$, of the forms
$$
                  H_i=H_{e+\omega r_i},\qquad K_j=H_{e+\omega c_j}.
$$
Initially allow missing spaces to be zero. Indeed the reverse move has the same size, hence gives the same residual. Each line of $e$ has at most $2h$ positive entries, using the target array for the original full line. Its support is covered by the same $I_0,J_0$ as the original array, so has size at most $4h^2$.

### Cells with zero residual

Work within one such group. Call $(i,j)$ clean when $e_{ij}=0$. At a clean cell $S_{ij}/\sqrt\omega$ acts only on $H_i\oplus K_j$. Its restriction there is a symmetric involution, written
$$
                 \begin{pmatrix} B_{ij}&U_{ij}\\ U_{ij}^\top&Y_{ij}\end{pmatrix}.
$$
For distinct $j,l$ the operator $Q_{jl}$ is supported on $K_j\oplus K_l$. Use (3) with two different rows clean in both columns and intersect the supports. Likewise $P_{ik}$ is supported on $H_i\oplus H_k$.

For clean sites $j,l$ in row $i$, the $H_i,H_i$ and $H_i,K_l$ blocks of $Q_{jl}$ give
$$
            \{B_{ij},B_{il}\}=0,\qquad B_{ij}U_{il}=0 .
$$
If $W=\operatorname{im}B_{ij}$ is nonzero, each of the other clean $B_{il}$ preserves $W$ by anticommutation. It squares to the identity there since $B_{il}^2=I-U_{il}U_{il}^\top$ and $U_{il}^\top B_{ij}=0$. There are at least $n-2h-1>h$ such anticommuting involutions, a contradiction. Thus every clean $B_{ij}$ vanishes, and so does $Y_{ij}$ by the transposed argument.

The clean $U_{ij}:K_j\to H_i$ are therefore orthogonal isomorphisms. There is a wholly clean row $a$ and column $b$ since $4h^2<n$. All spaces in the group have the same positive dimension $m$. Choose a basis of $K_b$ and transport it to $H_i$ by $U_{ib}$ and to $K_j$ by $U_{aj}^\top U_{ab}$. In these bases all clean $U_{ij}$ are identities. Indeed $U_{ij}^\top U_{ib}=U_{aj}^\top U_{ab}$ by comparing the $K_j,K_b$ block of $Q_{jb}$ for $j\ne b$.

### Cells with positive residual

At such a cell $(i,j)$ the only possible block between distinct spaces is again the exchange of $H_i$ and $K_j$, by (5). That block equals $\sqrt\omega I_m$ in the chosen bases. To see this, use the $K_j,K_b$ block of $\{S_{ij},S_{ib}\}=Q_{jb}$. Computing with the clean row $a$ gives $\omega I_m$, and computing with row $i$ gives $\sqrt\omega$ times the block from $H_i$ to $K_j$.

The diagonal blocks of $S_{ij}$ on $H_k$ and $K_l$ sum to zero for every clean $(k,l)$, in these bases. Indeed the $H_k,K_l$ block of $\{S_{ij},S_{kl}\}$ equals $\sqrt\omega$ times their sum. It vanishes by (3) and the support descriptions of $P,Q$, even for a shared line. The clean row and column therefore force these diagonal blocks to be a common $Z_{ij}$ on all $H_k$ and $-Z_{ij}$ on all $K_l$. Set $Z_{ij}=0$ for clean cells. On a row space $H_k$ away from the affected rows, the square and (3) show that
$$
             Z_{ij}^2=e_{ij}I_m,\qquad \{Z_{ij},Z_{pl}\}=0
                               \quad ((i,j)\ne(p,l)).
$$
For each pair it suffices to choose $k$ outside $\{i,p\}$. In sum the group acts by
$$
 S(X)=
 \begin{pmatrix}
   I_n\otimes Z(X)&\sqrt\omega\,X\otimes I_m\\
   \sqrt\omega\,X^\top\otimes I_m&-I_n\otimes Z(X)
 \end{pmatrix},
 \qquad Z(X)=\sum X_{ij}Z_{ij}.                                       \tag{7}
$$

## Counting the data

Let $E$ be the union of the supports of all residuals $e$ and all arrays in (6). Evaluate $S(X)$ on a vector having one nonzero component in each space (6) and a nonzero component on just $H_1$ in each group (7). Project back to these same spaces. By (6) and $Z(X)^2=(\sum e_{ij}X_{ij}^2)I_m$, the kernel of this evaluation consists exactly of $X$ vanishing on $E$. Therefore $|E|\le\rho$.

Let $m_*$ be the sum of the dimensions $m$ over groups (7). Evaluate on the $K_j$ spaces and project onto the $H_i$ spaces. We may give the $m_*$ copies of $X$ arbitrary input words since the chosen spaces are orthogonal. Choosing as many distinct standard basis vectors as possible gives rank $n\min(n,m_*)\le\rho$. Thus $m_*\le q$.

To return to the original input and output, the involution acting by $+I$ on the physical output and $-I$ on the physical input commutes with every square and anticommutes with every $S_{ij}$. Choose the initial basis of $K_b$ in each group orthonormally respecting this splitting. The transports across a clean cell reverse it. Hence each of the $m_*$ copies in (7) has either its $K$ coordinates in the input and $H$ coordinates in the output, or the reverse. Taking the corresponding input coordinates gives the $R^a$ for $X$ and $T^a$ for $X^\top$ in (2), with all rows orthonormal. All other terms of (6) and (7) are known from $X|_E$.

If $R^a_{jp}\ne0$, the physical input basis vector at $p$ has a nonzero component in the corresponding $K_j$. For each clean site $(i,j)$ of this group its image under $S_{ij}$ has a nonzero $H_i$ component. This gives at least $n-2h$ distinct nonzero $A_{ij}[:,p]$ per such $j$. They have disjoint supports across all different labels by the cell rule, so their total number is at most $r$. The number of sites $j$ at $p$ is at most $r/(n-2h)\le2q$. This completes the proof of (2).

## From the data to one word

Equality (1) implies $L A(X)s=Xz$ for **all real** $X$, by comparing coefficients against independent private row and column signs. Define
$$
          W=\operatorname{span}\{R^a s\},\qquad V=\operatorname{span}\{T^a s\}.
$$
At least half the private rows have at most $2q$ cells in $E$. Choose $v+1$ such rows and a nonzero vector $y$ supported on them orthogonal to $V$. Let $J$ be the union of their exceptional column sets, of size at most $2q(v+1)$. For any $t\perp W$ vanishing on $J$, take $X=yt^\top$. All the data (2) vanish, hence $Xz=0$. This proves
$$
                   z\in W+\operatorname{span}\{e_j:j\in J\}.           \tag{8}
$$
The set $J$ may be fixed before the signs. This argument uses all the requested output rows, even though it only tests the response at one input.

Discard factors with $\rho_b/n>\log^{a+1} n$, an $o(B)$ set by the two rank budgets. For all others $q$ is polylogarithmic and the rank hypothesis holds for large $n$. Equation (8), the orthonormality and the physical incidence bound are exactly the hypotheses of the [random sample argument with exceptions](after.md#a-random-sample-fixes-the-real-coefficients), with at most $2q(q+1)$ ignored sites. If $u=0$, (8) already rules out the required odd sites. Otherwise the probability of usability is $o(1)$ uniformly. Averaging and Markov prove the conclusion.

When $D\to\infty$, the same obstruction applies if the chosen readout and digits need to be correct only on tuples good for this word, provided they are fixed across those tuples. For almost all words more than $3/4$ of tuples are good. On some orbit of independent row and column sign changes the identity then holds with probability greater than $3/4$. Each coordinate of the difference is a multilinear polynomial of degree at most two in the signs, so vanishes identically by the [cube observation](oneflat.md#good-words-already-force-a-matrix-identity). Each entry has a distinct sign character, forcing the identity on every tuple.

## A boundary case

One odd site among even sites is easy. Sign the columns of a public order-$n$ Walsh matrix $W$ by the $n$ entries of the desired private column. For the requested site $j$, take $M(F)=W\operatorname{diag}(F e_j)$ and $L=\operatorname{diag}(s)W^\top/n$. Then $L M(F)s=F e_j$. This fits the single-word model with $D=n$. The scalar cells in (2) can be an entire column, and the projection depends on the word. Thus counting exceptional sites matters even when the claimed private product is exact. The argument leaves open nonlinear processing and the use of extra private probes.
