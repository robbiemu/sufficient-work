# Prescribed failures of attainment with a free joint sender

**Theorem.** Given $t\ge1$ distinct real numbers $h_1,\ldots,h_t$ in $(0,1/2)$, there is a finite source of matrix triples of fixed sizes $9\times5,\ 5\times7,\ 5\times1$ with the following property. **Even after optimizing all message assignments, all bit splits and all real decoder entries, the first error has a finite infimum at every nonnegative second budget and lacks a minimum exactly at the specified numbers.** A deterministic separate sender attains every other point and approaches all the missing ones. Negative budgets are infeasible.

For fixed $t$, the law of each target's singular values, both expected output Grams, the rate, and the entire infimum curve are the same for every choice of the numbers. In particular, finding the sharp lower bound and deciding whether a best decoder exists are different tasks. This extends the [fixed-routing example](missing-budgets.md) by putting the restrictions into ordinary entries of the first product. Here the **source changes** with the list. There is no prescribed routing.

## Contract

The true products are $F=XY_1$ and $G=XY_2$. Given the three inputs a joint sender can use any distribution on triples of indices from three books of sizes $a,d,e$. The decoder returns $UV,UW$ with **the same** $9\times5$ matrix $U$ in each product. Private words $V,W$ have sizes $5\times7,5\times1$. Optimize the public books and the sender, with $ade\le2^b$ counting unused triples too. All words are fixed finite real matrices before the draw, without a uniform magnitude bound or nearest constraint. Decoder entries cost $45a+35d+5e$ public reals. No per-draw basis, decoder seed, auxiliary data or second shared word is present. Write $D_1,D_2$ for expected squared Frobenius errors, including sender randomization. Fix $D_2\le B$.

Let $N=6t+4$. Take $p,q$ to be the least powers of two at least $2t+1,N$ respectively, and $b=\log_2(pq)$. The attaining and approximating codes use $(p,q,1)$, so the theorem also holds with integer fields charged separately. All constructions have identity transforms and the stated real product decoder. Finite grids and capped entries have different existence properties.

## The source

Let $e_0,e_1,e_2$ be orthonormal standard vectors in $\mathbb R^3$. Write $c_i=\sqrt{2h_i}$ and $s_i=\sqrt{1-2h_i}$. Our main row has $N$ underlying positions. For each $i$ and each sign $\sigma=\pm1$ include three first vectors
$$
 a_{i\sigma}=c_i e_1+\sigma s_i e_2,\qquad
 d_{i\sigma}=s_i e_1-\sigma c_i e_2,\qquad e_0.
$$
Append $e_0-e_1,e_2,e_2,e_0$. Give each position mass $1/(2N)$ and split the last one into $q-N+1$ equally weighted copies. Thus there are $q$ main positions $j=1,\ldots,q$. The main second vector is always $g=e_0+e_1$. Write $f$ for the first vector.

Give each of $p-1$ auxiliary rows mass $1/[2(p-1)]$. Assign each such row to one of the $2t$ positions $j$ carrying the vectors $a_{i\sigma}$, covering every one at least once. For example cycle through them in their listed order. An auxiliary row has a single draw, with $f=e_0,g=e_1$. Number the main row $\ell=1$, and the others $\ell=2,\ldots,p$.

Use $E_l=[I_3\,;\,l I_3]$ with the two blocks **stacked** and put $M=16q^2$. On draw $(\ell,j)$ take the block diagonal matrices
$$
 X=\operatorname{diag}(M E_\ell,[f,g]),\qquad
 Y_1=\operatorname{diag}(E_j^\top,u),\qquad
 Y_2=(0,0,0,0,1)^\top ,
$$
where $u=(1,0)^\top,v=(0,1)^\top$ are the two signal axes. Thus $F$ has the $6\times6$ block $M E_\ell E_j^\top$ and last column $(0_6,f)$, with zero cross blocks. The only column of $G$ is $(0_6,g)$. These are genuine input factors. The transmitting fields of the proposed code can be recovered **separately** from $X,Y_1,Y_2$ by reading the row number, position and constant respectively. The converse imposes no such restriction.

## Why the assignment is forced

It suffices to consider codes with $D_1\le1$, since the approaching errors below are strictly smaller. Each atom has mass at least $1/(2q^2)$. On each there exists a message giving first squared error at most $2q^2$. Call any triple with first error **norm** at most $2q$ on an atom close there, even if the sender never chooses it.

No shared word can occur in close triples on different rows. Concatenate the first three columns of their two large blocks horizontally. The true $6\times6$ matrix is $M[E_\ell,E_{\ell'}]$ with smallest singular value at least $M/(2q)$. Indeed the underlying two by two matrix has integer determinant of magnitude at least one and Frobenius norm at most $2q$. The prediction has rank at most five, and error at most $2\sqrt2 q<M/(2q)$, impossible by testing a unit null vector. Vertically stacking the first three **rows** instead shows that no first private word can occur in close triples for different $j$.

Consequently $a\ge p,d\ge q$, exhausting the budget. There is one shared word per row, one first word per position and a single second word. Every atom has a unique close triple after relabeling. This also controls randomization on other triples. Write $P_\ell$ for the orthogonal projection onto the assigned shared range, of rank at most five. At any price $0\le\lambda\le1/N$, the close triple pays at least
$$
 \|(I-P_\ell)F\|_F^2+\lambda\|(I-P_\ell)G\|_F^2.             \tag{1}
$$
This lower bound is at most $2q^2+2$ by the witness and $\|g\|^2\le2$. A nonclose triple pays more than $4q^2$ from the first task alone. Hence (1) holds **message by message**, and equality excludes every nonclose triple. A small probability of using a wrong address cannot evade the bound.

## Every budget and the matching lower bound

Scale the main contribution by $2N$. Its signal Grams are
$$
 A=\begin{pmatrix}2t+2&-1&0\\-1&2t+1&0\\0&0&2t+2\end{pmatrix},
 \qquad Ngg^\top .
$$
Each triple in the list is orthonormal. The four additional vectors account for the displayed diagonal increments and off-diagonal term. The other block of the main priced Gram is supported on the three columns of $E_1$. Its three positive eigenvalues exceed every eigenvalue of $A+\mu gg^\top$ for $0\le\mu=N\lambda\le1$, since each is at least $NM^2$ while the signal trace is at most $6t+7$. These calculations and the fixed auxiliary vectors prove the stated invariance of both expected output Grams. The block singular values and the lengths of $f,g$ prove the singular-value assertion.

Summing (1), dropping the nonnegative auxiliary terms and optimizing the rank-five main projection leaves exactly the least signal eigenvalue divided by $2N$ as a lower bound on $D_1+\lambda D_2$. To see this, in an eigenbasis the projection diagonal lies in $[0,1]$ with sum at most five. Its captured trace is at most the sum of the five largest eigenvalues. Equality contains all three large-block directions and a maximizing signal plane. Positive price additionally requires both predictions to equal the indicated projections and all auxiliary errors to vanish. A budget tight for the resulting linear lower bound must be exhausted at positive price.

The following formulas give the first infimum $L(B)$. In each case take the plane indicated. The residual first error of projection is $L(B)$, and the second is $B$ until the constant tail. This proves optimality of these values provided the projections can be realized or approached as below.

1. **$0\le B\le1/2$.** Use $\mu=1$. The priced matrix is $\operatorname{diag}(2t+3,2t+2,2t+2)$. Take $e_0$ and $w=\cos\phi\,e_1+\sin\phi\,e_2$ with $\sin^2\phi=2B$ and $\phi\in[0,\pi/2]$. Then
$$
                    L(B)=\frac{2t+2-2B}{2N}.
$$
2. **$1/2\le B\le B_*=\tfrac12+1/\sqrt5$.** Choose $\theta$ with $\sin(2\theta)=2B-1$ and $0\le 2\theta\le\arctan 2$. Use $\mu=1-\tfrac12\tan(2\theta)$. Take $x=\cos\theta\,e_0-\sin\theta\,e_1$ and $e_2$. In the first two coordinates the diagonal difference is one and the off-diagonal is $\mu-1$. Thus $x$ is their top eigenvector and their lower eigenvalue is at most $2t+1+\mu\le2t+2$. The missed direction is $\sin\theta\,e_0+\cos\theta\,e_1$. Hence
$$
                  L(B)=\frac{2t+1+\sin^2\theta-\sin(2\theta)}{2N}.
$$
3. **$B\ge B_*$.** Use the last plane at $B_*$ and zero price. The first error stays $L(B_*)$.

## Realizing the projections

Use the large diagonal blocks of the original factors as is. In the two remaining inner coordinates, take the main shared columns to be the two displayed plane vectors in order. Take the first private vector at each position to be the coordinates of its first projection. The single second private word uses the coordinates of the main second projection and zeros in its first three entries.

On each auxiliary row, use a linear map sending its assigned first private vector and the common second vector to $e_0,e_1$. In the first regime those private vectors are $(0,c_i\cos\phi+\sigma s_i\sin\phi)$ and $(1,\cos\phi)$. They form a basis except when the first vanishes. In the second regime and the tail they are $(-c_i\sin\theta,\sigma s_i)$ and $(\cos\theta-\sin\theta,0)$, always a basis.

At an exceptional value, change the vanishing coordinate to any $\delta>0$, using the same change for every auxiliary row at that position. The auxiliary maps exist again. This adds only $\delta^2/(2N)$ to $D_1$, and leaves $D_2=B$ exactly. All entries are finite for each such code.

Conversely at $B=h_i$ equality in the price bound requires a main plane containing $e_0$ and exhausting the second allowance. It has the indicated form with either sign on the $e_2$ coefficient of $w$. For either orientation one of the two signed positions of $i$ has zero first signal projection. The entire predicted **last column** there is zero. Together the projected main predictions span five dimensions, since the three large directions are present and the projected signal Gram has rank two. Hence the main $U$ is injective. The private last column must be zero globally, contradicting its required auxiliary image $e_0$. This proves nonattainment, including under randomized joint encoding.

## Scope and costs

The source has $p+q-1$ atoms. Writing the factors or decoder, checking the assignment and multiplying the proposed products takes $O(t)$ constant-size operations at a requested budget with exact real arithmetic. Scanning the list detects every missing point. For algebraic inputs the comparisons, square roots and linear solves can use algebraic arithmetic. No uniform bit-complexity, amplitude or numerical stability bound follows. Eliminating the rate charge for unused triples, sending fresh decoder entries on each draw or allowing free arbitrary pair lookup changes the problem. Under a fixed closed entry cap, the books and stochastic sender probabilities form a compact space, so a feasible optimum is attained. The construction does not refute a result for a fixed clipping grid.

[Exact examples](check_forced_budgets.py) · [Transcript](check_forced_budgets.txt) · [Related bit thresholds for simultaneous zero](matrix-threshold.md)
