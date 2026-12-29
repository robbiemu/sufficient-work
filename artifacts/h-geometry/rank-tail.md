# Many regular Hadamards far apart in rank

For each $n=16^k$ there is a distribution on **regular** sign Hadamards $M$ of order $n$ with row and column sums $\sqrt n$. Independent draws satisfy
$$
 \Pr\big[\operatorname{rank}_{\mathbb R}(M-M')<0.64n\big]
 \le \exp(-\Omega(n\log^2 n)).                                    \tag{1}
$$
All bounds are asymptotic in $k$. We need more than many distinct matrices. In the [product argument](product-lower.md), each unit of rank suppresses the chance that two matrices agree on a random input. Losing half the rank there would exhaust the entropy gain.

We combine a regular version of the [hidden column tree](../kh-sprint-2026-12-19/h1/tree.md) with a two-stage [grid](../kh-sprint-2026-12-19/h1/grids.md). The first step makes large correlations with a **fixed** target expensive in random bits. The second step controls a quadratic trace by reducing it to such correlations. Neither step assumes independent entries within a Hadamard.

## A tree with a linear statistic bound

Put $t=4^k$. A leaf has sign $+1$. At a node of width $m=4b$, independently construct four child matrices $X_j$ of width $b$, choose three independent uniform permutations $\pi_1,\pi_2,\pi_3$ of $[b]$ and set $\pi_0$ to the identity. Use $D=J_4-2I_4$ and the fixed row order $(u,a)$ to form
$$
 T[(u,a),(j,v)] = D[a,j] X_j[\pi_j(u),v].
$$
Rows with different $u$ are orthogonal in each child. At the same $u$ use $DD^\top=4I$. Row and column sums are $\sqrt m$ by induction since both sums in $D$ are two. The four rows at $u$ specify one matched tuple of child rows.

For fixed $0<\delta\le1$ and **every** real $t\times t$ matrix $Z$ of operator norm at most one,
$$
 \Pr\big[\langle Z,T/\sqrt t\rangle_F\ge\delta t\big]
 \le \exp(-\Omega_\delta(t\log^2 t)).                             \tag{2}
$$
Here $T$ is the root and the Frobenius product sums over both indices. The estimate is uniform in the target. Negating $Z$ gives the other tail.

### Locating matched tuples

Fix a realization in the event. Choose a uniform physical row $i$ and column $j$. Set $f=\sqrt t Z_{ij} T[i,j]$, so $\mathbb E f\ge\delta$ and $\mathbb E f^2\le1$. At depth $\ell$ average $f$ and $f^2$ over the column interval containing $j$, keeping $i$ fixed, to get $g_\ell,h_\ell$. Then
$$
 \Pr(g_\ell\ge\delta/2)\ge\delta^2/4,\qquad
 \Pr(h_\ell>16/\delta^2)\le\delta^2/16 .
$$
The first follows from $\delta\le\delta/2+\sqrt{\Pr(g_\ell\ge\delta/2)}$ by Cauchy–Schwarz. The second uses Markov's inequality. Orthogonality of differences of successive averages gives
$$
 \sum_{\ell=0}^{k-1}\mathbb E (g_{\ell+1}-g_\ell)^2
 =\mathbb E f^2-\mathbb E g_0^2\le1.
$$
For a row and parent interval with $g_\ell\ge\delta/2$, any child with mean below $\delta/4$ costs at least $\delta^2/64$ in the conditional expected squared difference. Call the row and interval good if the parent passes both tests and all four child means are at least $\delta/4$. Across the first $\lfloor k/10\rfloor$ depths, the sum of good fractions is $\Omega_\delta(k)$.

On an interval of width $m$, each row of the local matrix occurs up to sign on exactly $t/m$ physical rows by the permutation construction. Each matched tuple occurs on $4t/m$ physical rows. At each such node $I$ mark all tuples with at least one good physical row and write $a_I$ for their count. The fraction good at a given depth is at most $\sum_I (m/t)(4a_I/m)$. Hence
$$
 \sum_I a_I=\Omega_\delta(tk)                                    \tag{3}
$$
over those upper depths.

### Encoding the permutations

Decode the tree from the bottom up. At a node the four children in their canonical order are already known. Given a good physical row number $i$, restrict $\sqrt t Z_{i,:}$ to one child interval. Its mean square there is at most $64/\delta^2$. The true child row has absolute mean correlation at least $\delta/4$ with this restriction, even if ancestor and node signs are unknown. The sign rows of that child are orthonormal under the mean inner product. By Bessel's inequality the list of qualifying rows has length at most $1024/\delta^4$. Thus a constant number of bits per child suffices once the witness row is known.

Use base-two logarithms for the code. Below the chosen depths send each permutation directly. At an upper node send $a=a_I$, a **sorted set** of $a$ physical row indices, one good witness for each marked tuple, and four list positions per witness in that order. These indices are distinct since one physical row specifies only one tuple here. The first child identifies $u$ itself. The decoder has recovered $a$ assignments in each of the three permutations without any extra ordering of the tuples. Send the three remaining bijections in the natural orders of the unused indices.

Apart from rounding lengths up to whole bits the saving from the original $3\log(b!)$ bits is at least
$$
 3\log\frac{b!}{(b-a)!}-\log\binom ta-O_\delta(a)-O(\log m)
 \ \ge\ a\big(3\log m-\log(t/m)-O_\delta(1)\big)-O(m).
$$
Indeed the geometric mean of the largest $a$ integers through $b$ is at least $b/e$, and $a\log(m/a)=O(m)$, with the zero case interpreted by continuity. Each selected depth has $m\ge t^{9/10}$. The additive costs sum to $O(tk)$ including rounding at every node. By (3) the total saving is $\Omega_\delta(tk^2)$. Counting codes up to this length proves (2) since all full permutation histories are equiprobable. The argument encodes the histories themselves, even if they were to produce the same matrix.

At width 16, for instance, a witness specifying the four child rows $(2,3,1,4)$ fixes all three images of $2$ at that node. Repeating the witness with different signs gives no new assignment. Keeping only one witness per tuple and encoding the set in sorted order is what saves the ordering cost.

## Turning two tree layers into a rank bound

Now $n=t^2$. Use independent normalized copies $F_y,G_b$ of $T/\sqrt t$, all of order $t$. The operator $F$ acts on the first digit at fixed $y$ and $G$ on the second at fixed first digit $b$. Put $M=\sqrt n\,GF$. The entry from $(a,y)$ to $(b,z)$ is $\sqrt n\,G_b[z,y]F_y[b,a]$, a sign. Orthogonality and regularity follow by composition. Use independent primed copies for $M'$.

Set $O=(M'/\sqrt n)^\top M/\sqrt n$. By cyclic permutation of invertible factors it is similar to $UV$, with
$$
 U=F(F')^\top,\quad V=(G')^\top G,\qquad
 U_y=F_y(F'_y)^\top,\quad V_b=(G'_b)^\top G_b .
$$
In particular $U$ preserves $y$ and $V$ preserves $b$. Define
$$
 D_0=\sum_{y,b}|U_y[b,b]|.
$$
With probability at least $1-\exp(-\Omega(n\log^2 n))$ one has $D_0\le n/100$. Indeed, if this fails at least $t/200$ of the independent blocks have diagonal absolute sum greater than $t/200$. In one block maximize $\operatorname{tr}(S F_y(F'_y)^\top)$ over the $2^t$ diagonal sign matrices $S$. Conditional on $F'_y$, each test is (2) against $S F'_y$. The union over signs and then subsets of bad blocks preserves the claimed exponent.

We have $|\operatorname{tr}(UV)|\le D_0$. In $\operatorname{tr}(UVUV)$ the terms where both occurrences of $V$ use the same $b$ sum to
$$
 \sum_b\operatorname{tr}(D_b V_b D_b V_b),
 \qquad D_b=\operatorname{diag}_{y}(U_y[b,b]).
$$
Their absolute sum after grouping by $b$ is at most $\sum_b\|D_b V_b\|_F^2\le D_0$.

Suppose $D_0\le n/100$ but $\operatorname{tr}(UVUV)>n/50$. The remaining terms sum to more than $n/100$. A uniform random split of the $b$ indices into $L,R$ retains each ordered off-diagonal pair with probability $1/4$ when the first index must be in $R$ and the second in $L$. Thus some split has
$$
 \operatorname{tr}(U V_R U V_L)>n/400,
$$
where $V_R$ retains only the blocks in $R$, zero elsewhere, and similarly for $V_L$. For a **fixed** split condition on $U,V_R$ and all $G'_b$ in $L$. Each principal $b$ block $C_b$ of $U V_R U$ has operator norm at most one. The last trace is a sum over $b\in L$ of independent terms
$$
 \operatorname{tr}(C_b (G'_b)^\top G_b)
 =\langle G'_b C_b^\top,G_b\rangle_F.
$$
Each is at most $t$ and (2) bounds the probability it exceeds $t/800$. At least $t/800$ such terms are needed. Union bounding over all splits and subsets costs at most $4^t$, yielding the same exceptional probability as before.

Finally $E=(I-O)^\top(I-O)=2I-O-O^\top$ is positive semidefinite and has the rank of $M-M'$. Outside the exceptional events,
$$
 \operatorname{tr}E\ge1.98n,\qquad
 \operatorname{tr}E^2=6n-8\operatorname{tr}O+2\operatorname{tr}(O^2)\le6.12n .
$$
Cauchy–Schwarz gives $\operatorname{rank}E\ge(\operatorname{tr}E)^2/\operatorname{tr}E^2>0.64n$, proving (1). Bounding only the first trace would allow a reflection with roughly half its directions fixed. The second trace is what excludes this case. Regularity itself forces at least the all-ones direction to be fixed.
