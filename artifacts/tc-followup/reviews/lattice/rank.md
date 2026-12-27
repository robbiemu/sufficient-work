# Which deficient ranks admit the exact gauge frontier?

The full-rank hypothesis in the [gauge theorem](../../lattices/frontier.md) can be weakened. Suppose both input batches span the same subspace $U$ and $U\oplus\ker A=\mathbb R^k$. Write $r=\operatorname{rank}A$. For $r>0$ use the $r$ positive singular values of the weighted product concatenation and the $r$ smallest eigenvalues of $S_\lambda$ in (2). Keep $c_\lambda=\operatorname{tr}S_\lambda$ over all $k$ noise directions. In (3) use $t_-=\min_i\sigma_r(C_i)$ and $t_+=\max_i\|C_i\|_{\rm op}$. The same sufficient finite-field test, all-budget formula and deterministic attainment follow. If $r=0$ under these hypotheses, both factors vanish and $D_i=c_i$.

There is an exact boundary behind this statement. At one price let $B_*=[\sqrt\lambda B_1,\sqrt{1-\lambda}B_2]$, $C_*=AB_*$ and $t=\operatorname{rank}C_*$. Before imposing field ranges, the support infimum is always
$$
c_\lambda+2\sum_{j=1}^{t}\sigma_j(C_*)\sqrt{s_j}.
$$
An invertible gauge attains it exactly when $\operatorname{rank}A=\operatorname{rank}B_*=t$. Attainment of this formula at both endpoints and one interior price therefore requires the common complement $U$ above. Equality of the three ranks at each endpoint gives complementarity for each batch individually. Equality at the interior price forces their two spans to coincide.

## Proof

Write $Z=GP^{-1/2}$, $M=AZ$ and $N=Z^{-1}B_*$. The price above $c_\lambda$ is $\operatorname{tr}(S_\lambda M^\top M)+\|N\|_F^2$, with $MN=C_*$. Put $d=\operatorname{rank}A$ and let $z_1\ge\cdots\ge z_d>0$ be the positive squared singular values of $M$. The residual $N-M^+C_*$ has columns in $\ker M$, orthogonal to the columns of $M^+C_*$. Rearrangement on $\operatorname{im}M$ and on the right axes gives the lower bound
$$
\sum_{j=1}^t \left(s_jz_j+\frac{\sigma_j(C_*)^2}{z_j}\right)
 +\sum_{j=t+1}^{d}s_jz_j+\|N-M^+C_*\|_F^2 .
$$
Every $s_j$ is positive. Equality with the displayed infimum forces $d=t$, $N=M^+C_*$ and consequently $\operatorname{rank}B_*=t$.

For sharpness, take the balanced spectral factor $M_*$ with image $\operatorname{im}C_*$, the indicated left and right axes and squared singular values $\sigma_j(C_*)/\sqrt{s_j}$. Write $N_*=M_*^+C_*$. Let $F=\operatorname{im}B_*\cap\ker A$ and split $\operatorname{im}B_*=D\oplus F$ and $\ker A=F\oplus H$. Complete $D\oplus F\oplus H$ by a subspace $E$. The restriction of $A$ to $D$ is bijective onto $\operatorname{im}C_*$. Map the active right space of $M_*$ to $D$ by $(A|_D)^{-1}M_*$. Split its orthogonal complement into spaces of the dimensions of $E,F,H$. Map these isomorphically to $E,F,H$, scaling the first by $\epsilon$, the second by $1/\epsilon$ and the last by one. The resulting $Z_\epsilon$ is invertible. We have $AZ_\epsilon\to M_*$ and $Z_\epsilon^{-1}B_*\to N_*$. Indeed the $D$ components of the original inputs have the exact prescribed active coordinates and the $F$ coordinates shrink by $\epsilon$. If the three ranks agree, $E$ and $F$ have dimension zero and the construction attains equality immediately. The unrestricted infimum here concerns the priced inputs. Field feasibility has to be checked for every transmitted vector, including an unpriced batch.

For the stated finite-field extension, $\operatorname{im}C_i=\operatorname{im}A$ for both tasks. Every optimal pair of spectral frames lifts to a single invertible $Z$ by the construction with $D=U$. Each actual normalized input is $N_i=M^+C_i$. On the common image the positive singular values of the optimizer $M$ lie in $[h_-,h_+]$ from the modified test. Weight rows of $MP^{1/2}$ have norm at most $h_+\sqrt{\lambda_{\max}P}$. A column of $P^{-1/2}M^+C_i$ has norm at most $\|C_i[:,j]\|/(h_-\sqrt{\lambda_{\min}P})$. This includes every tied frame, and the compact interval proof applies to the spectral factors. The arbitrary invertible extension on the unused space never enters a transmitted center.

## Identical products with different attainment

Take $k=2$, three weight rows and three input columns per task. All fine steps are two and all coarse steps are twenty, so $P=Q_i=I$ and the nine fields cost 63 bits. The batches have only their first entries nonzero, equal to four and one respectively. First let the top two rows of $A$ form $I_2$ and the last row be zero. With $G=\operatorname{diag}(1,\epsilon)$ and $0<\epsilon\le1$, all fields pass the exact range test and the losses are $(19+\epsilon^2,4+\epsilon^2)$. The necessity proof makes the second floor four infeasible for every invertible gauge.

Now give $A$ the single nonzero row $(1,1)$ in the first position. This gives the same two products, noise covariances and field sizes. The input span complements $\ker A$. The invertible gauge with rows $(1,1),(0,-1)$ attains $(19,4)$ inside the same fields. Thus a range check alone cannot restore an optimizer after deleting the rank assumption. [Exact decoder replay](check.py) · [Output](check.txt)
