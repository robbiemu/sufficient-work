# A common complete first reply for tables with small row correlations

Take two promised tables at the same [initial flat packet call](marginals.md#the-physical-request), with the same public data. Write $H,K$ for their normalized real orthogonal matrices after absorbing the input signs. Put
$$
 U=KH^\top,\qquad
 \alpha_j=\max_i |U_{ij}|,\qquad
 \Gamma=d^{-1}\sum_j\alpha_j^2,\qquad
 \lambda=\ln(100d),\qquad \gamma=\tau^2/(256\lambda).
$$
For sufficiently large orders, if $\Gamma=o(\gamma^7)$ there is **one complete common reply with no errors**. One may swap the tables in this condition. Since $1/\tau$ is polylogarithmic, any fixed power saving in $\Gamma$ suffices. The vector can depend on the pair. The proof does not give a low-cost procedure on one unknown table.

The method chooses row signs so that a Gaussian draw nearly solves $Hv=DKv$ for a diagonal sign matrix $D$. We first control most coordinate variances in both bases. We remove the few exceptional directions before drawing the Gaussian.

## Repeated signs in a matrix power

Take independent fair diagonal signs in $D$ and put $V=DU$. Write the matrix-valued Walsh expansion
$$
       V^k=\sum_{S\subseteq[d]}\chi_S A_k(S),
       \qquad \chi_S=\prod_{i\in S}D_{ii}.
$$
Only degrees at most $k$ occur. Let $T_k$ denote its degree-$k$ part, zero for $k>d$. For $k\ge1$ and $|S|=k$, the rows of $A_k(S)$ outside $S$ vanish. The columns of $A_k(S)U^\top$ outside $S$ also vanish. Indeed a degree-$k$ term uses $k$ different signs, with its last and first multiplications by $D$ fixing those output and input indices, respectively. Orthogonality and Parseval give
$$
                     \sum_S A_k(S)A_k(S)^\top=I .
$$

Measure random matrices in the norm $(\mathbb E\|\cdot\|_F^2/d)^{1/2}$. Multiplication on the left by $V$ is an isometry. In $VT_k$ the terms dropped to obtain $T_{k+1}$ are exactly the rows $i\in S$ of $UA_k(S)$ multiplied by $\chi_{S\setminus\{i\}}$. They are orthogonal in this norm because the row and the new character determine the old set. Using $P_S$ for coordinate projection, their total squared norm is
$$
 \begin{aligned}
 d^{-1}\sum_{|S|=k}\|P_S U A_k(S)\|_F^2
 &\le \frac{k^2}{d}\sum_{|S|=k}\sum_{j\in S}
                    \alpha_j^2\|e_j^\top A_k(S)\|^2
 \le k^2\Gamma .
 \end{aligned}
$$
For the first inequality expand each of the $k$ rows as a sum over $j\in S$ and apply Cauchy–Schwarz. Starting at $T_1=V$, the triangle inequality shows that $V^k-T_k$ has norm at most $\binom{k}{2}\sqrt\Gamma$.

Consider the diagonal in either the standard basis or the basis of columns of $H$. Its norm, using mean square over the basis and the signs, is bounded by the matrix norm above. For $T_k$ we can do better. In the standard basis use
$$
 |e_j^\top A_k(S)e_j|^2
 \le \|e_j^\top A_k(S)\|^2\|P_S Ue_j\|^2
 \le k\alpha_j^2\|e_j^\top A_k(S)\|^2 .
$$
In the other basis use $b=He_j$ and
$$
             |b^\top A_k(S)b|^2\le(k/d)\|A_k(S)b\|^2
$$
by row support. Parseval and $\Gamma\ge1/d$ bound both squared diagonal norms by $k\Gamma$. Combining with the dropped terms gives, in each basis $\mathcal B$,
$$
       \left(d^{-1}\sum_{b\in\mathcal B}\mathbb E|b^\top V^k b|^2\right)^{1/2}
                         \le k^2\sqrt\Gamma \qquad(k\ge1).
$$

## A covariance with bounded peaks

Set $t=1-\gamma$ and
$$
 C=(1-t^2)(I-tV)^{-1}(I-tV)^{-\top}
    =I+\sum_{k\ge1} t^k\big(V^k+(V^\top)^k\big).
$$
The series follows by multiplying geometric series and using orthogonality. Thus $0\preceq C\preceq (2/\gamma)I$ and in either basis the mean square diagonal error from $I$ is at most $16\Gamma/\gamma^6$, since $\sum_{k\ge1}k^2t^k\le 2/\gamma^3$. Choose signs where the sum of the two mean square errors is at most $32\Gamma/\gamma^6=o(\gamma)$. Then $\operatorname{tr}C=(1+o(1))d$, and only $o(\gamma d)$ basis vectors in the two lists have variance above $1.05$.

Project orthogonally off the span of $C^{1/2}b$ for those exceptional vectors, writing $P$ for the projection onto the complement. Set $X=C^{1/2}P C^{1/2}$. The trace lost is at most $(2/\gamma)\operatorname{rank}(I-P)=o(d)$. Every listed variance for $X$ is now at most $1.05$. Furthermore
$$
 (I-V)X(I-V)^\top\preceq (I-V)C(I-V)^\top\preceq 4\gamma I .
$$
Indeed $(I-tV)(I-tV)^\top=\gamma^2 I+t(I-V)(I-V)^\top$ and $(1-t^2)/t\le4\gamma$ eventually.

Draw $y$ centered Gaussian with covariance $X$. With probability tending to one,
$$
 \|y\|^2\ge0.9d,\qquad
 \max(\|y\|_\infty,\|H^\top y\|_\infty)\le1.6\sqrt\lambda,\qquad
 \|(I-V)y\|_\infty\le4\sqrt{\gamma\lambda}=\tau/4 .
$$
For the length, the variance of $\|y\|^2$ is $2\operatorname{tr}(X^2)=O(d/\gamma)=o(d^2)$. The other bounds follow by Gaussian tails and a union bound, since $1.6^2/(2\cdot1.05)>1$.

## From the draw to all physical bits

Use $a^2=s_0/(MW_N)$ and $v=(10a/9)H^\top y$, with the free register zero. Then $\|v\|^2\ge da^2$ and the two repetitions in each of $P$ packet copies supply $S/W_N$, using the packet notation again. The [promised-bin estimate](marginals.md#exact-common-means) gives $\max(1,|f|)a\le5/\sqrt{W_N}$. Thus both input and residual peaks are at most $(80/9)\sqrt{\lambda/W_N}<1$ eventually, including $c=1$. The two test vectors are $(10a/9)\beta\sqrt d$ times $y$ and $Uy$. Both fit the box by $\beta\sqrt d\le1$ and the last two peak estimates. Their magnitudes differ by at most $(10a/9)\tau/4<\tau$ in each position. This remains true at every halving.

Use the same flags on every public measurement, including all scales and edges. Clear the tiny internal registers. On each test copy or halving set a bit if either magnitude reaches $2\tau$ and clear it otherwise. Whenever set, both magnitudes are strictly above $\tau$. This verifies every bit on one common input and the exact compiled assignments for the two tables.

## A small example and a boundary

Let $H$ be normalized order-four Walsh and $K=H\operatorname{diag}(1,1,1,-1)$. Then $U=I-2ww^\top$ for the last column $w$ of $H$. Every entry has magnitude $1/2$. At power two the omitted constant term of $DUDU$ is $\operatorname{diag}(U_{ii})U=U/2$, of squared normalized Frobenius norm $1/4=\Gamma$. Tensor powers of this pair have $\Gamma=1/d$, so the conclusion applies at large orders.

At $K=H$ one instead has $V^2=I$ and the degree-two part vanishes. The common reply is immediate there. The bound on repeated signs does not handle arbitrary large row correlations.
