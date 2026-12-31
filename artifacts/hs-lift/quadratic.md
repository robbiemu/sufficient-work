# Common first and second moments of the entire reply

Use the [initial flat packet call](marginals.md#the-physical-request) at a fixed public trial, with $\lfloor N^{3/4}\rfloor$ extra errors. For each promised $A$ there is a distribution on legal replies whose **entire vector of moments of degree at most two** is the same across tables. In particular no real quadratic threshold of the $N$ bits, with any fixed tie decision, is forced to take opposite values. This allows arbitrary pair coefficients, including a comparison of two products of counts. It gives no common law of the complete word.

## Removing the measured edge correlations

Use the [sign draw and formal bits](marginals.md#exact-common-means) $v=a\varepsilon$. Call the $Ev$ bits and their copies and halvings test bits. Every other bit is constant or affine in one $\chi_{jk}=\varepsilon_j\varepsilon_k$ for distinct $j,k$. Indeed an edge magnitude is a scaled $|\varepsilon_j\pm b\varepsilon_k|$ at public grid value $b$. Loops and pairs of repetitions of the same input give constants. Let $G$ be the simple graph of all distinct measured input pairs after identifying repetitions. Its maximum degree $D$ is polylogarithmic since each packet shift is a permutation and there are two repetitions and polylogarithmically many shifts.

Put $R=A\operatorname{diag}(\sigma)$. Each formal test bit $F_i$ in row $r$ is a public absolute threshold of $\sum_j R_{rj}\varepsilon_j$. All its first moments and all test-test moments are independent of $A$. For the same row use the same sum, and for distinct rows multiply the signs by the first row. The sums become $X+Y,X-Y$ with independent sums $X,Y$ of $d/2$ signs because the rows agree on exactly half the columns.

In the space of functions of the signs with mean-square norm, the orthogonal projection of $F_i$ onto the span of the measured $\chi_{jk}$ is
$$
 P_i(\varepsilon)=c_i\sum_{\{j,k\}\in G}R_{rj}R_{rk}\chi_{jk},
 \qquad |c_i|\le\binom d2^{-1/2}\le2/d .
$$
Indeed after absorbing the row signs the threshold is symmetric. The pair coefficients are all equal, and the **full** $\binom d2$ pair functions are orthonormal. The projection has mean zero.

Take one independent copy $\varepsilon'$ shared by all test bits. For $\lambda=d^{-1/3}$ prescribe the following formal probabilities
$$
 h_i=(1-\lambda)\big(F_i-P_i(\varepsilon)+P_i(\varepsilon')\big)
        +\lambda/2 .
$$
Use $h_i$ for the test means and products of these expressions for distinct test bits. Keep all public bits unchanged. The mixed moments with public bits are common because the measured projections have been removed. For two distinct test positions, including two copies of one signal, the product before the affine rescaling has expectation
$$
 \mathbb E[(F_i-P_i)(F_j-P_j)]+\mathbb E[P_iP_j]
     =\mathbb E[F_iF_j].
$$
The independent copy restores exactly the covariance lost by projection. Thus these formal moments are common. For a repeated index use the first moment since a bit squares to itself.

## Realizing the moments within the budget

Flipping one input sign changes $P_i$ by at most $4D/d$. The bounded differences inequality gives
$$
 \Pr(|P_i|>\lambda/4)\le
 2\exp\big(-d^{1/3}/(128\max(1,D)^2)\big).
$$
This follows by exposing the signs in order, with each martingale difference in an interval of length at most $4D/d$, and applying the exponential bound for bounded variables. Both sign arrays satisfy these bounds on all projections except with probability $d^{-\omega(1)}$. The original sign witness also fails feasibility with probability $d^{-\omega(1)}$.

On success $0\le h_i\le1$ and $|h_i-F_i|\le\lambda$. Draw test bits independently conditional on both sign arrays with these means. If $Z$ bits changed, then $\mathbb E[2^Z\mid\varepsilon,\varepsilon']\le\exp(N\lambda)$. Since $N=\widetilde O(d)$, exceeding $\lfloor N^{3/4}\rfloor-2$ changes has probability $d^{-\omega(1)}$. On any failure, including excess changes, substitute a fixed feasible error-free report for that table. Such a report exists by the promise.

The resulting legal distribution has two errors to spare. Its moments differ from the common formal moments by $d^{-\omega(1)}$ uniformly. Indeed conditional products give the formal moments on the good sign draws before the budget check. On discarded sign draws $|P_i|\le D$ by the coefficient bound, so even formal products have only polylogarithmic size. On excess changes all actual bits are bounded.

## Exact correction with two more errors

Recode the bits as signs $x_i=2b_i-1$. Denote the current means and distinct pair moments by $m_U=\mathbb E\prod_{i\in U}x_i$ for $1\le|U|\le2$, and the corresponding common targets by $t_U$. The maximal error $\eta$ is still $d^{-\omega(1)}$.

Independently choose a subset $T$ of at most two indices uniformly among $L=1+N+\binom N2$ choices. Write $p_U=\Pr(T\cap U=\varnothing)$. Our new common targets are $p_U t_U$. Overwrite just the coordinates of $T$, independently of the old word.

* For $T=\{i\}$ give the new sign mean $b_i'=L p_i(t_i-m_i)$, using single indices for singleton subscripts.
* For $T=\{i,j\}$ give the two signs fair marginals and product mean
  $b_{ij}'=L p_{ij}(t_{ij}-m_{ij})-b_i'm_j-b_j'm_i$.

The required biases have magnitude at most $3L\eta<1$. A fair first sign times an independent sign of mean $b_{ij}'$ gives the second sign in a pair. Each singleton mean becomes $p_i m_i+b_i'/L=p_i t_i$. Each pair moment becomes
$$
 p_{ij}m_{ij}+(b_i'm_j+b_j'm_i+b_{ij}')/L=p_{ij}t_{ij}.
$$
Overwrites of a pair meeting just one of these two indices contribute zero by fairness. Every outcome still has one common boxed witness within the total budget. Returning to bits preserves equality of all degree-two moments, proving the threshold claim by taking expectations on the two finite reply sets.

The independent copy matters even for two duplicated bits. If $F_i=F_j$ has nonzero measured projection, simply subtracting it would lower the formal product expectation by $\mathbb E[P_i^2]$. More generally the inner product of projections from different rows can depend on the table. The argument controls degree two and makes no claim for arbitrary functions of pair statistics or for later calls.
