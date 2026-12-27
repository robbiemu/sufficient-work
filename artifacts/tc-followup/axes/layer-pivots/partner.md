# Paying the second projection from two singular values

This proves [estimate (3)](README.md#two-estimates). Use $D$, $C$ and $F$ from that note. Subscripts on matrices here refer to rows unless indicated otherwise. Normalize the lower singular value to one and write
$$
 N=Y(I+\delta Q),\qquad Y^\top Y=W,\quad YY^\top=P,\qquad
 Q\le W,\qquad 0<\delta\le1/500.
$$
Here $Y$ is the polar partial isometry, $W$ projects onto its row space and $Q$ is the orthogonal projection onto the upper right singular space. Put $H=YQY^\top$, the upper left projection. We will prove
$$
 e(N)\ge D(P)+\delta C(H).                                         \tag{8}
$$
Equality requires at most one nonzero per row of $N$. For $\delta=0$ this follows directly by summing row lengths.

Write $x_j=\|Y_j\|$, and use zero for terms with zero denominator. Define
$$
 L=\sum_j\|N_j\|,\qquad E=\|N\|_{1,e}-L,\qquad
 T=\sum_j\frac{\|Y_jQ\|^2}{x_j},\qquad
 \Omega=\|\mathcal O(Q)\|_*,
$$
with $\mathcal O$ deleting the diagonal. Testing row $N_j$ against $Y_j/x_j$ gives $L\ge\sum_j x_j+\delta T$. Thus we need to bound the shortfall of $T$ from
$$
 \|JYQ\|_*+\|(I-J)YQ\|_*
$$
for each coordinate cut $J$. The expression equals $\operatorname{rank}Q+F(H,J)$ since $YQ$ is a partial isometry onto $H$.

## The private Gram pays for $\Omega$

Set $c=(1+\delta)^2-1$ and $A=\mathcal O(N^\top N)=\mathcal O(W)+c\mathcal O(Q)$. The [off-diagonal estimate (2)](../stability.md#a-sharp-cost-certificate), [independently checked](../../reviews/stability/review.md#the-lower-certificate-and-budgets), applied to the rows of $N$ gives
$$
 E\ge \frac{\sqrt2-1}{1+\delta}\|A\|_* .
$$
To accommodate a private kernel let $F_+$ project onto the positive spectral space of $\mathcal O(Q)$. Since $A$ is traceless, the positive contraction $WF_+W$ gives
$$
 \|A\|_*\ge2\operatorname{tr}(WF_+W A).
$$
The $\mathcal O(W)$ term is nonnegative because $W\mathcal O(W)W=W(I-\operatorname{diag}W)W\succeq0$. Also
$$
 \begin{aligned}
 \|\mathcal O(Q)-W\mathcal O(Q)W\|_*
 &\le2\|(I-W)\operatorname{diag}Q\|_*\\
 &\le2\|(I-W)\operatorname{diag}W\|_*
 \le2\|\mathcal O(W)\|_*.
 \end{aligned}
$$
Here $WQ=Q$ and the diagonal of $Q$ is the diagonal of $W$ times a diagonal contraction. Since $2\operatorname{tr}(F_+\mathcal O(Q))=\Omega$,
$$
 \|A\|_*\ge c\Omega-4c\|\mathcal O(W)\|_*
 \ge c\Omega-4c(\|A\|_*+c\Omega).
$$
Consequently
$$
 E\ge\delta (\sqrt2-1)\frac{2+\delta}{1+\delta}
                \frac{1-4c}{1+4c}\Omega
 \ge .8\delta\Omega .                                               \tag{9}
$$
The prefactor decreases through the stated interval and exceeds $.8$ at $1/500$.

## A bound for pairs of diagonal matrices

Let $X_1,X_2$ be diagonal with entries $\cos u_i,\sin u_i$ for $u_i\in[0,\pi/2]$. For $X\succeq0$ put $B(X)=\|XQ\|_*-\operatorname{tr}(XQ)$. This function is nonnegative and sublinear. For a coordinate projector $K$ let $p_i$ run over the eigenvalues of its compression to $\operatorname{im}Q$. Then
$$
 \begin{aligned}
 B(K)+B(I-K)
 &=\sum_i(\sqrt{p_i}+\sqrt{1-p_i}-1)\\
 &\le\sum_i\sqrt{p_i(1-p_i)}
 =\|KQ(I-K)\|_*\le\Omega/2 .
 \end{aligned}
$$
The scalar inequality follows by squaring or rationalizing. For the equality, the nonzero squared singular values of the cross block are the nonzero eigenvalues of $KQK-(KQK)^2$. For the final inequality keep only the two off-diagonal blocks of $\mathcal O(Q)$, a nuclear norm contraction by subtracting its conjugate by $2K-I$ and halving.

Use $K_t$ selecting $u_i\le t$. Then $X_1=\int_0^{\pi/2}\sin t\,K_t\,dt$ and $X_2=\int_0^{\pi/2}\cos t\,(I-K_t)\,dt$. It follows that
$$
 B(X_1)+B(X_2)\le\tfrac12\Omega\int_0^{\pi/2}\max(\sin t,\cos t)\,dt
 =\Omega/\sqrt2.                                                    \tag{10}
$$

## Replacing the polar matrix by disjoint columns

Retain one largest absolute entry of $N$ in each row to get $N_0$. Then $\|N-N_0\|_{1,e}\le2E$. Indeed for a row with absolute sum $l$, length $m$ and largest absolute value $u$, $m^2\le ul$ gives $m\le(u+l)/2$. Also $\|N_0\|_{\rm op}\le1+\delta$ by disjoint columns.

Let $v=\delta/(1+\delta)$, $q_i=Q_{ii}$, and $h_i=\|(I-vQ)e_i\|$. Use
$$
 Z=N_0\operatorname{diag}(h_i),\qquad
 \Delta=\|Y-Z\|_*.
$$
Row lengths of $Z$ equal those of $N_0(I-vQ)$, and $Y=N(I-vQ)$. Therefore
$$
 \sum_j |x_j-\|Z_j\||\le2E,\qquad
 \Delta\le 2E+2\delta\Omega .                                      \tag{11}
$$
For the second estimate the entries discarded from the rows cost at most $2E$ after multiplication by the contraction $I-vQ$. The remaining difference costs at most
$$
 (1+\delta)\left[v\Omega+\sum_i(h_i-1+v q_i)\right].
$$
Rationalize $h_i-1+v q_i=v^2 q_i(1-q_i)/(h_i+1-v q_i)\le v^2 q_i(1-q_i)$. Also $\sum q_i(1-q_i)=\|\mathcal O(Q)\|_F^2\le\Omega$ since $-I\preceq\mathcal O(Q)\preceq I$. This gives (11).

Split $Z$ on $J,I-J$ and write $s_{li}$ for the length of column $i$ on side $l\in\{1,2\}$. Let $U_l$ contain the corresponding normalized columns, supported on that side, using zero columns when needed. Each $U_l$ is a contraction, and $\|U_1+U_2\|_{\rm op}\le\sqrt2$. We claim
$$
 T\ge\sum_i(s_{1i}+s_{2i})q_i-2\sqrt2\Delta-2E.                       \tag{12}
$$
In a row $j$ of side $l$ with sole entry $Z_{ji}=z\ne0$, multiply the inequality
$$
 \|Y_jQ\|^2/x_j\ge 2\operatorname{sgn}(z)(Y_jQ)_i-q_i x_j
$$
by $|z|/s_{li}\le1$. This is the norm-square bound against the signed vector $Qe_i$. Sum over rows. The first terms total $2\langle U_1+U_2,YQ\rangle$ and replacing $Y$ by $Z$ costs at most $2\sqrt2\Delta$. Replacing $x_j$ by $|z|$ in the subtracted terms costs at most $2E$ by (11). This proves (12).

Shorten each column of $Z$ longer than one to length one, giving $Z'$. The sum of removed lengths is at most $\Delta$ by testing $Z-Y$ against the normalized columns that were shortened, since $Y$ is a contraction. Thus $\|Y-Z'\|_*\le2\Delta$. With $s_i=\min(1,\sqrt{s_{1i}^2+s_{2i}^2})$ the two column lengths after shortening are $s_i\cos u_i,s_i\sin u_i$ for some angles in $[0,\pi/2]$. As $Q\le W$,
$$
 \sum_i q_i(1-s_i)\le\sum_i q_i(1-s_i^2)
 =\operatorname{tr}Q(Y^\top Y-Z'^\top Z')\le4\Delta.                  \tag{13}
$$
This uses disjointness of the columns of $Z'$ and the two operator norm bounds of one.

Replacing $Y$ by $Z'$ in the two cut nuclear norms costs at most $2\sqrt2\Delta$. Indeed the sum of the two cut norms of a matrix is at most $\sqrt2$ times its nuclear norm by testing against two contractions on disjoint sides. For $Z'$ the two norms are bounded above by $\|X_1Q\|_*+\|X_2Q\|_*$ with the angles just found, since the diagonal factors $s_i$ and the $U_l$ are contractions. By (10), (13) and (12),
$$
 \begin{aligned}
 \|JYQ\|_*+\|(I-J)YQ\|_*
 &\le 2\sqrt2\Delta+\sum_i q_i(\cos u_i+\sin u_i)+\Omega/\sqrt2\\
 &\le 6\sqrt2\Delta+\sum_i q_i(s_{1i}+s_{2i})+\Omega/\sqrt2\\
 &\le T+8\sqrt2\Delta+2E+\Omega/\sqrt2\\
 &\le T+25E+(.708+23\delta)\Omega .
 \end{aligned}
$$
The last line uses (11). By (9), $(1-25\delta)E\ge .76\delta\Omega$ while $.708+23\delta\le.754$. Thus $\delta$ times the shortfall of $T$ is at most $E$, strictly if $E>0$. This proves (8), including the necessary equality condition. Rescale by the lower singular value to get (3).
