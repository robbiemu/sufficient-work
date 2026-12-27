# When can a sender ignore its inactive coordinates?

The independent-sender frontier in the [pinned eight-bit review](../budget-gap/review.md) holds at every ceiling. At $B=20848/729$ its exact first loss is $B-16(\sqrt{3574}-54)/14$, about $21.98900446$. The best global price gives $15772/729$, a shortfall of about $0.35388787$. Four charged fields, independent randomness across the two senders and a single weight shared across tasks are essential parts of this statement. [Sender contract and equation (19)](../../lattices/menus.md)

For one active coordinate and any finite vector of observable, fixed inactive coordinates, the corresponding test has a sharp spectral form. At interior active means $m,n$, centered-interval selection ignores the inactive coordinates optimally exactly when

$$
 (s_a+m^2)(s_b+n^2)\ \ge\ \lambda_{\max}(H^{1/2}GH^{1/2}).
$$

Here $s_a,s_b$ are the active step variances and $H,G$ are the inactive covariance matrices. At an extreme feasible mean on either side, centered intervals always attain the minimum. The spectral test and its two-bit example below are new deductions awaiting independent review.

## Audit of the eight-bit frontier

In a field with step $h=2/3$, the four representatives of a uniform residue $R\in[0,h)$ are $R-2h,R-h,R,R+h$. The inactive dither $Z$ is centered, has variance $s=h^2/12=1/27$ and is independent of $R$. Conditional on $Z$, selection puts density at most $1/h$ on each of four disjoint translates of the residue interval. This follows from the conditional law of $R$ even for a rule consulting every observation on its side. If $M=\mathbb E[X\mid Z]$, the conditional probability of $|X-M|\le y$ is at most $2y/h$. Integrating $2y(1-2y/h)$ over $[0,h/2]$ gives $\operatorname{Var}(X\mid Z)\ge s$.

Write $m=\mathbb E X$ and $r=\mathbb E[XZ]$. Cauchy–Schwarz gives $r^2\le s\operatorname{Var}(M)$ and hence $\mathbb E X^2\ge m^2+s+r^2/s$. Write $n,q$ for the input field's corresponding moments. Independence across senders gives mean $mn$ for $XY+ZJ$. Its second moment minus the constant-center value $(m^2+s)(n^2+s)+s^2$ is at least

$$
 (r+q)^2+(n^2r^2+m^2q^2)/s+r^2q^2/s^2.
$$

Each feasible mean is in $[-1,1]$ by the extreme menu words. The unique word in an interval of length $h$ around that mean realizes the baseline. Every row and column can use its own fixed mean this way. Summation of the squared entries therefore gives simultaneous domination for both tasks, including against policies with dependencies within one sender. The independent replay also integrates every selector on the partition obtained by halving both the residue and the inactive interval. Among 65,536 pairs, 22,472 have opposite cross moments and 49 attain the baseline. [Checker](check.py)

For weight means $a,b$, fix $t=ab$ and write $R_0=a^2+b^2$, $p=R_0+2\epsilon t$, $K=R_0+2s$. The optimum magnitude of the input mean on the task $(4,4\epsilon)$ is $z=\min(1,4\sqrt p/K)$. Its loss is $32+sR_0+4s^2+Kz^2-8\sqrt p\,z$. With $t$ fixed, its derivative in $R_0$ is $s+z^2-16/K$ on the free branch, also the right derivative at $p=0$. On the clipped branch it is $s+1-4/\sqrt p$. Both are negative because $K\le2+2s$, $z\le1$ and $\sqrt p\le2$. At $4\sqrt p=K$ the derivatives agree. Increasing $R_0$ to $1+t^2$ thus improves both optimized losses strictly whenever $(1-a^2)(1-b^2)>0$. The endpoint $(1,t)$ realizes this value of $R_0$ and preserves the product $ab$.

Let $f(t)$ be the first optimized loss there. The second is $f(-t)$. With $K=1+t^2+2s$ the first input is $z=\min(1,4(1+t)/K)$. Differentiating its optimized loss gives $f'(t)=2t(s+z^2)-8z$. For $-1\le t\le0$ this is negative, including the one-sided derivative $-2s$ at $-1$. For $t\ge0$ the input equals one and the derivative stays negative. Thus $f(-t)$ strictly increases and $f(t)$ strictly decreases. With $L=13234/729$ and $H_0=23386/729$, the ceiling is infeasible below $L$. On $[L,H_0]$ the first optimum is $f(t)$ at the unique solution of $f(-t)=B$. Above $H_0$ it is $L$.

The second input clips to one for $t\le\theta=\sqrt{7-2s}-2$. On that side its loss is $c+(1+s)t^2+8t$, with $c=18310/729$, and $4+(1+s)t>0$ chooses the positive square root in the inverse. On $[\theta,1]$ the second input is $4(1-t)/K$. Multiplication by $K>0$ gives exactly the stated quartic and preserves uniqueness on that interval. For example $t=3/4$ gives input means $1,432/707$ and losses $57445/2916,259369961/8246448$. This point exercises the second branch.

For $0\le t\le1$ the excess $f(t)+f(-t)-2c$ is

$$
 2(1+s)t^2-\frac{[K-4(1-t)]_+^2}{K}.
$$

The positive part is at most $Kt$ because $K\le 2+2s<4$. For $0<t<1$ one has $K<2(1+s)$, so the excess is strictly positive. Equality occurs at $t=-1,0,1$. Consequently the equal price supports $D_1+D_2\ge2c$. Every global weighted-sum inequality holds on the line segment between the two extreme attaining pairs, so its implied first-loss bound at a ceiling on that segment is at most $2c-B$. This proves the exact global-price bound on $[L,H_0]$. Above $H_0$, pricing only the first task gives its minimum $L$. A fair common switch reaches the cited midpoint under an enlarged randomness contract. In equation (19), pricing at fixed inputs and then taking a constrained minimum preserves stream independence. [Earlier midpoint bound](../full-menu/budget-gap.md) · [General theorem](../../lattices/menus.md)

## A fixed inactive vector on each side

Consider one scalar target $\tau$ and squared error on $XY+Z^\top J$. The independent weight and input streams respectively see $(R_a,Z)$ and $(R_b,J)$. The fixed, centered vectors $Z,J\in\mathbb R^d$ have finite second moments $H,G$. Each active residue $R_i$ is uniform modulo its step $h_i>0$, independently of its own inactive vector. The active menu contains all representatives of that residue in a fixed centered interval of length $N_i h_i$, with $N_i\ge1$ an integer. Any measurable choice on its own side is admissible. The decoder retains the given inactive vector for every choice. A full coset field charges $\lceil\log_2 N_i\rceil$ bits. The vector statement also permits singular covariances and unbounded inactive laws.

Put $s_i=h_i^2/12$. The feasible active means form $I_i=[-(N_i-1)h_i/2,(N_i-1)h_i/2]$ by the extreme representatives. For any measurable $c(Z)\in I_a$, selecting the unique word in the interval of length $h_a$ centered at $c(Z)$ gives conditional mean $c(Z)$ and variance $s_a$. Residue-boundary ties have zero conditional probability. The same construction applies on the input side.

Fix $m\in I_a,n\in I_b$ and abbreviate $A_0=s_a+m^2$, $B_0=s_b+n^2$. Constant centers give loss

$$
 D_0=A_0B_0+\operatorname{tr}(HG)-2\tau mn+\tau^2.
$$

For arbitrary policies put $f=\mathbb E[X\mid Z]-m$, $g=\mathbb E[Y\mid J]-n$, $\alpha=\mathbb E f^2$, $\beta=\mathbb E g^2$, $r=\mathbb E[Zf]$, and $q=\mathbb E[Jg]$. The density argument gives $\mathbb E X^2\ge A_0+\alpha$ and $\mathbb E Y^2\ge B_0+\beta$. The independent-stream product expansion yields

$$
 D-D_0\ \ge\ B_0\alpha+A_0\beta+\alpha\beta+2r^\top q. \tag{1}
$$

Conditional intervals with centers $m+f,n+g$ attain equality. In particular the exact optimization in (1) uses all centered functions satisfying $m+f\in I_a$, $n+g\in I_b$ almost surely.

Set $\rho=\|G^{1/2}H^{1/2}\|_{\rm op}$. Then $|r^\top q|\le\rho\sqrt{\alpha\beta}$. Indeed Cauchy–Schwarz applied to any unit $v$ gives $|v^\top G^{1/2}r|^2\le\alpha v^\top G^{1/2}HG^{1/2}v\le\alpha\rho^2$. Applying it to $g$ and $r^\top J$ gives the result. Combining (1) with $B_0\alpha+A_0\beta\ge2\sqrt{A_0B_0\alpha\beta}$ and completing the square in $\sqrt{\alpha\beta}$ bounds the possible gain by

$$
 D_0-\inf D\ \le\ (\rho-\sqrt{A_0B_0})_+^2. \tag{2}
$$

In particular $A_0B_0\ge\rho^2$ suffices, including equality.

For sharpness suppose $\rho>\sqrt{A_0B_0}$ and both means are interior. Choose a unit top eigenvector $v$ of $G^{1/2}HG^{1/2}$. The centered function $u=(G^{1/2}v)^\top Z/\rho$ has variance one. Writing $r_u=\mathbb E[Zu]$ gives $G^{1/2}r_u=\rho v$. Thus $w=r_u^\top J/\rho$ has variance one and $(\mathbb E[Zu])^\top(\mathbb E[Jw])=\rho$. This construction uses only square roots of positive semidefinite matrices. If necessary, truncate the two functions, center them and normalize their variances. Convergence in $L^2$ gives bounded, centered, unit-variance choices whose displayed pairing $\kappa$ still exceeds $\sqrt{A_0B_0}$.

Use conditional shifts $f=\delta\sqrt{A_0}\,u$ and $g=-\delta\sqrt{B_0}\,w$. Both means have room on each side, so all sufficiently small $\delta>0$ give feasible centers. Their exact excess from (1) is

$$
 2\delta^2\sqrt{A_0B_0}\,(\sqrt{A_0B_0}-\kappa)+\delta^4 A_0B_0<0
$$

for sufficiently small $\delta$. At an extreme mean the corresponding conditional mean equals that extreme almost surely. Its shift and cross moment vanish, and (1) gives optimality of constant centers for any $H,G$. Hence when $N_a,N_b\ge2$ the universal test over all feasible mean pairs is exactly $s_a s_b\ge\rho^2=\lambda_{\max}(H^{1/2}GH^{1/2})$, by taking $m=n=0$ for necessity. A one-word menu makes its side's sole mean extreme. Pairwise sufficiency also gives simultaneous dominance in a Frobenius loss when all row-column pairs pass and each field uses its one fixed mean. Sharpness for a single pair concerns its own loss.

## A two-bit gain and two boundary cases

Use rectangular fine steps $(4,5)$ and coarse steps $(8,5)$ for one row and one input column. Each sends one bit. The inactive dithers are independent uniforms on $[-5/2,5/2]$. For target zero, $s_a=s_b=4/3$ and $\rho=25/12$. The best fixed centers are zero with loss $881/144$. Conditional centers $3Z/5,-3J/5$ lie within $[-3/2,3/2]$, inside the feasible $[-2,2]$. They give $\alpha=\beta=3/4$ and $r=-q=5/4$. Their loss is $50/9$, saving $9/16$ and attaining (2). This is the optimum over all means as well. Writing $x=\sqrt{A_0B_0}\ge4/3$, equation (2) gives $D\ge x^2+\rho^2-(\rho-x)_+^2$. This bound increases with $x$ and equals $50/9$ at $4/3$. The replay integrates the selected words over the two active residues and both inactive dithers.

For an extreme-mean example take $h_a=h_b=2$, $N_a=N_b=2$, $Z=U(1,1)$ and $J=V(4/3,0)$ for independent fair signs $U,V$. The noncommuting rank-one covariance matrices give $\rho=4/3$. At $m=1,n=0$ one has $A_0B_0=4/9<\rho^2$. The largest weight representative is forced almost surely, giving optimum $20/9$ at target zero. At $m=n=0$ the conditional centers $U,-V$ reduce the same target's loss from $17/9$ to $8/9$.

The replay also uses full-rank inactive vectors $Z=(U_1+U_2,U_2)$ and $J=(aV_1,-aV_1+V_2/2)$ with four independent fair signs. Their inner product is $aU_1V_1+U_2V_2/2$. For $a\ge1/2$ the two singular values of the pairing on centered unit-variance linear functions are $a,1/2$, so $\rho=a$. With active steps $2,4$ and two words on each side, $a=2/3$ reaches the threshold at zero means while $\operatorname{tr}(HG)>s_a s_b$. At $a=7/6$ centers $U_1/2,-V_1$ attain the full gain $1/4$ in (2), reducing the zero-target loss from $37/18$ to $65/36$.

Conditional uniformity of each active residue matters even at the spectral threshold. To see the boundary, let $X_0,Y_0$ be independent uniforms on $[-1,1)$ and use their residues modulo two in two-word menus with coarse interval $[-2,2)$. Set $Z=X_0$, $J=Y_0$. Each marginal active residue is uniform and $H=G=s_a=s_b=1/3$. With the usual zero centers, $X=X_0$, $Y=Y_0$, the loss for target zero is $4/9$. Keep $X=X_0$ and use the other input word on $|Y_0|>1/2$. Both active means stay zero and the loss falls to $1/9$. Here observing the inactive coordinate reveals the local residue. The example isolates the assumption needed for the conditional variance bound.

## Reproduction and scope

The [input hashes](inputs.sha256) pin the source manifest beginning 9f872b984798 and review beginning 8a5d49d3d4f4. The source replay also runs its ancillary five-bit and scale-nine arithmetic. The proof audit here addresses the eight-bit characterization and the new one-axis result. The checker uses Python 3.11 standard-library rational arithmetic. From the repository root run

~~~sh
python3.11 -B artifacts/tc-followup/reviews/active-axis/check.py
shasum -a 256 -c artifacts/tc-followup/reviews/active-axis/inputs.sha256
(cd artifacts/tc-followup/reviews/active-axis && shasum -a 256 -c SHA256SUMS)
~~~

This internal Codex review supports the pinned all-ceiling result for its fixed decoder. The vector criterion identifies the covariance condition permitting one active axis to ignore the observable inactive coordinates, and the two-bit example proves a strict loss improvement under a different aspect ratio. For multiple entries that miss the spectral test, the unresolved question is when one set of conditional row and column centers attains each favorable pairing simultaneously. This is a restricted part of the broader finite-rate distortion question. [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) · [Inputs](inputs.sha256) · [Replay output](check.txt) · [Artifact hashes](SHA256SUMS)
