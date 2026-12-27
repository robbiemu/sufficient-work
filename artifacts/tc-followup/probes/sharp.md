# The orientation risk is sharp, and what improves it

A lead from a parallel reading of [AIRR #7](https://airr.science/papers/ARR-2026-0HQ2R1SJVK82Q9XV/) suggested checking a simplex and a fourth moment. The arguments here are independent. We do not assume the preprint's conclusions. Pair products sharing one vector need not be independent. Throughout, the assumptions hold **conditionally** as in [the orientation model](orientation.md), including any information used in ranking. These are distributional statements. Fitting to the same gradients cannot certify the assumptions.

## Almost all the mass Cantelli allows

At the actual 64-by-16 cutoff use query $(1,1,2)$, head the first two coordinates and invisible residuals in another $d$ coordinates. For $0<t\le 10^{-3}$ put $p=6-48t$. Use

* 15 rows $(t,t,t)$ and 47 rows $(-t,0,0)$,
* contenders $(p,t,0)+u$ and $(p,0,t)+v$.

Only the contenders have residuals. The head picks the first, full picks the second. Both include all 15 common winners. Indeed their scores are $1$ and $4/\sqrt{18}$ on the head and full metrics. The contenders have head scores $(p+t)/\sqrt{2(p^2+t^2)}$ and $1/\sqrt{2}$, and the full numerators are $p+t,p+2t$ with equal denominator $\sqrt{6(p^2+t^2+1)}$. The common losers have negative scores. The cuts are strict. Internal ties can be removed by arbitrarily small generic visible perturbations, preserving all strict inequalities below for each fixed $d,t$. The exact values use unperturbed rows. No observation depends on the residual directions.

Write $s=u^\top v$. For the two centered updates the visible contributions are $(3-t,12t,11t)$ and $(3-t,11t,12t)$, the hidden ones $(3u-v)/4$ and $(3v-u)/4$. Thus
$$
 X=Y=(3-t)^2+265t^2+(10-6s)/16,\qquad
 Z=(3-t)^2+264t^2+(-6+10s)/16.
$$
At $\rho=4/5,\lambda=1$, failure is exactly $s<-a$ with
$$
 a=1-\frac{8}{37}(6t-261t^2).
$$
Indeed $Z-\rho X=(37/40)(s+a)$. Both norms are positive. The predictor evaluates at $s=0$. Formula (13) is $1/(1+da^2)$.

Let $u$ be uniform on the vertices of a centered unit regular $d$-simplex. Independently let $v$ be uniform on their negatives. Each has mean zero and second moment $I/d$, by permutation symmetry in the hyperplane orthogonal to the constant vector in $\mathbb R^{d+1}$. Here $s=-1$ with probability $1/(d+1)$ and otherwise $s=1/d$. Hence failure has probability $1/(d+1)$, approaching the bound in ratio as $t\downarrow0$ at every fixed $d$. At $d=64,t=10^{-3}$, the predictor gives $0.896042$, the adverse cosine $0.799885$, the risk $1/65$ and its bound $0.0154223$. The limit at $t=0$ itself would lose strictness. The two laws can differ under the stated model. Even for identical laws, two independent draws from the signed orthonormal basis give failure $1/(2d)$.

## A fourth moment condition on individual pairs suffices

Use the notation of (13) and assume in addition
$\mathbb E (u_i^\top u_j)^4\le\kappa/d^2$ on every positive-length pair. For $\mu>0$, the same failure probability is at most
$$
             15\kappa V_1^2/(d^2\mu^4).                         \tag{14}
$$
Use the smaller of this and (13). The argument also works for other fixed linearized margins, including the ordering margins.

Write the centered margin as $\sum_{i<j}a_{ij}u_i^\top u_j$ with $a_{ij}=2J_{ij}r_ir_j$. Use $w_{ij}=|a_{ij}|$ in a symmetric matrix $W$ with zero diagonal. Let $S=\sum_{i<j}w_{ij}^2=V_1$, $H=\sum_{i<j}w_{ij}^4$, and $L$ the sum of $w_e^2 w_f^2$ over unordered distinct edges sharing a vertex. Write $T$ for the sum of $w_e^2 w_f w_g$ over triangles with one distinguished edge $e$, and $C$ for the sum of edge products over unoriented simple four-cycles, counted once.

On expanding the fourth power, a vertex of degree one gives zero by conditioning. Remaining terms are a quadruple edge, two double edges, a doubled edge in a triangle, or a simple four-cycle. Hölder bounds the absolute expectation of each product by $\kappa/d^2$. The sum of absolute coefficients is
$$
 H+3(S^2-H)+12T+24C.
$$
By $2w_fw_g\le w_f^2+w_g^2$, $T\le L$. Counting closed walks gives
$2H+4L+8C=\operatorname{tr}(W^4)\le(\operatorname{tr} W^2)^2=4S^2$.
Substitution bounds the sum by $15S^2-8H$. A failure forces the centered margin below or equal to $-\mu$. This proves (14).

For $K_i=I/d$ everywhere, the factor $15\kappa$ can be replaced by
$$
         \max\{\kappa,\ 3+6/d+6\sqrt{\kappa/d}\}.
$$
Distinct double edges have expectation $1/d^2$ even if they meet. A four-cycle gives $1/d^3$ by successive conditioning. For a doubled edge in a triangle, integrating the opposite vertex gives the third moment of its dot divided by $d$, bounded in magnitude by $\sqrt{\kappa}/d^{5/2}$ by Cauchy–Schwarz. Multiply the fourth moment by $d^2$ and use the walk bound again. This gives at most
$$
 (3+12/d)S^2+(\kappa-3-6/d)H
            +12(\sqrt{\kappa/d}-1/d)L .
$$
Here $\kappa\ge1$ in the nonvacuous case. Use $2L\le S^2-H$ and take the larger coefficient of $H$ and $S^2-H$.

## A sharp hierarchy for a single hidden pair

For every fixed integer $k\ge2$, suppose both directions are isotropic and $\mathbb E s^{2k}\le\kappa/d^k$ for fixed $\kappa>1$. For $a^2>1/d$,
$$
 \Pr(s<-a)\le\frac{\kappa-1}{(da^2)^k-kda^2+k-1}.              \tag{15}
$$
Apply Markov to $(ds^2)^k-kds^2+k-1$, nonnegative by convexity and increasing beyond $ds^2=1$. Its expectation is at most $\kappa-1$ since $\mathbb E s^2=1/d$. In the fourth moment case Cantelli on $ds^2$ strengthens the denominator to $(da^2-1)^2+\kappa-1$.

The **leading constant** $\kappa-1$ in (15) is attainable asymptotically as $a\uparrow1$. Keep $u$ on the simplex and take odd $d$. In the simplex hyperplane choose $v$ independently, usually uniform on balanced sign vectors divided by $\sqrt{d+1}$, and with probability $\eta$ uniform on the negative simplex. Both components have mean zero and second moment $I/d$ by permutation symmetry and unit length. The vertices of the original simplex are the normalized centered coordinate vectors. Hence on the balanced component $|s|=1/\sqrt d$ exactly. On the negative simplex the normalized moment is
$$
  R_{k,d}=\mathbb E(ds^2)^k=(d^k+d^{1-k})/(d+1).
$$
Choose $\eta=(\kappa-1)/(R_{k,d}-1)$ for sufficiently large $d$. Then the pair attains the moment cap, and the exact failure probability is
$$
  \eta/(d+1)=(\kappa-1)/(d^k+d^{1-k}-d-1).
$$
Along any such odd dimensions and $t\downarrow0$ this has ratio tending to one against (15). In particular the improvement to order $d^{-2}$ in (14) cannot be improved in general at a fixed positive margin. For $\kappa=1$ the squared dot is constant. The moment hypothesis really changes the family. The original negative-simplex example has fourth moment of order $d^{-1}$.

[Exact arithmetic checks](sharp.py) · [Transcript](sharp.txt)
