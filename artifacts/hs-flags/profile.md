# Dependence on how the input mass is distributed

The [flat-input construction](spencer.md) depends on $\sqrt n\|u_i\|_\infty$. Here the predictor $C$ is itself a **sign Hadamard**. We replace that penalty by a logarithm of a fourth moment. In particular a few large coordinates no longer force a bad bound. We use the signed quadratic operation (5) and the discounted Taylor inequality (6) in that construction.

Let $n$ be dyadic, with bank size $m\ge1$ and integer error budget parameter $K\ge1$, both at most polylogarithmic in $n$. Use the same [charged model](../kh-sprint-2026-12-19/h1/scan.md#statement), with a near-linear circuit for $C$ including setup. Scale each nonzero input to a unit vector $u_i$ and keep zero inputs zero. All statements are for sufficiently large $n$.

## A fourth moment bound

Let $R\ge1$ be a power of two, at most polylogarithmic, with
$$
                        n\sum_j u_{ij}^4\le R
                  \quad\text{for every }i .
$$
In deterministic $\widetilde O(mn)$ work one can produce a single signing $s$ with
$$
                \max_i\|C\operatorname{diag}(s)u_i\|_\infty
                         \le 2^{16}\sqrt{\ln(2mR)} .               \tag{1}
$$
The proof also holds for norms **at most** one without renormalizing. For every supplied raw sign Hadamard $A$ within $nK$ entries of $C$, multiply the right hand side of (1) by $1+2K$. This uses $A=(AC^\top/n)C$ and the absolute row sum bound of [the predictor analysis](prediction.md#one-bank-on-one-supplied-table). This is simultaneous over the ball and needs no reads of $A$ after $C$ is known.

If only a fast **sign** predictor is given at distance $nK$, the [scalar correction](orthogonal.md) gives a suitable $C$ at the same distance bound, charging its observations. After this step the mask covers the whole ball around $C$. In this variant the choice of $C$ may depend on the observations.

For example, if $R$ and $m$ are bounded, the robust radius sufficient for sharp [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) is of order $n\sqrt{\ln n}$, even allowing coordinates of size $n^{-1/4}$. A single such coordinate with the remaining squared mass spread equally gives $R\le2$. For polylogarithmic $R,m$ a sufficiently small constant times $n\sqrt{\ln n/\ln\ln n}$ still suffices. The constant may depend on their log powers.

### Conventions for the walk

Round $u_i$ toward zero at mesh $1/n^2$, obtaining $v_i$. Write $w_{ij}=v_{ij}^2$ and stack $H_i=C\operatorname{diag}(v_i)$ into $H$. Each row on any set of $k$ coordinates has norm at most
$$
                \sigma_k=\min(1,(R k/n)^{1/4})                     \tag{2}
$$
by Cauchy–Schwarz. Use
$$
 L=\lceil\ln(1024mn)\rceil,\quad D=10^6 L^5,\quad
 \eta=\frac1{2^{16}(1+m)D^2},\quad
 \gamma=\sqrt{\ln(2mR)},\quad b=16\gamma^2 .
$$
Take the largest dyadic step size $h\le\eta/(128bDL)$. Start $x=0$. A coordinate of magnitude at least $1-\eta$ stays frozen until rounding. In each phase with initial live set $S$ of size $k>0$ move until at most $k/2$ remain, eventually freezing every coordinate.

At a step, from the remaining live positions exclude any column $j$ for which $\sum_i w_{ij}>8m/k$. Fewer than $k/8$ positions are excluded and they can return in later phases. On the resulting set $U$ we have $|U|>3k/8$ and
$$
       \|H P_U\|_{\rm op}^2
                   =n\max_{j\in U}\sum_i w_{ij}\le 8mn/k=\Lambda
$$
by orthogonality. For hot rows $J$ and required tolerance $d_*>0$ use
$$
 P=P_U(I-P_U H_J^\top H_J P_U/\Lambda)^a,\qquad
                 a=\lceil\Lambda (D/d_*)^2\rceil .
$$
When $J$ is empty use $P=P_U$ without constructing this power. By (8) of the [filtered direction argument](spencer.md#a-phase-and-its-filtered-direction), $P$ is a symmetric contraction supported on $U$ with $\operatorname{tr}P^2\ge|U|-|J|$ and $\|H_J P\|\le d_*/D$.

Take $g=P\xi$ from the signed quadratic operation on $P,HP$ and, when needed, the $m$ rows $(w_{ij} x_j)_j P$. Use the step $x\gets x+h g$. Thus
$$
       \|g\|_\infty\le D,\qquad
       \|Hg\|_\infty\le D\sigma_k,\qquad \|(Hg)_J\|_\infty\le d_* .
$$
The step stays inside the cube. The operation also ensures one prescribed quadratic form in $g$ is no greater than its mean for $P\varepsilon$ with independent fair signs. Choose the global sign last to make the linear term nonpositive. The forms and hot rows are specified below.

### Keep the discount while many coordinates remain

When $k>n/R$, use one exponential discount across **all** such phases. Use the step number within each phase only to bound its duration. Let $\ell$ count phases from zero, $p=(1+\ell)^{-2}$. For row $r$ of $H_i$ take
$$
 F_r(x)=\exp(-b\sum_j w_{ij}x_j^2)\cosh(\gamma H_{r,:}x),\qquad
 V(x)=\frac1{mn}\sum_r F_r(x)+p(1-\|x_S\|^2/k).
$$
Initially the mean is one, and the phase starts add at most $\sum_{\ell\ge0}(1+\ell)^{-2}<2$. Mark $r$ hot when $|H_{r,:}x|\ge200\gamma$, taking $d_*=ph/(1024 L)$. While $V\le 3$,
$$
 |J|\le6mn\,e^{-184\gamma^2}\le \frac{pk}{4096 bm}\le k/8 .         \tag{3}
$$
Indeed $\sum_j w_{ij}x_j^2\le1$, while $1+\ell\le2^\ell\le n/k<R$, $b\le16(2mR)$ and $2mR\ge2$.

With $t_i=\sum w_{ij}g_j^2$ and $d_i=\sum w_{ij}x_jg_j$, inequality (6) of the [two-cost walk](spencer.md#two-costs-of-motion) upper bounds each $F_r$ by its value, first derivative term and the following quadratic multiplied by $h^2 F_r$,
$$
                  4\gamma^2(H_{r,:}g)^2-(b/2)t_i+12b^2d_i^2 .
$$
The scalar row has norm at most one. The step bounds above give the same Taylor conditions.

Put $w_*=8m/k\le1/(96b)$ eventually. For $g=P\varepsilon$, the three squares have means bounded above by $\sum_{j\in U}w_{ij}$, below by $\sum_{j\in U}w_{ij}-w_*|J|$, and above by $w_*\sum_{j\in U}w_{ij}$ respectively. These follow from contraction, $\operatorname{tr}(P_U-P^2)\le |J|$ and $|x_j|\le1$. Consequently the mean quadratic is at most $(b/2)w_*|J|\le p/1024$. Combine all these quadratics at their displayed weights with the term $-p\|g\|^2/k$ in $V$. Since $\operatorname{tr}P^2\ge k/4$, the chosen step decreases $V$ by at least $ph^2/8$. This proves the induction and gives at most $24/(ph^2)$ steps per phase.

After the last threshold crossing in a coordinate the subsequent drift is bounded by summing $24d_* /(ph)$ per phase, hence below one over at most $2L$ phases. The crossing step costs at most $hD<1$. The peak at the end of this part is at most $200\gamma+2$. Resetting $F$ every time the live count halved could have charged this price a logarithmic number of times.

### Reset the cost once the fourth moment gives geometric decay

In the remaining phases $k\le n/R$. Write $\sigma=(Rk/n)^{1/4}$ and $y=H(x-x^0)$ with $x^0$ the new phase start. Put $\lambda=\ln(2mn/k)$, $\theta=\sqrt\lambda/\sigma$. After $s$ steps inside this phase keep
$$
         V_s=e^{-sh^2\lambda}\frac1{mn}\sum_r\cosh(\theta y_r)
                 +1-\|x_S\|^2/k .
$$
Mark rows with $|y_r|\ge 200\sigma\sqrt\lambda$ hot, with $d_*=h\sigma/64$. If $\sigma\le h/(1024DL^2)$ omit the cosh term and take $J$ empty.

Initially $V_s\le2$. While this holds and $s\le16/h^2$, at most $4mn e^{-184\lambda}\le k/8$ rows are hot. By (2), $h\theta D\sigma\le1/32$ and the cosh terms have relative quadratic upper coefficients $\theta^2(H_{r,:}g)^2$ with mean at most $\lambda$. Include them weighted by the **updated** discount and current cosh values in the score with $-\|g\|^2/k$. The discount pays the mean since $e^{-h^2\lambda}(1+h^2\lambda)\le1$. The linear part has nonpositive total by orientation. The decrease is at least $h^2/4$, proving both bounds by induction. This part also reaches a phase end if $k=1$.

A phase with hot tests adds at most $\sigma(200\sqrt\lambda+2)$ by the step bound at the crossing and the remaining drift. Phases without them add at most $16D\sigma/h$ each, less than one in total.

Number these remaining phases from $j=0$. Then $t=Rk/n\le2^{-j}$, so
$$
    \sigma\sqrt\lambda
       \le 2^{-j/4}\gamma+2\cdot 2^{-j/8}
$$
using $t^{1/8}\sqrt{\ln(1/t)}\le2$. The two geometric series with ratios $2^{-1/4},2^{-1/8}$ sum to less than 7 and 13 respectively. In particular the total peak so far is less than $2^{15}\gamma$.

### Rounding and cost

All coordinates are now near a sign. Use the [frozen-coordinate rounding](spencer.md#finishing-the-signs) at mesh at most $1/(2n)$ with
$$
                W=\sum_j (1/n+\sum_i w_{ij})a_j,
                 \qquad x_j=s_j(1-2a_j),
$$
where $s_j$ is the nearer sign before rounding. Round the $a_j$ down on the first mesh and on each doubling change the odd multiples by plus or minus the old mesh, maintaining $W$ nonincreasing by global orientation. Each row of $H$ on the changed coordinates has squared norm at most $W$ divided by the mesh. The scalar caps therefore cost less than one in all doublings by the geometric sum there. The first mesh costs at most one and restoring the actual inputs at most $1/n$. This proves (1).

The inverse step size and the number of steps are polylogarithmic. On any phase using the filter, $n/k$ is at most $R(1024DL^2/h)^4$ or $R$. Hence $\Lambda$ and the filter degree are polylogarithmic. The dyadic data and $1/\Lambda=k/(8mn)$ have common denominators of logarithmic bit length. The common denominators and numerator sizes after powers and steps have polylogarithmic bit length by the [same product accounting](spencer.md#work-and-scope). Only these rational rows are packed. The exponential, logarithmic and other real scalar weights operate outside the packed sums. This proves the charged bound.

## A bound from the mass on exceptional positions

For **any** bank choose a set $T$ of coordinates. Let $\alpha=\max_i\|u_i|_T\|_2$, and take any admissible $R$ covering the fourth moments off $T$. On its complement run (1) on the zero-extended restrictions. On $T$ use the [ordinary circuit selector](../kh-sprint-2026-12-19/h1/circuit.md) on the other zero-extended restrictions. Keep the selected signs separately on the two sets. The bound on the whole ball becomes
$$
           (1+2K)\left[2^{16}\sqrt{\ln(2mR)}
                    +\alpha\sqrt{2\ln(4mn)}\right] .                 \tag{4}
$$
This is useful when individual high coordinates are too large for the fourth moment bound but carry little total squared mass. All quantities in the test use only the bank and public parameters.

For a simple entropy condition take $p_{ij}=u_{ij}^2$ for nonzero inputs and $D_0=\max_i\sum_j p_{ij}\ln(n p_{ij})$, with zero terms contributing zero. Set $T$ to the union over the bank of positions with $np_{ij}>R$. Then $|T|\le mn/R$ and the fourth moment off $T$ meets (1). If $R>m$ then
$$
                \alpha^2\le\frac{D_0+\ln 2}{\ln(R/m)} .            \tag{5}
$$
Indeed, for $T$ nonempty group the relative entropy on $T$ and its complement by convexity of $x\ln x$. The result is at least $p_i(T)\ln(n/|T|)-\ln 2$ using the binary entropy bound. For instance $D_0=O(1)$ and polylogarithmic $m$ allow a sufficiently small constant times $n\sqrt{\ln\ln n}$ changes while meeting the sharp threshold. Take $R$ between $m\ln(4n)$ and $2m\ln(4n)$.

## Arbitrarily heavy coordinates revealed by a short batch

A different split allows most or almost none of the mass to be on the observed columns, independently for each input. Let $T$ be any known set of polylogarithmic size. This can be the union of the largest few entries of each input. Require the normalized nonzero restrictions **off** $T$ to meet the fourth moment hypothesis with the same $R$. There is no shape restriction on $T$.

Read all columns in $T$ of the actual $A$. Complete them with columns of ones elsewhere as a sign matrix with a near-linear circuit, valid without orthogonality. Apply [rounding with the Gaussian tail prefactor](../h-geometry/rounding.md) to the inputs restricted to $T$ and keep its signs there. Apply (1) independently on the complement using the normalized restrictions. Write $\alpha_i,\beta_i$ for the original norms on the two parts. For every completion within $nK$ of $C$ and agreeing on the observed columns, the peak on input $i$ is at most
$$
 \begin{aligned}
    &\alpha_i\sqrt{2\ln(mn)-\ln\ln(mn)}
                  +\beta_i\,2^{16}(1+2K)\sqrt{\ln(2mR)}\\
    &\qquad \le\sqrt{2\ln(mn)-\ln\ln(mn)
                        +2^{32}(1+2K)^2\ln(2mR)} .
 \end{aligned}
$$
This is sharp enough for HS whenever
$$
       2^{32}(1+2K)^2\ln(2mR)\le \ln\ln(mn)+2\ln4 .                \tag{6}
$$
In particular bounded $K,m,R$ suffice asymptotically. A fixed fraction on the observed part is easy by itself. The gain here is uniformity as the fraction approaches one. Replacing the first square root by the ordinary HS target would lose that conclusion in this calculation.

For example use the [sparse Walsh support](../kh-sprint-2026-12-19/h1/majority.md#sparse-input-minimum-distance-changes-can-destroy-every-common-mask) for $T$, and distribute any remaining norm uniformly off it. Then $n/(n-|T|)\le2$ eventually. With one input and $K=1$, all mixing proportions work for sufficiently large widths. At the all-sparse endpoint the no-read version can fail for every proposed mask. At the other endpoint the observations of $T$ are dispensable.

These bounds are asymptotic and the explicit constants are large. The input conditions are sufficient. For instance an input flat on $\sqrt n$ coordinates has fourth moment parameter $\sqrt n$. Removing polylogarithmically many of those coordinates still leaves a normalized tail of similar shape. The filter cost proof above does not cover that regime, even if a fast center is known. Uniform acquisition of good centers remains a [separate obstacle](prediction.md#if-prediction-works-on-every-table).
