# Clipping the overflows that occur on scored trials

The [moment estimate](moments.md) allows a few large coordinates. Here we try to correct those coordinates, keeping the score equations. The procedure either **obtains the scored move** or localizes a failure to a particular measured set of overflowing inputs and tests. With the same ingredients it can answer [full grids](slices.md) at arbitrary promised moving centers, subject to a corresponding test on the coefficient space. Both results are conditional.

Assume the [inverse-log flag solver](fixed.md#result), with fixed powers chosen sufficiently large as in the moment estimate. Fix an inverse-polylogarithmic $0<\eta\le1/8$ and any constant $B>0$. We obtain the following alternative in deterministic charged $\widetilde O(md)$ work per scored request, at dyadic orders.

* Return a move meeting [all four motion bounds](../hs-transcripts/motion.md#paying-for-a-list) with an inverse-polylogarithmic squared length fraction.
* Report actual overflowing positions in a scored trial and an observed small projection. For some subset of these positions the tangent projection restricted to that subset has **least singular value** in $(M^{-3},4\eta]$, where $M=\Theta(md)$. There are at most $M/(\log M)^B$ reported positions, with input positions counted at the repetition rate of the trial. We locate the containing set and prove existence of the subset. We do not compute the subset or a singular decomposition.

Thus excluding this intermediate range on the specified restrictions suffices for near-linear sharp [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) under the flag hypothesis. An arbitrary number of exact or extremely small dependencies is allowed, provided the exclusion holds also on subsets. The [earlier alternating](../hs-transcripts/alternating.md) and [fractional](../hs-transcripts/fractional.md) results used a contraction on small supports or counted exceptional singular values, and used a loose selector for rounding. Here the test concerns only the overflows reached by the procedure. Even a failure of the spectral condition need not stop the algorithm. We try different weights and measure the resulting corrections. A [last variant](#just-bounded-products) uses bounded products alone given a signed subtotal, with a different failure test.

## A restricted singular value from a signed error

Let $P$ project orthogonally onto a real subspace $U$. Suppose $e$ is a unit vector supported on $I$ and there exists $v\in U$, $\|v\|_2\le R$, with
$$
                   v_i\operatorname{sign}(e_i)\ge\Delta>0
                              \quad(e_i\ne0).
$$
Write $P|_J$ for the map from vectors supported on $J$ to their projections in the **whole** ambient space. Its squared singular values are the eigenvalues of the principal matrix $P_{JJ}$. If $\beta>0$ satisfies $4|I|R\beta\le\Delta$, there is a nonempty $J\subseteq I$ with
$$
                 \beta<\sigma_{\min}(P|_J)\le2\|Pe\|_2.             \tag{1}
$$

Start with $f=e$. While some unit $h$ on its current support has $\|Ph\|\le\beta$, orient $h$ so that $\langle f,h\rangle\ge0$. Move to $f+t h$ for $t\ge0$ until the first coordinate vanishes. Indeed while signs are preserved,
$$
 \Delta t\le\Delta\|f+t h\|_1\le\langle v,f+t h\rangle
                           \le R(\|Pf\|+t\beta).
$$
Thus the endpoint occurs by $t=2R\|Pf\|/\Delta$. The norm cannot decrease and the projected norm grows by a factor at most $1+2R\beta/\Delta$. In at most $|I|$ steps the cumulative factor is below two. The final support proves (1). These deletions are only for the proof. In particular multiplying the number of dependencies by the cost of solving one system is unnecessary.

For example take independent pairs $(u_i,-u_i)$ as in the [Walsh slice](carry.md#a-walsh-slice-and-a-four-coordinate-example). On each full pair the restriction has a zero singular value. Any overflow from common clipping of the two entries is itself in the subspace and projects with no loss. Singletons have singular value $1/\sqrt2$. A spectral test demanding positive definiteness on the full reported set would miss this case.

## A measured correction

Here are details shared by the two applications. Use an ambient dimension $O(N_0)$ and an affine space $x_*+U$. Some coordinates are monitored, with fixed scales $s_i\ge1$. Use the Euclidean norm throughout. A computed starting point is within $N_0^{-10}$ of this space. Its norm and that of $x_*$ are at most $O(\sqrt{N_0})$. Assume $|x_{*,i}|\le s_i/4$ on monitored entries. Put
$$
 L=\left\lceil64\eta^{-2}\ln(64N_0)\right\rceil,\qquad
 b_j=3/4+j/(16L),\qquad
 H=\sqrt{N_0}/(\log N_0)^A .
$$
Choose the fixed exponent $A$ so $L^2 H^2=o(N_0/(\log N_0)^B)$. Require that the starting excess above $s_i/2$ have Euclidean norm at most $H/4$. We will also choose $A$ large enough that $LH$ is negligible compared with the length to be preserved.

At step $0\le j\le L$ write $x$ for the current computed point. Clip monitored entries to $[-s_i b_j,s_i b_j]$ and leave others alone. Let $e$ be the difference of $x$ and the clipped point and $I$ its support. Finish if $\|e\|\le1/32$. Otherwise try the following correction for $\kappa=1,2,4,\ldots$ through the first power at least $N_0^2$. Set $D=I_{\rm amb}+(\kappa-1)1_I$ with a diagonal mask $1_I$. Solve for
$$
            d\in U,\qquad P(Dd-\kappa e)=0 .                       \tag{2}
$$
This minimizes $\|d-e\|_D^2$ over $U$. Use a computed $\widehat d$ within $N_0^{-10}$, including rounding. Accept the first satisfying both
$$
   \|\widehat d\|\le H,\qquad
   \|\operatorname{excess}_{b_{j+1}}(x-\widehat d)\|
                       \le (1-\eta^2/16)\|e\| .                    \tag{3}
$$
Here excess uses the same coordinate scales. Update $x\gets x-\widehat d$. At $j=L$ termination already follows from the earlier tests. Rounding to fixed dyadic grids of sufficiently high polynomial denominator can be included in the solve, keeping $x$ on a common grid.

At all times $x$ is within $(L+1)N_0^{-10}$ of an exact point $\bar x\in x_*+U$. Subtract the **exact** solutions of (2) for the computed $e$ from the exact initial point. Errors add even though different errors could have given different support sets. The move budget keeps $\|\bar x-x_*\|=O(\sqrt{N_0})$. Each starting overflow costs $s_i^2/16$ against the squared starting excess. At a subsequent step an overflow requires a change of at least $s_i/(16L)$ from the preceding **clipped** point. The total Euclidean change from that point is at most $\|e_{\rm old}\|+H\le2H$. Therefore
$$
                           \sum_{i\in I}s_i^2
                        \le 1024 L^2 H^2 .                         \tag{4}
$$
Success gives $|\bar x_i|<s_i$ on every monitored coordinate. The step count follows by iterating (3) from $\|e_0\|\le H/4$.

If all trials fail, the $\kappa=1$ trial gives $\|Pe\|<\eta\|e\|$. Otherwise its direction has norm at most $H/4$ and the distance to the old clipped point after the exact step is
$$
                           \|(I_{\rm amb}-P)e\|
                              \le\sqrt{1-\eta^2}\|e\|.
$$
The larger box and the error in the solve still allow (3). The measured projection from this trial has norm below $2\eta\|e\|$. The vector $\bar x-x_*$ has the signs of $e$ with margin at least $1/3$ on $I$. Apply (1) with $e/\|e\|$, $\beta=N_0^{-3}$, $R=O(\sqrt{N_0})$ and $\Delta=1/3$, valid eventually. This even gives the upper bound $2\eta$ on the singular value. The weaker $4\eta$ suffices using just the measured projection with a safety margin.

## The scored trial itself

Use [the moment construction and its score estimates](moments.md#keeping-the-score) with $p=4$ and sufficiently large fixed excess exponent. We keep its notation for the [dense trials](../hs-actions/dense.md#scored-motion-with-no-wide-output-test). In the chosen largest trial let $k$ be the retained input size, $h=\lfloor M/k\rfloor$ and
$$
       F=(L_{\rm sc}-\lambda'I_k)/\omega,\qquad
       E v=\big((A_{\rm raw}(V_i\odot v))_i,(U_i^\top v)_i,0\big).
$$
Here $L_{\rm sc}$ is the rounded score in $k$ units. Use $g$ the largest power of four at most $h$, so $M/8\le gk\le M$. Take $N_0=M$ and work on the logical graph
$$
               Jv=(\sqrt g\,v,\sqrt g\,Fv,Ev),\qquad U=\operatorname{ran}J .
$$
Use $x_*=0$. Monitor just the **first and third** blocks with scales $\sqrt g$ and one respectively. In particular the intermediate singular value condition involves the principal submatrices of
$$
                    P=J(J^\top J)^{-1}J^\top
$$
on the overflowing inputs and physical tests, including the separate offset tests. There is no test of an internal register of the compiler, a whole spectral bin or a projection diagonal. Equation (4) charges $g$ for each overflowing input, within a factor four of $h$.

The moment result gives a nearby exact tuple with
$$
        \|v\|^2\ge\theta k/500,\qquad \|Fv\|\le\sqrt k,
                            \qquad \|Ev\|^2\le3h\|v\|^2,
$$
where $\theta$ is the inverse-polylogarithmic parameter of the dense trials. Also $\|v\|=O(\sqrt k)$ by the repeated packet. Thus $\|Jv\|=O(\sqrt M)$. The input packet has $h$ copies of $v$ and the test register stores $Ev$ itself. The Euclidean excess above $s_i/2$ on the monitored entries is bounded by the excess on these packets, at most $\sqrt n/\ell^b$ plus the error of reaching the exact tuple. Here $n/M$ is bounded by a fixed log power **before** choosing $b$ and $\ell$ is the log parameter of the moment estimate. Choose $A$ also large enough that $LH=o(\sqrt{\theta M})$, then $b$ large enough for the required $H/4$. The initial vector can be formed by reading and rounding the $v$ slots and computing $J$ on them. Take the moment residual exponent sufficiently large for the polynomial gain of $J$ and the desired precision. This uses the [bounded products](fixed.md#result) already paid for by the hypothesis.

After success the exact nearby graph point $Jv'$ has
$$
 \|v'\|_\infty,\ \|Ev'\|_\infty\le1,\qquad
                 \|v'\|^2\ge\theta k/1000,\qquad
                 \|Fv'\|\le2\sqrt k .
$$
Indeed its movement is at most $LH+o(1)$ in graph norm. Hence the score quotient in $k$ units is at most
$$
       \lambda'+\omega\,\|Fv'\|/\|v'\|
        \le 2\mu-\Delta+\delta\Delta/4
                 +6\delta\Delta\sqrt{1000/\theta}
        \le 2\mu-\Delta/2
$$
using $\delta^2/\theta\le 2\cdot10^{-7}$ from the dense argument. Here $\Delta$ denotes the trial bin endpoint. Divide the computed first block by $8\sqrt g$. The nearby graph error is $O(LM^{-10})$, the norm of the rounded score in $k$ units is $O(k)$ and each test row has norm at most one. The [original rounding margins](../hs-actions/dense.md#extracting-a-move) therefore give the requested peaks, squared length fraction and score in the original support units. The [cumulative walk](../hs-transcripts/motion.md#paying-for-a-list) applies if all requests succeed. A failed test alone says nothing about whether the desired direction exists.

For (2) solve $J^\top D J\,w=\kappa J^\top e$ and use $d=Jw$. The normal matrix has smallest eigenvalue at least $g$ and polynomial norm. Multiply the system through by $\omega^2$ to use only dyadic coefficients. Compute the right hand side by bounded products and round to sufficiently high polynomial precision. Both the forward and transpose circuits use the [parallel gates](../hs-cube/equations.md#arithmetic-on-the-vectors) for all input labels and the supplied table, with a bounded number of raw transforms on a path. Padding by an identity gives a square solve of dyadic side $O(M)$. The [fixed-action solve](fixed.md#more-than-products) thus gives the required accuracy in $\widetilde O(M)$ charged work. The accuracy absorbs a final application of $J$ on a rounded argument. This uses the inverse-log flag hypothesis for the solve in addition to the ordinary products. There are only polylogarithmically many trials and solves, including all setup.

### When the reweighting helps

Take $d=m^2$ a large power of four, $m$ a power of two. Use normalized Walsh $H_d$, one flat row $V_1=\mathbf1/\sqrt d$, zero offsets and zeros for all other bank rows. Put uniform weight on the first label's rows, split between signs. The diagonal screen retains all $k=d$ inputs and $L_{\rm sc}=0$. Take the bin containing $2\mu$, so $F=fI$ with $|f|\le1$. Then $Ev$ consists of $H_dv$ and zeros. Here $g=\Theta(m)$.

For $s=(1,1,1,-1)^{\otimes\log_4 d}$ one has $H_ds=s$. Take $v=s/4+d^{1/8}H_d^\top e_0$. Its input peak is below $1/2$ eventually. There is one test overflow, of magnitude $d^{1/8}-1/2$ above the initial cap $3/4$. Its fourth power is $O(\sqrt d)$, within the moment budget at any fixed $b$. The projection on that output singleton has **squared** singular value $1/(g(1+f^2)+1)$. At unit weight the remaining overflow, up to the small threshold increase, has ratio $1-O(1/g)$, failing (3) for large orders.

For weight $\kappa$ the input correction before applying $J$ is $H_d^\top e_0$ times the overflow times
$$
                         \frac{\kappa}{\kappa+g(1+f^2)} .
$$
At $\kappa\ge M^2$ the residual overflow is $o(1)$, the input change has peak at most $d^{-3/8}$ and the graph movement is $O(\sqrt g\,d^{1/8})=o(H)$, where $H$ here is the step budget. Thus a tested correction works despite an intermediate singular value. This is an example for the rounded graph and moment bounds. It does not force the moment procedure to return this vector or the signing walk to reach these weights.

## Full grids at an arbitrary promised center

Keep the [public layout](slices.md#public-layout-and-charge), with logical kernel $\ker C$ of side $n$ as in the [lift](lift.md#interface-to-the-prior-proof), public signed subtotal $z^\top y=h_0>0$ and the full power-saving hierarchy $\Psi$. Let the supplied center $b_0$ and radius $r$ have the precision and bounds there. The affine coefficient space is
$$
                \mathcal L=\{u:b_0+r\Psi(u)\in\ker C,\
                         z^\top(b_0+r\Psi(u))=h_0\}.
$$
It meets the unit box by promise. Pad the coefficient array with forced zeros to dyadic $N_0\le2n$. Use the tangent $U$ of $\mathcal L$ in the measured correction. Its dimension is known from that of $\ker C$, since $\Psi$ begins with the identity and the subtotal is nonzero on that kernel.

Use the [moment refinement](moments.md#refining-the-slice) directly on $\mathcal L$, omitting its first call for a subtotal. The proof there uses only a boxed starting point, homogeneous linear equations with an anchor, and the compiler bounds. In detail, at an inner center $b'$ and radius $r'$ the input to the outer kernel equation is
$$
              t b_0+r\Psi(t b'+r'\Psi_{\rm inner}(w)).
$$
Impose the outer subtotal with right side $t h_0$ and the padding zeros as well. The two syntheses have logarithmic depth, polynomial gains and no private reads. To check the gap, the homogeneous outer coefficient equations use $R=[C;z^\top]\Psi$ on the unpadded slots. The first map $[C;z^\top]$ has inverse-polynomial positive gap. Correct to $\ker C$, then along the projection of $z$ onto that kernel, of length at least $h_0/(\|b_0\|+rG\sqrt n)$ by feasibility. Correcting through $\Psi$ costs no extra factor since its first block is an identity. For the full inner equations keep the anchor and higher inner coefficients, correct the outer coefficient point in the same way and adjust the first inner coefficient, paying $1/r$ and $1/r'$ as necessary. The free inner register ensures the dimension promise. All other copy and gate estimates are unchanged. Raw scaling of $C$ makes the circuit dyadic.

Thus the computed initial point is arbitrarily inverse-polynomially close to $\alpha\mathcal L$ for $\alpha=1/(4T_{\rm inner})$, where $T_{\rm inner}=\ell^a$ and $a=\lceil c\rceil+3$ for the solver's loss exponent $c$. The starting excess above $1/2$ is at most $\sqrt{N_0}/\ell^b$. Use unit scales and as $x_*$ any promised boxed point of $\mathcal L$ multiplied by $\alpha$. For (2) include the padding equations in $R$ and solve
$$
                      (D+\Lambda R^\top R)y=\kappa e
$$
with a sufficiently large fixed polynomial power of two $\Lambda$. Indeed $\|y\|\le\kappa\|e\|$ and $\sqrt\Lambda\|Ry\|\le\kappa\|e\|$ by the quadratic identity. The gap makes the component perpendicular to $U$ arbitrarily inverse-polynomially small. Project the equation onto $U$ to bound the difference between the parallel component and (2) by $\kappa$ times the perpendicular norm. This is another [fixed-action solve](fixed.md#more-than-products) with the stated charge.

Choose the **outer** flag loss exponent $2a+4$ before preparing scored trials. This ensures $\alpha^2 W_N\ge1$ eventually. On success take $t=\alpha$ and the nearby exact coefficient point in $\alpha\mathcal L$. Its peak is below one. The anchor copies alone give enough length. Use the computed point to flag every coefficient and every grid value at threshold $3\tau/2$. The errors in the values are below $\tau/2$ even after copies, and each grid value is an affine measurement of a single coefficient and the anchor. Take the free vector zero and use the [clear rule for internal registers](slices.md#avoiding-flags-on-intermediate-scales). Only the scaling chains can cost additional wrong bits, polylogarithmically many and hence within $\lfloor N^{3/4}\rfloor$. This answers the entire full grid for one common exact assignment. Neither witness nor support need persist on the next call. The criterion for successful correction is (3), with the same alternative (1) on at most $N_0/(\log N_0)^B$ coefficient positions. For actual motion the preceding logical graph test avoids this extra coefficient restriction.

## Just bounded products

There is also a direct trial at **any** promised moving center with the [scored graph](#the-scored-trial-itself), storing $(v,Fv,Ev)$ without the $\sqrt g$ factors. Write $J_0$ for this map, padding by zeros, and require the public subtotal $z^\top v=h_0>0$ on the input. This version assumes the subtotal and feasibility. It needs neither the moment solver nor a system solve. It can fail on a different measured condition.

Project the first $k$ coordinates of $b_0$ onto this hyperplane to get $v_b$, and let $P_z$ project onto $z^\perp$. Use variables $p=(a,w)$, with $w$ all higher coefficients of the outer power-saving lift. Then at anchor one all coefficient assignments are parametrized by
$$
 u=c_0+Kp=\left((J_0v_b-b_0)/r+J_0P_z a-\Psi_+(w),\,w\right),
 \qquad \Psi(u)=u_0+\Psi_+(w).
$$
Indeed $v=v_b+rP_z a$. There is a polynomially bounded $p_*$ giving a boxed $u_*$ by the promise, using $a=(v-v_b)/r$. Begin at zero. With $e=u-\operatorname{clip}_2(u)$ finish if $\|e\|\le1/4$. Otherwise set $d=K^\top e$ and test
$$
                         \|d\|^2\ge\eta\|e\|\|Kd\|.                 \tag{5}
$$
On failure report the measured ratio and the overflow set. On success take the step $p\gets p-d\|d\|^2/\|Kd\|^2$. Before rounding it decreases squared excess by at least the fraction $\eta^2$ by comparison to the old clipped point. It does not increase distance to $p_*$, since
$$
       \langle p-p_*,d\rangle\ge\|e\|^2+\|e\|_1,\qquad
              \|d\|^4/\|Kd\|^2\le\|e\|^2 .
$$
Thus $p$ stays polynomially bounded and both denominator norms are inverse polynomial before stopping, by the first inequality and $\|Kd\|\|e\|\ge\|d\|^2$. Round $p$ after each step on a fixed sufficiently fine dyadic grid of $O(\log n)$ bits. This adds at most $n^{-10}$ to the distance and the next excess by the polynomial gain of $K$. The argument holds inductively for $O(\eta^{-2}\log n)$ steps, enough to finish or fail from polynomial initial excess. Each $K,K^\top$ application costs $\widetilde O(md)$ work and $O(m)$ bounded-integer products on the original table by the parallel formulas. All input data have common polynomial denominators, allowing the additional factors $\omega$, $r$ and $\|z\|^2$ to be cleared within the same bound.

On success use $t=1/4$ and $u/4$ and give the full flags as above. On failure there is no sparse support bound in this version.

### How large a subtotal suffices

For motion itself start at $b_0=0,r=1$ and omit the higher coefficients, so that $K=J_0P_z$. A successful step sequence yields a numerical $v$ directly with $\|J_0v\|_\infty\le9/4$. Here is a way to pay for the subtotal using **only the first scale-and-edge call** on each trial, in addition to the products. This part does assume the flags on those calls. The dense trials can be chosen anew. Write $n=4M$, $\ell=\lceil\ln(4n)\rceil$, $W_*=(300\ell)^c$, where $c$ is the first-call loss exponent. Use a dyadic $\nu/4\le\mu\le\nu/2$ and a dyadic $\delta$ within a factor two below $\mu/(2^{36}\ell^2 W_*)$ in the [geometric bins](../hs-actions/dense.md#scored-motion-with-no-wide-output-test). The sum of their upper endpoints is at most $5/\delta$. Since $\sum_j\Delta_j p_j\ge\mu k$, at least one bin has dimension $p_j\ge\mu\delta k/5$.

On that bin $F$ has norm at most one. A fair signed sum of an orthonormal basis, divided by $\sqrt{2\ell}$, gives some boxed $J_0v$ with $\|v\|^2\ge\mu\delta k/(10\ell)$. Indeed every coordinate has variance proxy at most one before scaling and there are fewer than $n$ coordinates. Use the [first-call construction](lift.md#one-signed-subtotal-despite-bad-edge-information) on a length-$M$ packet of $h'=M/\operatorname{pow2ceil}(k)$ repetitions of $v$, padding each repetition with zeros. Impose $Fv$ and $Ev$ as two additional boxed main registers with the graph equations on the scaled copies. Use
$$
                         s_0=h'\mu\delta k/(16\ell)
$$
as the packet energy promise. Count the two additional registers with the free register, increasing the copy count to $\lceil1+D_0+1024 W_* M/s_0\rceil$. Their combined contribution including copies and scaling is at most $36M+1$, so the same lower bound $s_0/(32W_*)$ on the qualifying packet energy holds. The dimension is $k+M$ and the gap follows by recomputing the graph and repetitions from the first $k$ entries. All support and repetition layouts are public. As in the [moment proof](moments.md#refining-the-slice), a sufficiently small fixed inverse-log error fraction suffices for this first call.

The recovered signs on $d'$ packet positions and scale $a'$ give a feasible subtotal $h_0=a'd'/2$ with $(a')^2d'\ge s_0/(4096\ell W_*)$. Sum the signs at corresponding positions of the repetitions to get integer $z$ on the $k$ inputs. Then $\|z\|^2\le h'd'$ by Cauchy–Schwarz, and
$$
         h_0^2/\|z\|^2\ge \xi k,\qquad
                          \xi=\mu\delta/(2^{18}\ell^2 W_*).
$$
Scaling down to the subtotal still meets both graph boxes. If (5) succeeds throughout on this trial, the resulting $v$ has $\|v\|^2\ge\xi k$, $\|Fv\|\le3\sqrt k$, hence score quotient in $k$ units at most
$$
        2\mu-\Delta+\delta\Delta/4+9\delta\Delta/\sqrt\xi
                    \le 2\mu-\Delta/2 .
$$
The narrow bin pays for the loss in passing from a packet to a subtotal. There is no need to identify the promised bin. Cap time and sizes on every trial and check candidates using the rounded score and tests by products. Require the displayed length bound, both graph peaks at most three and score at most $7\mu/4$ in $k$ units. Dividing by eight gives the original motion bounds using $k_0/k\le2$ and the rounding margins. These final checks also cover arbitrary answers on unpromised trials. All bins together cost $\widetilde O(md)$ apart from $\widetilde O(m)$ bounded products and polylogarithmically many first calls at side $\widetilde O(md)$.

Even when products are available we have no proof that (5) always passes, or that the measured corrections (3) always succeed with the stronger solver. The next issue is how to handle a measured concentration at an intermediate singular value when even large weights on the observed overflow do not resolve it.

### A subtotal whose projection overflows

At $d=256$ take $J_0=(I,0,H_d)$ in block column notation, with the zero residual map for this illustration. Use the same Walsh eigenword $s$ as above, $z=(\mathbf1+s)/2$ and $h_0=136$. Then $s$ is feasible. The minimum-norm input with this subtotal is $z$, whose transformed peak is $17/2$. In (5) the input stays of the form $v=z-u(\mathbf1-z)$, starting with $u=0$. Its transform is
$$
                 8(1-u)e_0+(1+u)s/2 .
$$
Only the zeroth output exceeds two while $0\le u<13/15$. For excess $e'=13/2-15u/2$ the gradient is $e'(\mathbf1-z)/16$ and the step multiplier is $1/2$ by isometry. Thus $u$ increases by $e'/32$, the squared ratio in (5) is $15/64$ and the excess contracts by $49/64$. The following scalar replay also checks the earlier reweighting example with $\eta=1/8$, $L=2^{20}$, $H^2=M/49^4$ chosen for the finite check. It prints the step count 13 and first accepted weight 128. It does not simulate the flag solver.

~~~sh
python3 -B - <<'PY'
from fractions import Fraction as F
u, j = F(0), 0
while (e := F(13, 2)-15*u/2) > F(1, 4):
    u += e/32
    j += 1
    assert F(13, 2)-15*u/2 == F(49, 64)*e
assert 0 < u < F(13, 15) and j == 13
M, g, L = 2**49, 2**16, 2**20
a, e = g*(1+F(1, 4)), F(31, 2)
def passes(k):
    shift = e*k/(k+a)
    return ((a+1)*shift**2 <= F(M, 49**4)
            and e-shift-F(1, 16*L) <= e*(1-F(1, 1024)))
first = next(2**i for i in range(99) if passes(2**i))
assert first == 128 and passes(M*M)
print(j, first)
PY
~~~
