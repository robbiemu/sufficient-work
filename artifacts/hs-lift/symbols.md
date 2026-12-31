# A public product law with small-set domination

Consider the [flat initial trial](marginals.md#the-physical-request) with the same public layout and bin. Use $n=N$ for the physical half-side, $d$ for the original width and $H$ for the normalized table with the public column signs absorbed. Thus $d\le n=\widetilde O(d)$.

There are $d$ binary input symbols and $d$ output symbols of a common alphabet of polylogarithmic size. A fixed public map from the symbols to all physical bits uses at most two input symbols per public bit and one output symbol per test bit. Each symbol occurs in at most polylogarithmically many bits. There is an independent product law on these symbols, fair on inputs and with probability at least $n^{-0.07}$ per output letter. On each promised table there is a second, actual law with the following properties.

1. With probability tending to one, the mapped word is within $o(n^{3/4})$ bits of an error-free legal reply with one exact boxed witness.
2. On any specified set of at most $n^{8/25}$ symbols, the actual probability of **every** event is at most twice the independent probability. On polylogarithmically many symbols the total variation distance is $\widetilde O(1/n)$.

These are statements about fixed projections. We may fill some positions with public constants and compare the remaining positions to the product law. We do not condition the actual law on prescribed symbols. Replacing symbols in the mapped word costs at most all their incident physical bits as errors.

## Keeping the public flags discrete

Put $a^2=s_0/(MW_N)$ as in the packet construction. Take independent fair signs $\varepsilon$ and an independent standard normal vector $g$. Let
$$
 \delta=\tau/(\ln n)^2,\quad c=\sqrt{1-\delta^2},\qquad
 X=c\varepsilon+\delta g,\quad Y=HX,\quad v=\sqrt2\,aX .
$$
The input symbols are $\varepsilon_j$. For every public flag outside the tiny internals use the value at $X=\varepsilon$, setting the bit at magnitude at least $3\tau/2$. Clear the internals and set the free variable to zero. With probability tending to one $\|X-\varepsilon\|_\infty=o(\tau)$. Each public linear form before the tiny internals changes by $o(\tau)$ since the edge and scale maps have absolute row sums at most one on $v$ and $\max(1,|f|)a\le5/\sqrt{W_N}$. The same holds at every copy and halving. Thus these public bits are legal on the actual draw. The input and residual boxes hold and $\|X\|^2\ge d/2$, so the packet alone supplies the required length. Each $Y_i$ has the standard normal exponential moment upper bound, by $\cosh u\le e^{u^2/2}$ and row normalization.

For the actual law **condition the full draw on** $\|Y\|_\infty\le10\sqrt{\ln n}$. This costs probability at most $2dn^{-50}$ and ensures all tests fit the box eventually since $a^2\ln n=o(1)$. Use the exact compiled assignment on the good event above.

For the tests put
$$
 b_j=\frac{2^j\tau}{\sqrt2\,a\beta\sqrt d}\quad (j\ge0),\qquad
 j_*=\min\{j\ge0:2b_j\ge\sqrt{0.54\ln n}\}.
$$
At depths $j<j_*$ set the bit at $|Y_i|\ge 1.01b_j$. At depths $j\ge j_*$ clear it. These latter bits can be wrong only if $|Y_i|\ge\sqrt{0.54\ln n}$. The expected number of such errors is $\widetilde O(n^{0.73})$ by the tail bound and the number of copies per row. Thus except with probability tending to zero they cost at most $n^{0.74}$ errors.

The output symbol is the number of thresholds $1.01b_j$, $0\le j<j_*$, reached by $|Y_i|$. For the product law use the same map on independent standard normal outputs independent of the input signs. There are only polylogarithmically many letters. Each finite interval has width at least an inverse polylogarithm. The largest threshold is below $0.505\sqrt{0.54\ln n}$, and $0.505^2\cdot 0.54/2<0.069$. Integrating the normal density on each interval, including a piece of width $1/\ln n$ in the last one, gives the claimed probability lower bound eventually. If $j_*=0$ the only letter has probability one. The gap between the set and clear levels is used here.

## Why the domination holds

First use the unconditioned draw. Fix $s$ input positions and $r\ge1$ test rows, $s+r\le n^{8/25}$, and prescribe the $s$ signs. Their probabilities are identical in both laws before conditioning. Write $h_j\in\mathbb R^r$ for column $j$ restricted to these rows, so $\|h_j\|^2=r/d$ and $\sum_j h_jh_j^\top=I_r$. Conditional on these signs the test vector has law
$$
  Y_{\rm sel}=\mu+c\sum_{j\ \mathrm{free}}h_j\varepsilon_j+\delta G,
  \qquad \mu=c\sum_{j\ \mathrm{fixed}}h_j\varepsilon_j,\quad
  \|\mu\|^2\le rs^2/d ,
$$
where $G$ is an independent standard normal $r$-vector. Its moment generating function satisfies $M(\theta)\le\exp(\theta^\top\mu+\|\theta\|^2/2)$.

At any point $y$ with $\|y\|_\infty\le10\sqrt{\ln n}$ use the distribution tilted by $\exp(y^\top Y_{\rm sel})/M(y)$. Its characteristic function at $z$ has modulus
$$
 e^{-\delta^2\|z\|^2/2}
 \prod_{j\ \mathrm{free}}
 \left(1-\operatorname{sech}^2(cy^\top h_j)\sin^2(cz^\top h_j)\right)^{1/2}.
$$
We bound its integral by $(2\pi)^{r/2}$ times $1+\widetilde O((1+r+s)^3/d)+n^{-30}$. Choose
$$
 R=100\delta^{-1}\sqrt{(r+1)\ln n}.
$$
Outside the ball of radius $R$, integrating just the first factor costs at most
$(2\pi)^{r/2}(\sqrt2/\delta)^r e^{-\delta^2R^2/4}\le(2\pi)^{r/2}n^{-30}$
eventually. Inside, the squared arguments of every sine and hyperbolic secant are $\widetilde O(r^2/d)$. Use $1-u\le e^{-u}$, the quadratic error bounds for $\sin t/t$ and $\operatorname{sech}t$, and
$\sum_{\rm fixed} h_jh_j^\top\preceq (sr/d)I$. The integrand there is at most
$$
 \exp\!\left(-\tfrac12(1-\widetilde O((1+r+s)^2/d))\|z\|^2\right).
$$
Gaussian integration gives the claim since $(r+s)^3/d$ tends to zero with a power saving. Fourier inversion for this finite mixture of normals follows directly by integrating each Gaussian characteristic function. Untilting bounds the density at $y$ by the standard normal density times
$$
            \left(1+\widetilde O((1+r+s)^3/d)+n^{-30}\right)
                           \exp(y^\top\mu).
$$

For events on **magnitudes** average this last exponential over all coordinate signs at a fixed absolute vector. The average is $\prod_i\cosh(|y_i|\mu_i)\le\exp(50\ln n\,\|\mu\|^2)$. Thus the density ratio for magnitudes is at most $1+\widetilde O((1+r+s)^3/d)+O(n^{-30})$ in the box. Integrate over the event there and sum over the prescribed input signs. Intersecting with the global box can only decrease the numerator. Dividing by its probability costs a factor at most $(1-2dn^{-50})^{-1}$. This proves the second assertion, also for a projection with no outputs by independence before conditioning. For total variation one uses the one-sided bound on every event and on its complement. Extra independent random seeds can be used on both sides without changing the estimates.

The small continuous perturbation ensures this argument applies even though the public word is computed on signs. Without the perturbation there can be a lattice obstruction to pointwise density comparison. The magnitude average improves the dependence on prescribed signs from a first-order shift to a second-order cost.
