# A sufficient test that fair signs very rarely fail

The [subtotal condition](partial-energy.md) asks for an energy near its diagonal value. A deterministic search could face nearly a fair coin at that threshold. Here is a variant where the **entire request**, including the energy test, fails on at most an $\exp(-cB^2)$ fraction of fair signs. No probability is allowed in the final algorithm. The point is to isolate a less demanding deterministic avoidance problem.

Take a raw sign Hadamard $A$ and $n\le d$ vectors $f_i$ of norm at most one. Use the $nd$ tests $a_{ip}=f_i\odot A[p,:]$ and arbitrary nonnegative $w_{ip}$ with sum at most one. Define
$$
     G=\sum_{ip} w_{ip} a_{ip}a_{ip}^\top,\qquad
     F=(I-G)^g,\qquad M=FGF,\qquad
     t=\operatorname{tr}G=\sum_{ip} w_{ip}\|f_i\|^2\le1 .
$$
All products by $G$ use forward and transpose products and diagonal operations. No individual entry of $G$ is needed other than its diagonal, which is known without queries.

**Request.** Given a parameter $B\ge 4\sqrt{\ln(2d)}$ and $g\ge B^2$, return a sign vector $s$ with
$$
          \max_{ip}|a_{ip}^\top s|\le B,\qquad
          s^\top M s\le t+4B/\sqrt g .                              \tag{1}
$$
Allow a list of polylogarithmic size with at least one success on the supplied table. The desired work is $\widetilde O(nd)$ including access, for polylogarithmic $B,g$. The threshold uses $t$, **no hidden trace** of a matrix power.

**Reduction.** A uniform inexpensive solution of (1) suffices for unrestricted [HS](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) at the sharp peak in deterministic scalar probes at dyadic widths. It suffices to handle a single known polylogarithmic $B$ and sufficiently large polylogarithmic $g$ as specified below. In charged exact-real time we also need $\widetilde O(d)$ deterministic products by supplied raw sign Hadamards on polynomially bounded integer inputs. All operations in the reduction other than requests and products take $\widetilde O(md)$ time in that model.

## Failure probability

The spectrum of $G$ lies in $[0,1]$. Hence $\|M\|_{\rm op}\le1/(2g)$ by $x(1-x)^{2g}\le x e^{-2gx}$, $\operatorname{tr}M\le t$, and $\operatorname{tr}M^2\le1/(2g)$. For fair independent signs $s$ and standard Gaussian $z$, complete a square and use the sign moment bound to obtain, for $0\le u\le g/2$,
$$
 \mathbb E_s e^{u s^\top M s}
 =\mathbb E_{s,z}e^{\sqrt{2u}\,z^\top M^{1/2}s}
 \le\mathbb E_z e^{u z^\top Mz}
 =\prod_j(1-2u\lambda_j(M))^{-1/2}.
$$
Since $-\ln(1-x)\le x+x^2$ on $[0,1/2]$, its log is at most $ut+u^2/g$. At $u=B\sqrt g/2$ the second failure probability is at most $e^{-7B^2/4}$. The first is at most $2d^2e^{-B^2/2}$. Both estimates are per supplied table, with the same random vector. This alone gives no deterministic search within budget.

## Turning a response into directions

Use $L_*=\lceil\ln(128d^2)\rceil$, $\epsilon=10^{-16}/L_*^2$ and
$$
 g=\lceil(100B/\epsilon)^2\rceil,\qquad
 Q=10 B\sqrt g,\qquad
 \zeta=\epsilon/(100 Q^2) .
$$
In probes one can get the products as follows. Set $w=0$ and give one normalized indicator of a prescribed half. The first inequality is then the [loose list task](list.md), which supplies near-linear probes for bounded integer products, including in the transposed orientation by symmetry. This route does not control arithmetic cost.

Start a step of the [relative walk](converse.md#spending-the-products). Use [the light and heavy split and current weights](partial-energy.md#spending-one-response-in-the-walk) with the $\zeta$ here. Thus $a_{ip\sigma}=c/C=U_i+\sigma A[p,:]\odot V_i$. On the light set $J$, $\|U_{i,J}\|\le\zeta$ and $|U_{ij}|+|V_{ij}|\le\zeta$. The weights $w_{ip}$ on ordinary row projections approximate the normalized current weights summed over $\sigma$ within $\zeta$ in $\ell_1$. Take $f_i=V_{i,J}$ with these weights and include $r_0\odot U_{i,J}/\zeta$ with zero weights, extending by zero off $J$. Here $r_0$ is one fully read row. The latter vectors have norm at most one and will bound the offset projections directly. If $2m>d$ pay for a scan.

Use (1), testing the candidates by products and accepting with the first bound enlarged to $2B$ and the energy allowance to $5B/\sqrt g$. The filtered vector $v=Fs$ on $J$, zero elsewhere, obeys
$$
     \|v-s_J\|^2\le g s^\top Gs\le4gB^2 .
$$
Indeed $(1-(1-x)^g)^2\le gx$ on $[0,1]$, and the square projections on the original tests are bounded. In particular every coordinate and every projection on the input tests has magnitude below $Q$.

The construction only needs a numerical vector within $d^{-5}$ in Euclidean norm. To see the work, for each input multiply $f_i\odot v$ by $A$, weight the outputs by $w_{ip}$, apply $A^\top$, multiply by $f_i$ and sum. Use denominator $d^{20}$ for each raw product, rounding toward zero. Since $\|I-G\|_{\rm op}\le1$, each of the $g$ updates adds at most $O(d^{-16})$ Euclidean error using $n\le d$ and $\|A\|_{\rm op}=\sqrt d$. The vectors have polynomial size since exact iterates have norm at most $\sqrt d$. The two scalar tests can thus be compared with errors $o(d^{-2})$, accepting at for instance $1.5B$ and $t+4.5B/\sqrt g$. Keep the computed vector, still denoted $v$. For large $d$ we may use
$$
 \|v-s_J\|\le Q,\quad \|v\|_\infty\le Q,\quad
 |(A[p,:]\odot V_i)^\top v|\le Q,\quad |U_i^\top v|\le\zeta Q,\quad
 v^\top Gv\le t+6B/\sqrt g .
$$

Put $b_j=G_{jj}$. Since $\max b_j\le\zeta^2$ and $\sum b_j=t$,
$$
 \left|\sum_{j\in J} b_j(v_j^2-1)\right|
             \le 2\zeta Q+\zeta^2 Q^2 .
$$
Use Cauchy–Schwarz on the linear term in $v-s_J$. Hence the weighted excess of the pure $V$ tests is at most $6B/\sqrt g+2\zeta Q+\zeta^2 Q^2$. Changing weights costs at most $2\zeta Q^2$. Restoring $U_i$ costs at most $6\zeta Q^2$ by the projection and norm bounds. Thus
$$
 \mathbb E_{ip\sigma\sim W}
 \left[(a_{ip\sigma}^\top v)^2-\sum_j a_{ip\sigma,j}^2v_j^2\right]\le\epsilon .
$$

At most $4Q^2$ coordinates in $J$ have $|v_j|<1/2$. Use a list containing $2v$ and the coordinate vectors for those exceptions. Multiply each vector in the list by the square root of its length, meaning the **number of list elements**. Every light coordinate then has average square at least one. Each coordinate vector has identically zero excess on every test. The expected excess on this list is at most $4\epsilon$, with polylogarithmic coordinate and projection bounds.

Combine with the same heavy list and the same factor two as in [the final step of the partial construction](partial-energy.md#spending-one-response-in-the-walk). The weighted excess for $c$ is at most $12C^2\epsilon$ instead of $6C^2\epsilon$. Increase $D$ there to any uniform polylogarithmic bound on the coordinates, $|Z|$ and $\sqrt{R_c}$, for instance $100C(1+Q^2+\sqrt{g_H})$. Its multiplier estimate still holds since $6C^2\epsilon\le 10^{-8}/L$. This proves the reduction.

## What the filter buys

For the single input $f=\mathbf1/\sqrt d$ and weights $w_p$, $G=H^\top\operatorname{diag}(w)H$ with $H=A/\sqrt d$. Thus (1) uses the ordinary weighted squared outputs, with each weight replaced by $w_p(1-w_p)^{2g}$. If one row has weight one, its coefficient becomes zero. A sign vector peaking at two on that row may pass the filtered test while failing the ordinary subtotal. For example on Walsh order four use all plus signs and put weight one on the first row. The filtered vector is zero. All four coordinate directions then supply the missing variance. At large width the same many exceptions are impossible for a loose starter, by the distance estimate. For uniform weights and this flat input (1)'s energy bound is automatic.

The quantifiers matter. The test is only for the **one weighted matrix at the current state**. Its entries need not be learned, and (1) can use a different list at every call. Fair signs passing with very high probability on each realized table does not show that any short, publicly fixed list covers them all. Conversely an algorithm for the [quadratic contrast estimator](../kh-sprint-2026-12-19/h1/contrast.md) is not assumed. It remains open to generate the requested responses cheaply on arbitrary supplied tables.
