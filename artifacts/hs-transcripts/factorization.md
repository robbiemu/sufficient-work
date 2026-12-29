# From hereditary discrepancy to sharp signing by bounded products

Fix a scalar transcript $\tau$ and take **all** its compatible raw sign Hadamards. Let $R$ be their physical rows, with either orientation allowed. Write $u_i=x_i/\|x_i\|_2$ or zero, $1\le m\le d$, $\lambda=\sqrt{2\ln(4md)}$ and
$$
 \mathcal P=\{u_i\odot r:i\le m,\ r\in R\},\qquad
 H=\max_{S\subseteq[d]}\min_{s\in\{\pm1\}^S}\max_{p\in\mathcal P}
                \left|\sum_{j\in S}s_j p_j\right|.
$$
The normalization stays fixed on restriction to $S$. Each subset gets its own mask, shared across the entire bank and **every** completion of the same transcript. At $S=[d]$ the inner minimum is the [common-mask objective](../../records/84d75d8b-94f4-457c-8443-2dd70bbeb688.md).

**Result.** A deterministic algorithm reaches the original [HS threshold](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) after at most
$$
                  \widetilde O\big(m(1+H)^4\big)                       \tag{1}
$$
adaptive forward products with polynomially bounded integer vectors, with no other reads after $\tau$ and unrestricted computation. If a product costs $Q$ scalar probes, including setup, the total is at most $|\tau|$ plus $Q$ times (1). Thus under the near-linear product hypothesis it suffices to reach **polylogarithmic hereditary discrepancy** in $\widetilde O(md)$ probes. It remains open whether cheap products alone allow this. For $m>d$ a scan is affordable in probes.

This strengthens the [mean-peak reduction](converse.md). For each $S$, the best restricted peak is at most the mean peak of fair signs on $S$, which by Jensen is at most the mean peak $B$ on all coordinates. Below, an unrestricted transcript has polynomial $B$ and polylogarithmic $H$.

## Gaussian factorization

For a finite set $\mathcal P$ of column vectors write
$$
 \Gamma(\mathcal P)=\inf\ \mathbb E_g\max_{p\in\mathcal P}|f_p^\top g|,
 \qquad p=W f_p,\quad \max_{j\le d}\|W[j,:]\|_2\le1,                 \tag{2}
$$
where $g$ is standard Gaussian in the auxiliary space. The same $W$ serves every input and possible row.

We use $\Gamma(\mathcal P)\le O(\log^{5/2}(2d))H$ from Dadush, Nikolov, Talwar and Tomczak-Jaegermann, [Balancing Vectors in Any Norm, Corollary 23](https://homepages.cwi.nl/~dadush/papers/vectorbalancing.pdf#page=27) and [equation (35)](https://homepages.cwi.nl/~dadush/papers/vectorbalancing.pdf#page=30). Here are the spaces and the factor order. Omit coordinates unused by the bank and handle an empty remainder directly. On the remaining $n$ coordinates take $X=\ell_1^n$ and $\|v\|_Y=\max_{p\in\mathcal P}|p^\top v|$. This is a norm since for any completion $A$, vanishing implies $A(u_i\odot v)=0$ for every $i$ after zero extension, hence $v=0$. Their sequence is the coordinate basis, giving hereditary discrepancy $H$. In their factorization $I=ST$ through Euclidean space normalize $\|T:X\to\ell_2^n\|=1$. Take $W=T^\top$ and $f_p=S^\top p$, restoring omitted positions by zero rows. Then (2) is bounded by their Gaussian root mean square $(\mathbb E\|Sg\|_Y^2)^{1/2}$. The logarithmic loss depends only on dimension, even if there are exponentially many possible rows.

## One projection works across the bank

Use the [walk and notation](converse.md#spending-the-products) with $L=\lceil\ln(128md)\rceil$, $C=\lceil e^4\lambda\rceil$ and $\beta=(10^8 LC^2)^{-1}$. At a current state $s$ put $\delta_j=1-s_j^2$, $D=(\lambda/C)\operatorname{diag}(\delta)$. For any $p=u_i\odot r$, either orientation absorbed into $r$, the required test $a=c/C$ has
$$
 a_j=\frac{r_j t_{ij}\delta_j}{C(1+r_j t_{ij}s_j)},\qquad
 t_{ij}=\tanh(\lambda u_{ij})\,1_{\{|\lambda u_{ij}|<2\}}.
$$
In particular $\|a\|\le1$. Crucially
$$
 a=Dp+e,\qquad \|e\|_1\le (1+e^4)\lambda^2/C .                     \tag{3}
$$
Indeed with $y=\lambda u_{ij}$ the clipped value $t$ satisfies $|t-y|\le y^2$ by integrating $\tanh^2$ below the cutoff and directly above it. The denominator contributes at most $t^2/(1-\tanh 2)\le e^4y^2$ before division by $C$. Thus the nonlinear part can be paid for in $\ell_1$. The diagonal $D$ in the other part is common to all $m$ inputs.

Fix a factorization of width at most $1+\Gamma$. Let $\alpha=\sqrt{2/\beta}$ and let $\Pi$ project orthogonally off the subspace
$$
                      \{(D W z,\alpha z):z\}.
$$
For a coordinate $(e_j,0)$ the squared norm lost to this subspace is at most $1/\alpha^2=\beta/2$, by the row norm bound in (2). On the other hand
$$
                 \Pi(a,0)=\Pi(e,-\alpha f_p).
$$
The family $\mathcal V$ of projected tests and projected coordinates, including zero, therefore has
$$
 \omega=\mathbb E\max_{v\in\mathcal V}|g^\top v|
      \le (1+(1+e^4)\lambda^2/C)\sqrt{2\ln(2d)}
             +\alpha(1+\Gamma).                                    \tag{4}
$$
For this inequality add an independent standard Gaussian on the discarded subspace and apply Jensen before the triangle inequality.

For $k$ independent standard Gaussian vectors in the augmented space, project them by $\Pi$ and use their first $d$ entries as directions. Put the original Gaussian vectors in the rows of $G$. The [Gaussian comparison](converse.md#directions-for-all-surviving-rows) gives
$$
 \mathbb E\max_{v\in\mathcal V}
        (\|Gv\|-\sqrt k\|v\|)\le\sqrt2+\omega .
$$
Indeed compare $q^\top Gv$ on the unit sphere in $q$ with $\|v\| q^\top h+g^\top v$ using independent Gaussians, with the same offset on each side. All projected norms are at most one. Take $k$ a sufficiently large constant times $(1+\omega^2+L)/\beta^2$, rounded up. By Markov the maximum is below $\beta\sqrt k/8$ with probability at least $3/4$. Squaring gives the upper second-moment bound with error strictly below $\beta$, since projection is a contraction. For each coordinate the projected squared norm is at least $1-\beta/2$. A chi-square lower tail at relative loss $\beta/2$ and a union bound give all coordinate empirical second moments strictly above $1-\beta$ with probability at least $3/4$. Thus a list satisfying (2) of the [mean-peak proof](converse.md#directions-for-all-surviving-rows) exists for the required tests, with $k=\widetilde O((1+\Gamma)^2)$. Only the upper bound on ordinary tests is needed.

The rest of that proof uses exactly these inequalities. Its relative step size is inverse polylogarithmic times $1/\sqrt{k}$, so it takes $\widetilde O(k)$ steps. At most $2mk$ bounded integer products per step suffice to choose among proposals. The original argument for clipping, rounding and the final peak applies unchanged. The integers stay polynomial since taking $W=I$ gives $\Gamma\le\mathbb E\|g\|\le\sqrt d$.

No factorization has to be computed. One can enumerate $H$ and use a uniform upper bound from (4) at every step, searching for rational lists by strict slack against all tests. Alternatively the probe bound follows by existence of the trees, which can be searched directly by testing terminal feasibility on all remaining tables. These searches do not give a near-linear arithmetic bound.

## When the current transcript already suffices

Fix one completion $A_0$ and form the **differences**
$$
 \mathcal Z=\{u_i\odot(A[p,:]-A_0[p,:]): i\le m,\ p\le d,\
                    A\text{ compatible}\}.
$$
Use the physical signs here. Suppose (2) for $\mathcal Z$ has a factorization $z=W f_z$ of width
$$
      w=\mathbb E_g\max_{z\in\mathcal Z}|f_z^\top g|
                       \le \frac1{100\lambda\alpha\sqrt{129 L}} .     \tag{5}
$$
Then **zero further products or probes** suffice. The bound (1) allows a much larger width on the entire row family and uses replies about the actual table. One may also apply the factorization theorem to the hereditary discrepancy $h_\Delta$ of $\mathcal Z$. If $h_\Delta>0$, adjoining $h_\Delta e_j$ for every $j$ makes the maximum a norm and leaves $h_\Delta$ unchanged. If $h_\Delta=0$, singleton restrictions force $\mathcal Z=\{0\}$.

Here is an existence proof. Use the same potential $F+J_n$ as in the [relative walk](converse.md#spending-the-products), evaluated on $A_0$. Start $s=0$ and an auxiliary vector $y=0$. Take an arbitrarily small fixed step $h>0$ and $T=\lceil128L/h^2\rceil$. Project a fresh standard Gaussian orthogonally off
$$
              \{(\operatorname{diag}(\delta)W f,\alpha f):f\}.
$$
Call the two output parts $(v,b)$, replacing **both** by zero if $h\|v\|_\infty>1/8$. Update
$$
        s\gets s+h\delta\odot v,\qquad y\gets y+h b .
$$
The states stay interior. For every $z$ the identity $z^\top s+\alpha f_z^\top y=0$ holds throughout.

Conditionally on the past the trimmed increment before scaling is symmetric, has covariance bounded by the identity, and has variances at least $1-\beta$ in the first $d$ coordinates for sufficiently small $h$. Indeed these were at least $1-\beta/2$ before trimming. The loss is bounded by Cauchy–Schwarz using fourth moments at most three and the union of $d$ Gaussian tails. Each weight in $F$ has expected multiplier
$$
 \mathbb E\prod_j(1+h c_j v_j)
    =1+\frac{h^2}2\left(\mathbb E(c^\top v)^2-
                   \sum_j c_j^2\mathbb E v_j^2\right)+O_d(h^3)
    \le 1+\beta C^2 h^2
$$
for small enough $h$, uniformly in the state. Here $\|c\|\le C$ and every higher coefficient in the finite expansion has bounded expectation by Gaussian moment bounds and Hölder. The same second derivative estimate on $\sqrt{1-s_j^2}$ as in the relative walk makes $J_n$ nonincreasing in conditional expectation. Thus
$\mathbb E(F+J_T)\le1.1\exp(129 L\beta C^2)<1.11$.

For every convex function of at most linear growth the final $y$ is dominated in expectation by $\sqrt T h\,g$. In one step deleting a symmetric tail in favor of zero decreases every convex expectation by Jensen. The untrimmed auxiliary increment is Gaussian with covariance at most $h^2 I$ and can be completed to that covariance by independent Gaussian addition. Iterate the conditional inequalities backwards, since convolution with a Gaussian preserves convexity. In particular
$$
 \mathbb E\max_{z\in\mathcal Z}|z^\top s|
         \le \alpha\sqrt{129 L}\, w\le 1/(100\lambda).
$$
By Markov there is an outcome with $F+J_T\le1.5$ and maximum difference at most $1/(8\lambda)$.

Round $s$ to its nearest signs. As in the relative walk, $\max_j\delta_j\le(15d)^2 e^{-32L}$, so each $A_0$ weight increases by a factor less than $1.01$ and each difference changes by at most $2\sqrt d\max_j\delta_j<1/(16\lambda)$. With $M=2md$, each final $A_0$ weight is less than $1.52M$. The clipped exponential bound in that proof therefore gives peak at most
$$
 \lambda-\frac{\ln(2/1.52)}{\lambda}
$$
on $A_0$. Since $\ln(2/1.52)>3/16$, every completion passes. A deterministic search over all masks finds such a certificate without sampling.

## An unrestricted transcript separating the two hypotheses

Let $d=2^{7k}$, $t=2^{2k}$, $n=2^{5k}$, $b_*=n/t$ and take one flat positive input. Use the raw Walsh table
$$
 A_0[(a,y),(x,b)]=W_t[a,x] W_n[y,b].
$$
Assign a label $a_b$ to each $b$, with every label used $b_*$ times. Observe exactly the entries with $a\ne a_b$, getting the displayed answers. This example costs $d^2-nd$ observations. It separates conditions on a given transcript and provides no cheap way to reach it.

For a fixed $b$ and two distinct $x,x'$, the inner product of the corresponding columns on the missing rows must equal its value for $A_0$, by orthogonality and the observed entries. That value is $n W_t[a_b,x]W_t[a_b,x']$, of maximum possible magnitude. Thus **every completion** has each missing row segment proportional to $W_t[a_b,:]$. In (5) take
$$
            (W f)_{x,b}=W_t[a_b,x] f_b .
$$
Each $f_z$ is supported on at most $b_*$ blocks and has entries bounded by $2/\sqrt d$. Consequently $w\le 2b_*\sqrt{2\ln(2n)}/\sqrt d=O(d^{-1/14}\sqrt{\ln d})$, which meets (5) for large $k$.

For any restricted support one can pair its positions within each block and give each pair opposite signs after multiplication by $W_t[a_b,x]$. Use independent fair orientations for the pairs and fair signs for the leftovers. For each row of $A_0$ the sum of squared coefficients of these independent signs is at most two after normalization. A union bound gives a choice with peak $O(\sqrt{\ln d})$. The differences on every completion contribute at most $2b_*/\sqrt d$ since only leftovers matter. This proves the bound on $H$ directly.

For the reverse comparison, independently negate the entire missing rectangle of any block $b$. Two rows with different $a$ still cancel on summing over $x$ in each block, and for equal $a$ their pointwise products are unchanged. Thus at one fixed row the $b_*$ free block sums can reinforce the rest. Each sum on random signs has expected absolute value at least $\sqrt{t/3}$ by its second and fourth moments $t$ and $3t^2-2t$. Hence $B\ge b_*\sqrt{t/(3d)}=d^{1/14}/\sqrt3$.

For a small check of the mechanism take $t=2$, $n=4$ and assign labels $0,0,1,1$. The two columns of a block agree on all four missing rows for label zero and disagree on all four for label one. A pair on the support can therefore cancel its uncertainty exactly. A single active position in that block leaves one term of unknown sign. To replay, enumerate the $2^{16}$ choices of one sign per missing row segment, filling the two entries by this rule. Keep the 64 orthogonal completions and take their union of 24 distinct physical rows before adjoining negatives. For each $s\in\{-1,0,1\}^8$ take the largest absolute row sum against $s$. Among full supports the minimum and mean are $4$ and $11/2$. The maximum over supports of the per-support minimum is $5$. Divide each by $\sqrt8$ for the normalized figures.

In the [paired Walsh example](pairs.md) with a free orientation at every pair, restricting the flat input to one active position per pair gives $H\ge\sqrt d/2$ despite an easy full-support mask. Hereditary discrepancy is sufficient in (1), with no claim of necessity at the same leaf.
