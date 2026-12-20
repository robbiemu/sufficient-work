# One scalar product test on a single partition

The [product reduction for H1](product-reduction.md) can use one **unlabeled** oracle. It suffices to solve the following problem deterministically in $O(n\,\mathrm{polylog}(2n))$ time on arbitrary raw sign Hadamards of order $n$, all access and setup included.

Take a partition of the columns into blocks $D$. On each one give two affine forms $x_D,y_D$ on its entries and a constant $1/32\le\kappa_D\le1$. With a supplied scalar $0<c\le1$ estimate
$$
 S=\frac1n\sum_p c\prod_D
 \left(\kappa_D+x_D(A_{p,D})^2+y_D(A_{p,D})^2\right). \tag{1}
$$
The promise is $S\le4$, and the additive tolerance is a sufficiently small fixed inverse polynomial in $\ln(2n)$. Each affine form evaluated on any supplied matrix row, and each coefficient including the intercept, has magnitude bounded by a fixed polynomial in $\ln(2n)$. Each term including $c$ lies between $(2n)^{-100}$ and $4n$. All statements here are in the exact-real model of the [H1 scan](scan.md) and product reduction.

For clarity it also suffices to return a bit, separating $S\le1$ from $1+\varepsilon\le S\le4$ for a sufficiently small fixed inverse polynomial $\varepsilon$. In that version allow $c\le1/\varepsilon$ for rescaling, and require bounded running time and either answer in the indifference interval. The last section gives the conversion. Neither oracle is implemented by this note.

## Removing overlapping factors

In the notation of the product reduction take $M=2md$, $L=\lceil\ln(64M)\rceil$. First suppose $1\le m\le d$. Thus $L=O(\ln(2d))$. In every case take a fixed label $(i,\sigma)$ of the original score. Its weight factors $1+b A_{pj}$ have $|b|\le\tanh2<31/32$. They are singleton factors of (1) since
$$
 1+bA_{pj}=1-|b|+
 \left[\sqrt{|b|/2}\,(1+\operatorname{sgn}(b)A_{pj})\right]^2.
$$
Use constant factors one on unused columns. This gives the first product case immediately. The second is already in (1) with $\kappa_D=1$.

For the third case write the desired label average as
$$
 H=\frac1d\sum_p W_{i,p,\sigma}
       \prod_B(1+x_{i,p,\sigma,B}^2).
$$
Here $x$ is the scaled signed sum in the weighted orientation comparison. Multiplying **all** table signs in its affine coefficients by $-1$ exchanges $\sigma$ with $-\sigma$, keeping the constant part unchanged. In particular the product with all those inputs negated is still between one and $\exp(\alpha)$ by the simultaneous bound on all row energies. This also holds when the weights are kept at the original label.

Simulate the raw sign Hadamard of order $4d$
$$
 A'[(p,z,w),(j,a,b)]=A_{pj}(-1)^{za+wb},
 \qquad z,w,a,b\in\{0,1\}.
$$
It is $A\otimes W_4$. Each of its scalar probes costs one original scalar probe and constant extra work. Put all singleton weights on column copy $00$ and all block squares on $10$. Let $S_0$ be (1) before scaling, with unused columns given factors one. Let $S_1$ use one further factor
$$
 1+\tfrac12\left(A'[(p,z,w),(1,0,1)]+A'[(p,z,w),(1,1,1)]\right)^2
 =1+2\,1_{\{z=0\}}.
$$
These two columns are unused, so this remains a partition. On rows with $z=0$ the other factors equal exactly the desired summand and half the rows have $z=0$. Therefore
$$
 H=S_1-S_0. \tag{2}
$$
Both scores are positive and their difference is well conditioned in the required **absolute** error. Indeed the unscaled summand of each is at most $3\exp(\alpha)W_{i,p,\sigma}$ and at least $W_{i,p,\sigma}$. Their averages across all labels are at most $3\exp(\alpha)\cdot1.5<6$ for each score separately.

## Removing the label budget

Every original oracle call is now one average across $2m$ labels or a difference of two such averages. Each positive label mean $H_j$ is obtained from (1) with the original prefactor, before the extra scaling below. Each family average obeys
$$
 \frac1{2m}\sum_j H_j\le6.
$$
For a given label begin at additional scale $s=1/(16m)$, so $sH_j\le3/4$. Obtain an estimate of $sH_j$ to additive precision $\delta\le1/10$ using (1). If the estimate is at least one or $s=1$, stop and divide the estimate by $s$. Otherwise replace $s$ by $\min(1,2s)$ and repeat. Each new query is promised since the preceding true mean was less than $1+\delta$ and the scaling increases by at most two. On stopping the absolute error after division is at most $\delta(1+2H_j)$, since for $s<1$ we have $sH_j\ge1-\delta$. Averaging costs at most $13\delta$ in error, or $26\delta$ for (2). An inverse-polynomial tolerance in the product reduction still requires only inverse-polynomial accuracy in $\ln(2n)$.

The minimum term bound follows from $\exp(-8L)/(16m)\ge(2d)^{-100}$ for $m\le d$ and $L=\lceil\ln(128md)\rceil$. For (2) use the lower bound on each $W$. The upper bound $4n$ is immediate from nonnegativity and $S\le4$. The two possible orders $n=d,4d$ and $O(m\ln(2m))$ label calls therefore cost $O(md\,\mathrm{polylog}(4md))$ including constructing every input. For $m>d$ the [full-scan theorem](scan.md) already supplies the target bound in its stated exact-real model. Thus the one-label sufficient condition covers every bank size.

## One-bit version

Given an instance of the additive oracle with scalar mean $S\in[0,4]$, maintain $0\le l\le S\le u$, starting at $[0,4]$. While $u-l>8\varepsilon$, query the bit on the same instance with prefactor divided by $t=(l+u)/2$. This is legal since $S/t\le2$ and $t>4\varepsilon$. The prefactor after scaling is at most $1/\varepsilon$. A high answer gives $S\ge t$, so take $l=t$. A low answer gives $S\le(1+\varepsilon)t$, so take $u=\min(u,(1+\varepsilon)t)$. To allow the lower term bound after scaling down by at most four, one may either start with the stricter bound from the preceding paragraph for these calls, or use $(2n)^{-102}$ in the bit version.

After $O(\ln(2/\varepsilon))$ queries an additive $8\varepsilon$ estimate suffices even if the stopping test never fires. More precisely the interval length after $k$ steps is at most $4\cdot2^{-k}+8\varepsilon$ by the two updates. Take the midpoint once $4\cdot2^{-k}\le 8\varepsilon$, or when the loop stops earlier. Choosing $\varepsilon$ at most $\delta/8$ gives the required tolerance.

## Boundary

The product factors depend on disjoint sets of raw signs. Their two affine forms use ordinary real coefficients, including on the artificial column copies. If a score has a large label mean, querying that label unscaled can violate $S\le4$. The scaling search pays only a logarithmic overhead and prevents this. Simply subtracting independently chosen orientation weights in (2) would not isolate the desired average. Both lifted calls must use the same weights on copy $00$.

At $m=1$ the signed half-indicator linear score of the H1 notes is the mean of two instances with singleton blocks. This embeds its formula, while a promised upper bound on a multi-label mean still requires the scaling argument above. The reduction does not show that scalar testing is necessary for every H1 algorithm.
