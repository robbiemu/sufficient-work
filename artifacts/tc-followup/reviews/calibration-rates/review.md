# Calibration with a shared bit

I support the joint and 4-Lipschitz separate rates and the envelope (3) in the [corrected note](../../moments/calibration.md) at the [pinned inputs](inputs.sha256). This internal proof audit uses independent exact arithmetic. The unrestricted separate converse and the author's controls are outside this check.

## Observations and prices

The [book rules](../../moments/separation.md#the-one-bit-contract) allow at most one varying index. Here $T=Z^2\le Z$. The allocation proof works directly. A missing first sign costs at least $3/8>C$ extra. A constant second output needs $b\ge17/32$, when profitable switches already fit. In that case a private first index sees no $R$ under separation, while joint selection already reaches the first floor. Opposite orientations cost at least $4\ell^2(1-q)$ in summed excess. For $b<1/2$ this rules them out. For $b\ge1/2$ matching signs already realize the best first sign for each observation.

In the surviving book, maximize savings minus $\lambda$ times cost pointwise. Spending the cost of the positive choices gives $H(\lambda)=\min_b(P(b)+\lambda b)$. Hence any support gap lower bounds the uniform price gap. A threshold with fractional ties realizes the reverse transform, including $b=0$ since ratios are at most $1/\ell$.

**Envelope check.** At $\lambda=1$, joint $H$ is at least $Q_0$ and joint selection can emulate separate. For $r$ in (3)'s proof, $\int(r-1/2)_+\le\lambda q$ by $\Pr(p>1/2)\le2q$. With $t=1-2Lq$,

$$H_S/4\le\int Zr\le tq+\tfrac12\int(Z-t)_++(1-t)\lambda q
=M/4+2Lq^2\lambda.$$

For $0\le\lambda\le1$, use $8Lq^2\le Q_0$. For $\lambda\ge1$, use $H_S-\lambda b\le1/4-b\le M+Q_0-b$. Both give (3)'s upper bound.

## Feasible upper bounds

Write $\nu$ for the cost measure and $\rho$ for savings per cost. Replacing a switch $f$ by its $\nu$-mean on a bin preserves spend. Subtracting the bin infimum of $\rho$ bounds lost savings by $\nu(I)\operatorname{osc}_I\rho$. Skip zero-cost bins. Jointly at most one bin changes, with mass at most $4/n$ and oscillation at most $L/(\ell^2n)$. Separately total mass is at most four and oscillation at most $(2K/\ell+L/\ell^2)/n$. The separate bin saving is $2a_I-4\int_I Z$ and cost is public. Thus the actual bin optimizer can only improve these bounds and needs no unknown within-bin probabilities.

## Arbitrary deterministic adaptive queries

On a fixed transcript, average each query over $R$ at each sign. The reply change is the integral of the difference of those averages against $\delta p$. Perturbations occur only where both base probabilities are bounded below. Both perturbed sign masses are bounded by twice their base masses everywhere. Thus every coefficient exists even for unbounded queries integrable only at the base. Equal replies inductively force the same choices and stopping time. Preserving $q$ fixes $S$'s marginal. Fair $R$ fixes each signed target marginal given $Z$, and all specified magnitudes depend only on $Z$.

* **Joint.** The $m+1$ cell coefficients admit a nonzero kernel vector. The extrema of $V$ are among $1,3/8,-3/7$. Its first four moments starting at degree zero vanish. At the chosen midpoint $u$, only that cell contributes, with half-width $h=L/(2n)$ in magnitude. The absolute shift is $4q(h/2)(1/(2n))|\int_{-1}^1|t|V(t)\,dt|=qL/(48n^2)$. Both signs of the normalized vector work, so this shift itself lower bounds worst error.
* **Separate.** At a vertex the free columns are independent, so at least $n/2$ coefficients saturate. Equal tent areas and the mass constraint imply $\sum(\theta_i)_+\ge n/4$. The perturbations join continuously with slopes bounded by one on the plateau. Its maximum height change is $a/(2n)$. Outside, the base slope has magnitude at most four. At $B=1$ even $8q$ extra spending fits. With $C$ fixed, savings are at least $8\ell(a^2/(4n^2))(n/4)=\ell a^2/(2n)$. Half gives the stated error lower bound.

## Example, boundary and replay

For $16\mid n$ use eight equal tents per plateau bin with signs $(+,-,-,+,-,+,+,-)$. Their signed moments through degree two vanish because the sign polynomial $(1-z)(1-z^2)(1-z^4)$ has a triple root at one. Both queried totals stay fixed in each bin. Half the total $Z$-weighted tent area lies on positive tents, giving a price gap $a(\ell+La/2)/(8n)$ at $B=1$. With 16 bins this is $225/524288$.

The corrected lead specifies $K=4$. For $K\le2$, any value above $1/2$ forces mass above $1/16$ by integrating the slope-two cone, even at an endpoint. One total then suffices.

[Exact checks](check.py) use sample moment queries for both lower constructions. They also integrate uniform and step reversal laws jointly and $p=(2/3-32x/9)_+$ separately. All-budget bin gaps follow by checking zero and positive bin ratios. Between these knots the binned support minus the true support is convex and after the last knot it decreases weakly. The [transcript](check.txt) tests the constants. The general oracle argument above covers arbitrary queries.

Run from the repository root with Python 3.11.15 and its standard library.

~~~sh
bundle=artifacts/tc-followup/reviews/calibration-rates
shasum -a 256 -c "$bundle/inputs.sha256"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$bundle/check.py" | diff -u "$bundle/check.txt" -
~~~

This addresses the [calibration plan](../../plans/encoder-information.md) for exact single-draw expectations. The [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also requires other books, rounding, clipping and lattice models. The effect of noisy calibration on these rates remains open here.
