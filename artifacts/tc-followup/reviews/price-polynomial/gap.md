# How much separation suffices for the scalar test?

**Proposed sharpness argument, awaiting independent review.** This internal Codex AI note supplements the [audit](review.md). The [relaxed quick test](../../axes/column-price/README.md#what-to-check) uses separation $1+\sqrt2$ from the minimum on both lists. I claim this is the least uniform factor guaranteeing (7) under its remaining hypotheses. The conclusion concerns the scalar step alone.

Fix $1\le\rho<1+\sqrt2$ and choose $\sqrt2-1<b<1/\rho$. For small $\varepsilon>0$, set
$$
 d=(1+2\varepsilon,1,b),\qquad h=(1,1,1/b),\qquad
 w=(\varepsilon^2,\varepsilon^2/2,\sqrt2-1).
$$
Divide both lists by $\max(1+2\varepsilon,1/b)$ for physical amplitudes. The middle switch is at price one, with the displayed normalization. Realize the charges on three mutually orthogonal coordinate planes with identity weight. Each plane has exactly one minimum. Both separations are $1/b>\rho$. Above the minima, the only comparison in (1) is $2\varepsilon^2\ge(1+\varepsilon)\varepsilon^2$, valid for $\varepsilon\le1$.

For the first and last levels set $L=1+\varepsilon$. The left side of (7) divided by $\varepsilon$ equals
$$
 1+2\varepsilon-b+\varepsilon(1+\varepsilon+b)
 -(\sqrt2-1)b\frac{2+3\varepsilon}{1+\varepsilon-b}
 \longrightarrow
 \frac{(1-b)^2-2(\sqrt2-1)b}{1-b}<0.
$$
The numerator in the limit has roots $\sqrt2\pm1$. Thus every smaller separation permits failure at a genuine switch. The corrected proof gives sufficiency at the endpoint.

For a rational control with separation two, take $b=1/2$, $\varepsilon=1/20$ and reduce the final charge to $2/5$. At $L=21/20$, (6) equals $-153/1024000$ in the [replay](check.txt). Whether other bounds still prove the polygon for these examples remains open here.
