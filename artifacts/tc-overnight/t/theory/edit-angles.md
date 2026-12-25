# How far a checked direction survives a change in membership

Consider two selections of equal size $k$, using **full** gradients to form both updates. One selection is made by the output layer, the other by the full model. Compute their centered means $a,b$ at a reference validation mixture. The reference pool mean remains fixed. An entering candidate adds its gradient divided by $k$ and a departing one subtracts it. Thus at a new mixture the two updates are
$$
       x=a+\sum_i p_i e_i,\qquad y=b+\sum_i q_i e_i,\qquad
       p_i,q_i\in\{-1,0,1\},\quad \|e_i\|\le R_i.
$$
The same $e_i$ occurs in both sums. For the true gradients take $R_i$ to be an upper bound on $\|g_i\|/k$. The formula also works without centering. A certificate can be computed at setup over a family of requests by finding the possible pairs of selected sets once. On a later request in the certified family no new full-model selection or full-update comparison is needed to license use of the head. The full order itself may also be cheap to recover after this setup.

We ask when **every** choice of the vectors from their balls gives two defined directions of cosine at least $\rho$, where $0<\rho<1$. We fix only the two reference vectors up to their Gram matrix. We drop other constraints, including any required correlations of individual gradients with the reference sums or score table. This enlarged model gives sufficient tests for the real problem. Sharpness is claimed only for the enlarged model. It contains no assumptions about training dynamics. See [LESSER §6](https://arxiv.org/html/2610.03702v1#S6).

## An exact scalar test

The ambient real dimension is at least two. Write $A=\|a\|,B=\|b\|$. Let $P,Q$ be the sums of radii for edits on the first or second selection **alone**. Let $C,D$ be sums for edits in both with the same or opposite signs. Ignore rows with two zeros. Within each category the possible sum is exactly a ball of the summed radius, since any vector up to that length splits proportionally to the radii.

First require $P+C+D<A$ and $Q+C+D<B$. Otherwise one update can be made zero. Also require the initial angle $\alpha=\angle(a,b)$ to be at most $\theta=\arccos\rho$, by setting all edits to zero. For $0\le t\le1$ put $u=1-t,v=t$, and for $\sigma=\pm1$ let
$$
 h_\sigma=\sqrt{u^2+v^2+2\sigma\rho uv},\qquad
 (f_\sigma,g_\sigma)=
     \frac{(u+\sigma\rho v,\ v+\sigma\rho u)}{h_\sigma}.
$$
The denominators are positive. Set
$$
       L(t)=P+C f_{-}+D f_{+},\qquad M(t)=Q+C g_{-}+D g_{+}.
$$
**Theorem.** Subject to the first requirements, the exact condition is
$$
       \arcsin(L(t)/A)+\arcsin(M(t)/B)\ \le\ \theta-\alpha
                  \qquad\text{for every }0\le t\le1.                 \tag{1}
$$
Keep negative arguments. A common move can displace one vector in the wrong direction while helping the other. There is no independence approximation in (1).

### Why a plane suffices

Compactness gives a maximum angle. If it lies strictly between zero and $\pi$, each of the two angle gradients belongs to the plane of $x,y$, is nonzero and is perpendicular to its own vector. They are independent. Thus the derivative with respect to any active edit is a nonzero vector in that plane. At a maximum the edit must maximize this linear functional on its ball. This follows by taking a one-sided derivative along every segment into the ball. Every such edit is in the plane, so the plane contains $a,b$ as well. At a maximum of $\pi$, orthogonally project all edits onto any plane containing $a,b$. The outputs remain opposite and nonzero, since $a^\top x>0$ and $b^\top y>0$ by the strict radius tests. A maximum of zero poses no obstruction.

### Crossing a trial angle

In this plane first place $a$ at angle zero and $b$ at angle $\alpha$. Write $s$ for the clockwise displacement of the first output and $w$ for the counterclockwise displacement of the second. They lie in $[-U,U]$ and $[-V,V]$ where
$$
 U=\arcsin((P+C+D)/A),\qquad V=\arcsin((Q+C+D)/B).
$$
These are the tangent angles to the two separate balls and are strictly below $\pi/2$. A forward violation requires the signed opening $\alpha+s+w$ to exceed $\theta$. Conversely if it does exceed $\theta$, continuity along the segment from zero edits gives an actual angle strictly between $\theta$ and $\pi$. This argument avoids any problem with wrapping. For a reversed violation reflect the coordinate orientation, starting at $-\alpha$ and needing the larger additional opening $\theta+\alpha$.

Put $d=\theta-\alpha$. For a trial split $\xi+\zeta=d$ with $\xi\in[-U,U]$ and $\zeta\in[-V,V]$, take unit normals $n_1,n_2$ pointing clockwise at angle $-\xi$ and counterclockwise at angle $\alpha+\zeta$ respectively, perpendicular to those rays. Then $n_1^\top n_2=-\rho$. One has $s>\xi$ and $w>\zeta$ exactly when
$$
    n_1^\top\sum p_i e_i>A\sin\xi,\qquad
    n_2^\top\sum q_i e_i>B\sin\zeta .
$$
The equivalence uses angle differences strictly less than $\pi$ in magnitude. The attainable set of pairs of left sides, call it $K$, depends on the normals only through their dot product. This follows by rotating or reflecting all the balls.

A forward violation exists exactly if some $(l,h)\in K$ has
$\arcsin(l/A)+\arcsin(h/B)>d$. Indeed with strict inequality one can shrink the edits slightly towards zero to put each angle strictly above its lower endpoint whenever that interval is nontrivial. Then pick $\xi,\zeta$ below those angles summing to $d$. The same split argument works starting with $s+w>d$ to get a point in $K$ violating the test. If one interval degenerates, that displacement and projection are identically zero. Use equality in that coordinate throughout and a strict inequality in the other. If both degenerate there is no violation. The reverse orientation has the same $K$ and requires a larger or equal right hand side, so testing the forward condition suffices.

### The boundary calculation

The compact convex set $K$ is a sum of two axis intervals and two filled ellipses. Its support function at weights $(u,v)$ is
$$
                 Pu+Qv+C h_{-}+D h_{+}\qquad(u,v\ge0).
$$
For example the common move maximizes $(u n_1+v n_2)^\top e$, giving $C h_-$. The opposite move reverses one normal. Maximizing the sum of arcsines, a differentiable strictly increasing function here, gives a support point with positive normal, by the same one-sided derivative argument. Normalize the two weights to sum to one. The maximizing point in this direction is exactly $(L(t),M(t))$. At the ends take the continuous limits. Every displayed point belongs to $K$. This proves (1).

The comparison can be performed with algebraic signs. Write $x_0=L/A,y_0=M/B$. A nonpositive sum of arcsines is harmless and is equivalent to $x_0+y_0\le0$. For a positive sum, it is at most $\theta-\alpha$ exactly when
$$
 \sqrt{1-x_0^2}\sqrt{1-y_0^2}-x_0y_0\ \ge\
      \rho\cos\alpha+\sqrt{1-\rho^2}\sin\alpha .
$$
Both angles are then in $[0,\pi]$ for this cosine comparison. Over algebraic inputs, univariate real sign isolation with nonnegative roots suffices. This proves a constant-dimensional check after accumulating the four sums. It gives no bound independent of input bit length.

## Conditional data check

The [initial screen](../direction_transfer.py) uses the [registered outward allowances](../../plans/direction-transfer.md). For an interval of Gram entries let $A_-,B_-$ be positive lower length bounds and $c$ a lower bound on the initial cosine when the lower dot bound is positive. For a nonpositive lower dot, the code uses $c=0$ as a rejection marker. The same-set, separate and boundary tests require $c\ge4/5$. The shared test can establish this target directly through the sum and difference bounds even if an outward rounding has weakened $c$. A conditional claim does not imply that the errors of a particular floating-point kernel fit the allowances.

* **Separate.** Each direction moves by at most its tangent angle. Use $A_-,B_-$ to bound both from above. Add them to $\arccos c$ and compare with $\theta$ by the sine and cosine addition rules. With exact initial data and exact arithmetic this tangent-angle condition is exact for two independent aggregate balls, because the extremal displacements in the plane can be varied continuously. Outward rounding can withhold a sharp equality. The independent model can be very pessimistic for common changes.
* **Shared.** At target $4/5$, it suffices at any $t>0$ to show $3\|x-ty\|\le\|x+ty\|$ with a strictly positive right side. Squaring implies $x^\top y\ge(2/5)(\|x\|^2/t+t\|y\|^2)\ge(4/5)\|x\|\|y\|$. Use $t=1$ and the rounded down central length ratio where positive. Bound the initial norms of the sum and difference by interval arithmetic, and use the triangle inequality with edit coefficients $p_i+tq_i,p_i-tq_i$. This retains cancellation of aligned changes. Both screens check the requested cosine separately from recall.
* **Boundary.** The [second analysis](../../plans/edit-angles.md) uses (1). Each $f_\sigma$ decreases with $t$ and $g_\sigma$ increases, by differentiation or by monotonicity of the support slope. On a price interval take the upper left-coordinate bound at the left endpoint and upper right-coordinate bound at the right. Divide positive numerators by lower lengths and negative numerators by upper lengths. Outward approximations to the two roots enclose the coordinates. If their upper bounds sum to at most zero there is no risk from this interval. Otherwise use the algebraic cosine test, with $\alpha$ replaced by $\arccos c$. A failed interval at maximum depth withholds the additional certificate. It does not establish existence of a bad update. Unlike the exact theorem, this is a sufficient check.

All these conditional screens can be combined by disjunction for an individual pair. A whole range passes only if every pair of selected sets that occurs passes. The [four-ray scorer](query-paths.md) linearly reweights exact stored dyadic coefficients and uses increasing ID on equality. Compare all pair crossings on each ray, including endpoints and isolated ties. Between successive events the orders are fixed, so one open-interval representative suffices. A failing open interval immediately after a passing boundary excludes any larger closed radius. Count the index of the first failure with an inclusion flag when storing a reusable radius.

## Small cases

Take $a=b=(1,0)$ and both selections changing by exactly the same edit of radius $9/10$. The answers coincide and are nonzero at every edit. Independent balls cannot certify this because their total tangent angle is too large. With a single **opposite** edit of radius $r<1$, the minimum cosine is $(1-r^2)/(1+r^2)$. Indeed the dot product is $1-\|e\|^2$ and the product of lengths is at most $1+\|e\|^2$, with equality for a perpendicular edit. At $r=1/3$ the guarantee is sharp, and $r=17/50$ already fails. At radius one an edit can cancel an update entirely.

The check needs the original score banks in both modes, all full-gradient length bounds and a paid centered update comparison. An ordinary direct ranker can reuse the same score banks. There are $O(dN^2)$ crossing times for $d$ rays on $N$ rows, with two orderings per point or side. Direct sorting at each probe takes $O(dN^3\log N)$ arithmetic in total. For each distinct pair add a scan of the edited indices and the price checks. Storing all distinct memberships during construction is optional. A single certified prefix per family can suffice for a later lookup. On abstention return to full ranking and pay for any requested exact update comparison. An actual training step still needs the requested gradients.

[Initial results](../../reports/direction-transfer.json) · [Price check](../edit_angles.py) · [Exact fixtures](check_edit_angles.py)
