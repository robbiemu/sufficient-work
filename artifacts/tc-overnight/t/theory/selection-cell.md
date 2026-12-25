# Reusing a checked update throughout a validation simplex

Suppose a training run has paid for a validation audit of a fixed candidate pool. How much can the validation weights change before we must revisit its selections? The test below certifies the largest scaled copy of an entire simplex on which both selected sets stay fixed. They can differ from each other. Neither the new output-layer scores nor the new full-model scores need be computed on a pass. If the client only wants to reproduce the full selection, a full-only cache has a weakly larger certified region. The interest of checking both is in the [question of agreement](https://arxiv.org/html/2610.03702v1#S6).

### Workload and check

Use a fixed checkpoint, candidates, candidate norms, priority by ID, validation endpoints and scoring conventions. A query is a probability vector $w$ on $d$ reference losses. Hold weights fixed when differentiating. Up to a positive common factor in each mode the key of ID $i$ is $p_i^\top w$. This holds for cosines when the candidate-normalized inner products with all references have been stored and the query norm stays strictly positive. Check the norm condition below. We use [stored dyadics](query-paths.md) throughout. A varying checkpoint or a changed metric invalidates the reuse without new evidence.

Work in each mode separately. Let $u$ be uniform on $d$ and $S$ the paid top $k$ at $u$. A candidate in $S$ must beat each candidate outside it. For one such pair $i,j$ put $d_{ij}=p_i-p_j$, $a=d_{ij}^\top u$ and $b=\min_\ell(d_{ij})_\ell$. Require a nonnegative gap if $i<j$ and a strictly positive gap otherwise. This includes zero at the center only for the priority winner. Over
$$
   P_r=\{(1-r)u+rv:v\in\Delta_{d-1}\},\qquad 0\le r\le1 ,
$$
the smallest gap is $(1-r)a+rb$ by linearity. If $b>0$, or $b=0$ with favorable priority, keep the entire interval. Otherwise $a>b$, and the limiting radius is $a/(a-b)$, included iff $i<j$. Take the earliest limit, excluding it if any tied constraint excludes it. A center comparison failure gives no region. Intersect the two resulting intervals to certify both modes.

This is **necessary and sufficient for uniform preservation of both memberships**. At an excluded boundary the displayed opposing pair already invalidates the same membership. At an included boundary below one, every larger radius has a failing vertex on its limiting ray. For an individual request the smallest containing radius is $1-d\min_\ell w_\ell$. The full cell of valid requests may be larger than the largest such scaled simplex. A single point can be checked by the original halfspaces, possibly costing more than a fresh ranking.

Use the center's observed intersection to test the recall target, and its measured centered update cosine to test the direction target. Since the full gradients of candidates and population mean are fixed, both quantities are constant across the certified region. This applies to the direction of the same training loss, with no variation of per-example gradient weights **inside** a selection. If the center's direction is undefined, withhold its assurance. A change of membership does not by itself establish bad recall or a bad direction.

**Example.** With keys $(1,0)$ and $(0,1/2)$ at two endpoints, the first wins at the center. For $k=1$, the worst comparison at radius $r$ is $(1-3r)/4$. If the first has priority the closed bound is $1/3$. Giving the second priority opens that endpoint. If both modes use these keys and the full updates exist, they still agree after the change on the second ray. So this bound is sharp for reusing the audit and can be conservative for predicting agreement.

### Positive norms without assuming exact positive semidefiniteness

A rounded query Gram need not be assumed positive definite. Symmetrize it exactly to $G$. For each nonempty set $I$ of endpoints solve
$$
 \begin{pmatrix}G_{II}&-\mathbf1\\\mathbf1^\top&0\end{pmatrix}
 \binom{x}{s}=\binom{0}{1}.
$$
For a nonsingular system with every $x_i>0$, require $s>0$. Ignore singular systems and solutions with nonpositive entries. This is equivalent to positivity of $w^\top G w$ throughout the simplex. Every retained $s$ is a realized value. Conversely a minimizer with fewest positive coordinates satisfies these equations on its support by stationarity on the face. If the system is singular, a null vector $(v,z)$ has $\mathbf1^\top v=0$ and $G_{II}v=z\mathbf1$. Multiplying on the left by $x^\top$ gives $z=0$. Hence $v\ne0$ moves along the face at constant objective until a coordinate vanishes. This contradicts minimal support. Thus the least value is tested. For four endpoints only 15 systems of size at most five occur per mode. No propagation of rounding error from the model to these scores is claimed.

### Cost

Charge endpoint acquisitions and both center audits. For explicit gradients of length $p$, computing $nd$ candidate contractions costs $O(ndp)$ scalar operations per mode, plus query Grams, ranking, selection means and validation. The norm test costs $O(2^d d^3)$ in small exact linear systems. The radius scan costs $O(k(n-k)d)$ by simple pairs. A fresh audit from the same centers but no interior region can of course skip this scan. The runtime gate on a new query takes $O(d)$ comparisons and one exact threshold test, plus $k$ writes to emit IDs. On failure pay for the direct full decision. Setup requires scores for all rows. The real and exact dyadic versions have different storage costs.

When all the client needs is the two uniform authorizations, a common rational endpoint and three flags suffice for a valid audit. The flags record boundary inclusion and the two center approvals. Use endpoint zero with an open end and two false flags when invalid. In the [four-reference comparison](../../plans/selection-cell.md), two unsigned 16-bit lengths and the two nonnegative integers in lowest terms, with leading zeros discarded and one bit for zero, give the rational payload. Add two 64-bit masks if both selected sets are returned. This is logical state under fixed model, task and field framing, before software storage and audit identification. It does not store the fallback bank, selected gradients or directions. Keeping those available has a separate cost.
