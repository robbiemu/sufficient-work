# Independent audit of the spectral endpoint

**Supports all three pinned statements.** The [manifest](../all-ranks/SHA256SUMS) has SHA-256 1ed2ba5fa50991244729eb0f6ce857d40844ea740b648c54bcdd56e2c3e23a09. This internal proof review uses the [shared ternary model](../../../tc-overnight/shared/theory/nuclear-axes.md#model) with free axes, no clipping, operator norms at most one and product means conditional on any mode. The shared weight and both private inputs still cost two bits per scalar. [Input digests](inputs.sha256)

## Exact scope

Below $N_2$ no policy is feasible. At $N_2$ the [spectral criterion](../all-ranks/spectral-endpoint.md) decides equality of the block bound at all ranks. The [finite solver](../all-ranks/rank-two-endpoint.md) gives the minimum even in the strict-gap case for **first** rank at most two. In either case conditional mixing preserves the endpoint because each mode has nonnegative second excess. Swapping tasks gives the threshold for the first floor whenever the reversed endpoint is solved.

At positive second excess the [transport estimates](../all-ranks/near-floor.md) give lower bounds. The noncommuting, nonflat six-dimensional example has an improving rotation and a strict lower bound, leaving the interior optimum undetermined. The [joint-rank-three reduction](../../axes/rank-three.md) handles every deterministic budget for arbitrary spectra in its dimension range by algebraic feasibility. A rank-two first product alone gives no such joint dimension bound. This audit leaves the broader [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) open, including paid axes, clipping, biased couplings and general codebooks.

## Proof checks

At the second floor, integer second moments and nuclear duality force matching support. Hence the common axes diagonalize $H_2$. Each first row block must itself be a matching for equality in the sum of nuclear bounds. This diagonalizes every $C_1^\top E_sC_1$ in the same private basis, allowing a first column to recur across blocks. Conversely, commuting private Grams give orthogonal projected columns within each block. Choose these output directions, completing inside $\operatorname{im}A$ first. Positive spectral spaces lie there, so the zero projector also preserves it. Orthogonal second rows admit a private matching, and the shared partial-identity lift attains both costs. Compactness of the spectral and private axes gives the strict gap despite unbounded inner changes. With flat second spectrum the two complementary private Grams commute exactly when the active compression commutes with the squared first amplitudes, by cancelling the invertible active amplitudes.

For first rank two the [reflection lemma](../../axes/compression.md#eliminate-one-coordinate-by-a-reflection) compresses all first rows together. In each block, aligning the longer column minimizes the cost. The two capped nearest-coordinate angles sum to at least the folded angle between columns, and the increasing concave sine-plus-cosine cost puts that angle on the shorter column. Collinear columns use one axis. Zero and scalar blocks contribute constants. For amplitude ratio $0\le r<1$, the [derivative numerator](../../../tc-overnight/shared/theory/nuclear-axes.md#private-right-rotations-and-the-common-axis-tradeoff) decreases to $2r(1-r)$ while the denominator increases. Each anisotropic cost is strictly concave and increasing up to $\pi/4$. Distance to each eigenbasis is a tent or affine on every gap, including a gap with coincident endpoints. Thus all compressed minima occur at candidate axes unless every block is scalar. Different candidates can tie.

For the local bound, sorted eigenvalue intervals are disjoint at $\eta<g/2$. Projection on all other eigenspaces costs at most the squared column residual divided by $(g-\eta)^2$. Principal-frame alignment costs at most twice this squared mismatch. Cauchy–Schwarz on $mk$ entries gives (2). At $\eta=g/2$ the floor branch of (3) applies. Only the affine estimate is averaged. The column factor $1+\sqrt2$ is sharp for $(1,1)^\top/\sqrt2$. The transport slope admits [a separate improvement for review](transport.md).

## Examples and reproduction

Take $A=I_6$, $C_2=\operatorname{diag}(1,3/4,1/2,1/2,0,0)$ and first rows $e_1,(3,4)/5,e_1,e_2,0,0$ divided by four. Both simple private eigenbases give $17/20$ at the second floor, exceeding the independent block bound $3/4$. Replacing the second row direction by $e_1$ makes the private Grams commute and attains $3/4$, though the output Grams still fail to commute. This distinguishes block equality from simultaneous floors.

In the pinned six-axis example direct rotations yield the competing unscaled squared costs $169/5<11881/265$ aside from the common costs $5,2$. Rotating rows one and five saves $3005/4000004$ at second excess $1998/1000001$. The limiting slope $3/8$ along this path rules out any $o(E_2)$ upper bound on the optimal saving there.

The pinned example replay matched byte for byte. From the repository root run the following checks. The [new replay](check.py) uses exact fractions and finite examples. The general conclusions rely on the proof.

~~~sh
X=artifacts/tc-followup/reviews
python3.11 -B "$X/all-ranks/check_new.py" | diff -u "$X/all-ranks/check_new.txt" -
python3.11 -B "$X/rank-endpoint/check.py" | diff -u "$X/rank-endpoint/check.txt" -
shasum -a 256 -c "$X/rank-endpoint/inputs.sha256"
(cd "$X/rank-endpoint" && shasum -a 256 -c SHA256SUMS)
~~~
