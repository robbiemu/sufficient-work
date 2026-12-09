# Spatial bounds for the positive complement estimator

The serialized native Fourier transform gives a positive target $X_i=C\exp(-\|z_i-u\|^2/2)$ under the dyadic row weights. On mixed offset 127 its scale $C$ is 2,768.9995, the nominal positive mean is 0.21159, and the second raw moment is about 0.42705. The largest exact row is 24.0562. A one-sided mean upper based on a known second moment has radius of order $\sqrt{2\mathbb E[X^2]\log(1/\delta)/n}$, from $e^{-tX}\le1-tX+t^2X^2/2$ for $X\ge0$. A cheaply acquired second-moment or range cap is the missing input. [Stratified population screen](screen.json)

The screened partitions have at most 128 strata and use coordinate boxes, norm shells and enclosing ellipsoids in orthogonal frames. For $E=\{z:\sum_j z_j^2/d_j\le1\}$, each $\lambda\ge0$ gives

$$
 \min_{z\in E}\|z-v\|^2 \ge \sum_j\frac{\lambda v_j^2}{d_j+\lambda}-\lambda.
$$

The right side minimizes the Lagrangian coordinate by coordinate. Disjoint coordinate groups permit adding their lower squared distances. Importance sampling in proportion to each stratum's capped probability mass gives effective range $\sum_g\alpha_g X_g^+$. The smallest tested nominal range is 1,118.4 at mixed 127 and 170.5 at 255. Granting the exact second moments under those same proposals would need roughly 75 and 9 observations at the forecast means for the screened allowances. The spatial caps require much larger horizons. The screen uses unpaid clipping information and nominal arithmetic. [Distance code](experiment.py) · [Receipts](screen.json)

A separate Euclidean hash estimate uses shifted Gaussian projection buckets. In the ideal scheme, the collision probability decreases with distance. Repetition covers the closest original row in a chosen radius with a stated failure probability. A tested mixed 127 radius-three setting needs 1,437 tables for a nominal miss budget of 0.001. Its optimistic query estimate is 1.54 MB, with 164.55 MB in direct ID publication alone per head and phase. Within 2 MB of ID publication, the cheapest tested query wants about 7.32 MB. Coefficients, index build, the weighted draws and the FP32 check are additional. [Euclidean model](euclidean_hash.py) · [Receipts](euclidean.json) · [Datar et al.](https://doi.org/10.1145/997817.997857)

If a centered scalar $S$ has variance $\sigma^2$ and $S\le b$, a sharp bound is

$$
 \mathbb E e^S \le \frac{\sigma^2e^b+b^2e^{-\sigma^2/b}}{b^2+\sigma^2}.
$$

The quadratic Hermite polynomial matching value and slope at $-\sigma^2/b$ and value at $b$ is an upper bound for $S\le b$. Its expectation is fixed by the two moments and equals the two-point extremal distribution's expectation. At mixed 127, granting true support for the whole complement still gives 1.206 against a true total of 0.2067. An axis split with 256 groups lowers the granted bound to 0.3176. Its direct covariance payload exceeds 8 MB for one head. The corresponding nominal box envelope gives a much larger upper. [Second-moment control](second_moment.py) · [Native receipt](second-moment.json)

Use the authenticated config and one-thread environment in the [Fourier protocol](../../native-discovery-follow-up/aggregate/protocol.md). Build the aligned paid inputs from the [interior seals recipe](../../native-discovery-follow-up/interior-seals/README.md) under ALIGNED/65536-all and ALIGNED/65536-ruler. Set K_ROOT_OUTPUT to an enabled 64K root with its seed library.

~~~sh
rtk proxy "$PY" -B "$PACK/experiment.py" "$ROOT_PACKET" "$ALIGNED" "$OUT/screen.json"
rtk proxy "$PY" -B "$PACK/euclidean_hash.py" "$ROOT_PACKET" "$ALIGNED" "$OUT/euclidean.json"
rtk proxy "$PY" -B "$PACK/second_moment.py" "$ROOT_PACKET" "$ALIGNED" "$OUT/second-moment.json"
~~~

## Shared weighted proposals

For heads with publication distributions $\alpha_h$, use a common positive proposal $\pi$ and multiply each observation by $\alpha_{hi}/\pi_i$. On the two mixed interior calls the sums of the pointwise maximum probabilities are 1.494 and 1.880, compared with two and three separate heads. Under an exact range grant and the paid stopping allowances, a mean-log calculation for the product test lowers the largest paid-phase sample plan from a nominal 438 summed independent draws to 225 shared mixture draws at offset 255. It changes 1,107 to 1,074 at offset 127. This uses the exact full-population range and predicts a test horizon. A paid implementation would need both the common row probabilities and the query-dependent range. [Shared proposal screen](shared_proposal.py) · [Numerical receipt](shared.json)
