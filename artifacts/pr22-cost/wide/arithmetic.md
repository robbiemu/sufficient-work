# When one exceptional activation need not slow down an exact product

The [primary comparison](../plan.md) uses two digits per coordinate when they fit and a slower exact product otherwise. On a 7B down projection one small activation can drive up the bit width of its entire vector. The largest digit might be rare. This [additional test](width-test.md) measures the cost of checking the sum of digit magnitudes before sending the product to the slower routine.

## A sufficient check

Keep the [original arithmetic assumptions](../products.md), including ordinary binary64 dot products with arbitrary addition order, and the same integer code and loss reductions. Only change an exact activation split on $8192<k\le18944$ after the original 19-bit test fails. A weight digit still has magnitude at most $D=2^{19}-1$. For a normal BF16 vector, use the original power-of-two unit $2^e$. Write its signed integer lift as $x$. Reject a lift needing more than 52 magnitude bits, and keep the existing fallback for subnormal entries. The zero vector already passes the original check.

For a vector requiring $b$ bits, try $h=\max(0,b-26),\dots,26$ in that order. Write $H=\operatorname{trunc}(2^{-h}x)$ coordinatewise and $L=x-2^hH$. Accept the first cut satisfying

$$D\sum_j|H_j|<2^{53},\qquad D\sum_j|L_j|<2^{53}.$$

The [implementation](norm_split.py) obtains the first admissible *width* from the [existing native routine](../products.cpp). This bounds each digit by $2^{26}-1$. Any smaller cut would have a leading magnitude at least $2^{26}$ on a largest coordinate. Moving the cut to the right preserves the width bound. The lift, both digit vectors, their power-of-two scalings and the differences used here are exactly representable. The sum of magnitudes is below $18944\cdot 2^{26}<2^{41}$, so every binary64 partial sum is integral and exact. Multiply by $D$ as a Python integer. A half-bank passes only when every row passes a check.

For either activation digit $V$ and either weight digit $U$, even summing an arbitrary subset of the products gives

$$\left|\sum_{j\in S}U_jV_j\right|\le D\sum_j |V_j|<2^{53}.$$

Each leaf product and every addition in the compact binary64 contraction are therefore exact, as are the signed 64-bit sums in sparse repair. Write $p\le19$ for the weight shift. Combining the four digit dots in the order used by the [reduction](../products.cpp) gives

$$((H_W\cdot H)2^p+L_W\cdot H)2^h+(H_W\cdot L)2^p+L_W\cdot L=W\cdot x.$$

Here $W$ denotes the lifted weight vector. Every intermediate magnitude is strictly below $2^{53}(2^{19}+1)(2^{26}+1)<2^{99}$, well inside signed 128-bit arithmetic. The original alignment and decoded-value checks still apply. A failed lift, mass or range check retains the arbitrary-width route. Changing the digit split leaves the ideal product, code selection, integer loss ticks and service contract unchanged.

## Where it stops working

For a vector of length 18,944 take 512 entries $2^{51}$, one entry $2^{41}$ and zeros elsewhere, in integer units. The only possible cut is 26. The upper mass is $2^{34}+32768=\lfloor(2^{53}-1)/D\rfloor$. The lower digit vanishes. Replacing a zero by $2^{26}$ increases the upper mass by one and fails the test. This is a boundary of the **sufficient check**. A particular dot may still be exact. These examples describe lifts. To force this same unit when finding the exponent from the smallest nonzero entry, include an extra coordinate of 128 on both sides. It adds zero to the upper mass and only 128 to the lower mass.

The [native fixture](test_norm.py) checks the mass boundary, a failing lower digit and a later successful cut. It also compares both implementations with independent integer reference losses on full-width inputs including cancellation, a 52-bit success, a 53-bit failure and a dense failure. [The three-map replay](test_width.py) checks actual dispatch, shared activations, release and journal recovery, including interleaved old and new work. It caught an early version in which the diagnostic list of the last product could collect later cache restorations. The list now detaches when each call returns.

[The Lean proof](lean/README.md) ranges over all 27 cuts. The preceding largest-coordinate argument explains why the implementation skips the impossible initial segment. The formal reconstruction checks signed 128-bit safety. The displayed bound above is a sharper written estimate. [The native comparison](test_shared.py) uses the same five [signed fixtures](lean/fixtures.json), including a negative dot, cancellation and the two mass boundaries. It expands the full 18,944 coordinates, checks the native shift or fallback, and compares the resulting loss cells against independent integer products. Numeric agreement on fixtures leaves compiler behavior and the BLAS operation assumptions outside the formal theorem.

## Measurement boundary

The [worker](wide_trial.py) charges selection of the implementation and every split attempt. A final search limit records the completed prefix and blocks the comparison. Only a telemetry stop or interrupted computation allows a retry. The [test](test_width.py) injects a second-request limit and checks that restarting with the limit removed still returns the recorded unknown. It runs through the 64th delivered reply. The independent checks consume their own time. They compare the intermediate cells, packets and every decoded answer. They make detached copies of interval cells needed in the replay. Only then does a clock record releasing the service with any prepared weights, its memo and its plans. Each method in each order has its own activation cache. Another clock measures clearing it at layer end. The worker checks by weak references that the Python owners and prepared arrays have gone away. Raw arrays are shared across arms, released once after their last use, checked through their NumPy bases and charged as common work. The caller keeps the output bytes. The release includes dropping the instrumented service's references to the intermediate product rows in its audit archive. This can defer temporary row disposal until teardown. Retained call traces and copied receipt cells are outside this interval. The native allocator and process exit can add costs. Object release does not promise an immediate fall in resident memory.

The measurements compare deployment components from one paired run. No entry combines the new arithmetic time with service time from an old arm. See the [fixed rules](wide_rules.py) and the [protocol](width-test.md) for how the two retrospective dispatchers were selected.
