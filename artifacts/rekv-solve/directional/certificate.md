# Directional residuals and a signed mass guard

The reader works on represented BF16 grouped Q/K/V with six query heads per group, 128 channels and 32 rows per full page. Each issuance uses the same closed pages across all heads. The represented output must have L2 error at most one twentieth of the largest true value-row norm, separately for every head. Exact BF16 operands can be recovered by reading the 16,384-byte original KV page. On an opening, the reader reproduces the sidecar from those words. The offline harness computes exact and proxy moments for every page to reuse across many policies. An ordering can only inspect exact moments for indices sent to the opening callback.

## Page format

Each encoded channel uses a positive binary16 step s and a binary32 offset o with b bits per row. Compute codes g from the min/max range and shift the offset to approximate mean(x − gs). Decode in binary64. The term “proxy” means the represented decoder return. Sealing measures the residual against that return. If b=0, store the binary32 mean of the channel alone. The shifted offset aims to make the residual's mean small. The certificate allows arbitrary nonzero mean error.

Two ordinary operands per page cost 512(bK+bV)+1,664 bytes, including a 128-byte record for ten outward binary64 constants. A page storing only mean values costs 512bK+1,408 bytes. The prefix also has a 640-byte read for two global value-norm endpoints and a common 128-dimensional binary32 anchor a. Scale V is a lower endpoint for the largest true norm and U an upper endpoint for all true/proxy row norms. The reader includes the exact suffix in both extrema. An anchor need only be a represented vector. Here it is the mean of the prefill proxy-value centers, rounded to binary32.

Layer 0 uses 8-bit K and 3-bit V throughout the full-page prefix. Layer 27 uses 7-bit K and 3-bit V on older pages. The last 64 prefill pages there have 6-bit keys and mean values. The last two of these are always taken directly from exact backing without scanning their proxies. Short prefill remainder and causal suffix are exact. All equal-layout policies use the same initial aperture, estimates and directed issuance check.

## Closed page at one query head

Let X and W be true keys and values, X′ and W′ their proxies, c the computed mean of W′. Any c is admissible. Write R = X−X′, Q = W−W′, S = diag(s) for key steps and x = q/√128. Seal the maximum row norm M and operator norm L for R, RS⁻¹, Q and W−c. Seal the norm of the row mean for R and Q, denoted k̄ and v̄. These ten bounds fit in the scalar record.

The exact logit deviations r = Rx satisfy

    ||r||∞ ≤ d = min(M(R)||x||, M(RS⁻¹)||Sx||),
    ||r||₂ ≤ D = min(L(R)||x||, L(RS⁻¹)||Sx||),
    |mean(r)| ≤ k̄||x||.

Increase d to at least 10⁻⁵ to keep quotient evaluations well conditioned. This is conservative. Around any common pivot, write w for true exponential weights, u* for true exponential weights at proxy keys, and u for nonnegative computed upper endpoints on u*. Let E bound ||u−u*||₁. Write T = ||u||₁, H for a bound on the distance from u to the subspace of constant vectors, and define

    f = (exp(d)−1)/d,   g = (exp(d)−1−d)/d²,
    J = min(dT, D||u||₂),
    I = D(H+E) + Tk̄||x||,
    P = g min(d²T, ||u||∞D²),
    low = min(T,J,I),   high = min(fJ,I+P).

Projection orthogonal to constants contracts L2. Splitting u* into a constant plus centered residual gives |(u*)ᵀr| ≤ I. The exponential remainder is nonnegative and at most grᵢ² on [−d,d], by its integral remainder or the power series with absolute values. Thus the signed mass change sum(w−u*) lies between −I and I+P. It is also at least −T, and at least −J by exp(r)≥1+r. The absolute change has upper bound fJ by the exponential secant. Consequently the interval [−low,high] encloses the change, with high ≥ low.

Decompose the dense-minus-proxy numerator residual about the actual BF16 return y into

    (w−u*)ᵀ(W−c) + sum(w−u*) (c−y)
      + uᵀQ + (u*−u)ᵀ(W−y).

This is an exact identity. The first term has norm bounded by

    K = min(M(W−c) fJ, L(W−c) f min(d||u||₂, ||u||∞D)).

For the third term take

    F = min(M(Q) T, L(Q)||u||₂, L(Q) H + T v̄).

The last candidate splits u into its exact row mean and the component perpendicular to constants. The code's H is the distance to a represented constant, which upper-bounds the exact distance. The last term in the identity has norm at most E(U + ||a|| + ||y−a||). For t a lower endpoint on V/20 use two nonnegative coefficients

    A = K + F + high ||c−a|| + t low + E (U + ||a|| + t),
    B = high + E.

Their combined A+B||y−a|| bounds both the page's numerator residual around y and an extra t(low+E) for the worst loss of denominator. Store A,B rounded upwards on the 32 most significant bits of binary64. This costs 48 bytes per page across heads.

## Mixed state and represented issuance

Use a pivot from the exact suffix. Let z,n be the current mass and numerator, with numerical radii eZ,eN for the exact and proxy terms. The candidate y rounds the represented n/z through binary32 to BF16. Test

    guard = ||n−zy|| + eN + eZ(||y||+t)
            + sum_closed A + ||y−a|| sum_closed B ≤ tz.

Write b=eZ+sum_closed(low+E), N*,Z* for exact dense numerator and mass. Then ||N*−Z*y||≤guard−tb and Z*≥z−b. Since Z*>0, the guard implies ||N*/Z*−y||≤t. Furthermore guard/z≤t means guard−tb≤(guard/z)(z−b)≤(guard/z)Z*. On passing, the reported bound can take the smaller of the upward quotient guard/(zV) and the downward endpoint on 0.05. Both dominate the actual normalized error. Forecasts and LP optimality never enter this argument.

## Numerical responsibilities

- Proxy and original full-page elements have magnitude ≤2¹³. The residual subtraction has a per-coordinate allowance 2⁻³⁸. Averaging 32 represented subtractions adds less than 2⁻³³ per coordinate. Adding 2⁻²⁷ to the mean-vector norm covers both. The center c has magnitude ≤2¹⁴ per coordinate and its subtraction allowance is 2⁻³⁷.
- Key steps are at least 2⁻²⁴. Each computed quotient has magnitude ≤2²⁰. The amplified subtraction error is at most 2⁻¹⁴, and division rounding adds less than 2⁻³². The normalized residual allowance 2⁻¹³ covers the sum. The existing joint reader's sealed_norm bounds Gram products by a per-entry dot allowance, encloses the fourth power of the operator norm by the twice-multiplied Gram Frobenius norm, and adds 64 times a per-entry perturbation for the 32 × 128 residual. The maximum row norm adds 12 times the perturbation.
- Existing directed score, exponential, reduction, Euclidean norm and distance routines give upper or lower endpoints as needed. The mean-weight projection allows E in the linear score bound. Both secant and remainder coefficients are positive and computed upwards, including subtraction. The pivot can be any represented common number. Only the weights based on the original represented query are needed for correctness.
- The signed state counts all proxy weights twice, each expanded exact weight once and exact suffix weights once. This suffices for initial, subtracted and added terms. Total weight magnitudes times 2⁻²⁸ cover binary64 reduction and product rounding. A 2⁻⁸⁵⁰ absolute allowance covers subnormal terms under the existing joint reader's restrictions. Exponential endpoint errors for exact reads are separate. The existing compact checkpoint encloses each cast loss and amplification through later operations, or charges a wide state on nonfinite or nonpositive casts.
- Preparation rejection and unsupported mixed-state completion invoke a checked dense enclosure, charging an additional full raw scan. These paths are for the restricted replay. The implementation is a simulator with assertions, and can raise on unsupported operands or if the dense reference cannot certify a BF16 answer.

## Planner and ledger

QU_50_0_2 chooses an initial fractional LP cover with a 0.00005 tolerance reserve and rounds residual choices by head coverage. It tentatively includes every page contributing more than 0.05 to any initial head. When the projected residual is close to the cap and estimated drift is large compared to the cost of a page, it defers the last two planned pages. Include up to six alternatives per near-active head for plans of at least 50 openings or two otherwise. This candidate pool is built from the initial state. After the actual checkpoint, a second LP chooses among still-closed candidates based on observed pressure, denominator and distance from the anchor. A miss costs another broad scan. VU_50_0_2 has the same initial prefix but chooses any later pages using only initial information. The V policy may replan on the entire remaining prefix for free. F controls simulate fully initial-only orders with priors from proxy scores, BF16 snapping, estimated variance of logit errors, or estimated growth in distance to the anchor from hidden value association. O policies try a single predicted wave and finish all remaining pages if it misses.

The bill includes both directions of the 48-byte coefficient tape when action is needed, the full sidecars, 640-byte prefix, exact suffix, 512-byte append, 1,536-byte BF16 outputs, every 16,384-byte expansion, 64 bytes per written or reloaded candidate, additional adaptive coefficient rescans and numerical aggregate rebuilds. Each 32 initial pages and each exact-action wave pays 8 KiB both ways combined for compact state, or 16 KiB if a wide checkpoint is needed. The three additional six-head predictor totals and 512-byte anchor fit beside the 3,288-byte compact fields. The first wave is arbitrary sized. It may stream individual pages through resident accumulators. Initial LP coefficients, workspace and selected indices are assumed resident during selection and execution. A sensitivity charges cold 128-byte metadata transactions and 4 bytes of index traffic per opening and a wide state write/read each additional 32 exact pages. This count preserves the same wide numerical state between subwaves. Additional fixed planning and per-page predictor transfers are waived, including vector-valued forecasts. These are byte models. Solver work, occupancy, transaction waste and latency are unmeasured.

Append keeps future rows in the raw exact suffix. This design freezes the layout at prefill and avoids silently assuming a new rolling-window seal on every decode. Prefill writing all sidecars including direct-bypassed rows and the prefix is counted once as setup. A separate setup sensitivity charges raw reads if constructing from stored words. New seals would be required for a moving window, and their costs require an additional model. The packed lower comparator takes the cheaper of the two previously replayed fully lossless K and V layouts plus the same append and output writes.
