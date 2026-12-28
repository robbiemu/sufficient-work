# Independent review of the contracted C2 continuation

The specified revisions passed the checks below under a certified common prefix and stable input buffers. This is evidence for exact short continuation and its measured repair cost only. None of the four unchanged panels needed repair. This continuation rereads the original input, adds no retained summary and extends no certified prefix. The runs use previously studied panels. They do not by themselves settle C2 or C2a.

## Why the change preserves the score

Use integer lifts A and b, positive energy E, H = E I + 50 d AᵀA and B = max(1, max |b|) per integer weight row. For the frozen prefix define fₖ = B qₖ − 3 bₖ. At each reverse step of the direct determinant calculation write Cᵢ = Σ hᵢₖ fₖ for the product of an active row with this fixed vector, summing over k < p. Initially no frozen column is diagonal to an active row. Thus scaling the contracted undamped column by 50 d gives precisely C. For pivot j and preceding principal determinant D, the update is

    C'ᵢ = (hⱼⱼ Cᵢ − hⱼᵢ Cⱼ) / D.

This is the sum of the direct updates against f. Since the latter yield integral minors, every quotient is integral. Positive energy makes H positive definite, so all principal pivots are positive. The emitted row keeps the earlier suffix entries separately. Its score numerator subtracts C and then the products with the newly frozen suffix errors. That reproduces the direct stationary equation over B hⱼⱼ. Induction on the forward positions gives equal codes, including half ties and clipping.

For X = (9,1,1,−1,1) and raw b = (2483,2700,1,−1,1), p = 1, the first code 3 leaves normalized error 217/900. Eliminating the last three coordinates gives slope 2250/(85+250·4) = 450/217. The second score is exactly 3 − (450/217)(217/900) = 5/2. The even code is 2. The next higher binary32 value of 2483 gives 3, and negation reverses signs. A valid grid value alone cannot establish a valid restart. For X = (3,1), raw = (169,180), replacing the right prefix 3 by 2 changes the final code from 2 to 3.

## Native assumptions and bounds

The caller supplies valid stable C-contiguous native binary32 matrices and an int8 grid prefix in natural order. No concurrent rewrite is allowed, including during the C call. The wrapper requires 1 ≤ n,m,d ≤ 1024, 1 ≤ d−p ≤ 4, matching shapes, finite inputs, positive energy and lifted magnitudes below 2^52 for activations and 2^31 for weights. Common shifts are per matrix. The front end accepts finite subnormals subject to the lift bounds. The timed sweep's separate resident validation rejects subnormals. A trusted build providing GCC or Clang 128-bit integers and the stated C interface is assumed.

The binary32 decoder reads bytes with memcpy, rejects exponent field 255, handles both signed zeros and uses the implicit bit for normals only. Trailing-zero count is called only on nonzero magnitudes. With the chosen shift, a negative exponent remaining at alignment discards only zero bits. Positive shifts and signed conversions are bounded before use. Under the shape limits, all offsets and products of array dimensions fit signed 32-bit int. The output allocation is two 64-bit words for energy, w(w+1) for the suffix triangle and 4wm for the two signed limbs. The initial energy emit advances the output pointer by two before deriving the cross pointer.

Absolute partial sums for E and any Gram element are below 2^124 and 2^114. Each signed frozen error has magnitude below 2^34. Signed truncation by 2^62 yields remainders below 2^62 and quotients below 2^52 in magnitude. Both limb dot sums, including all partial sums, are below 2^106 and 2^96 respectively. Casting to unsigned before extraction and reconstructing modulo 2^128 preserve negative limbs. Joining, scaling and all elimination occur in arbitrary-precision Python integers. A conservative mixed-minor bound is ((1+50d)E)^w < 2^560. Contracting p terms adds at most 44 magnitude bits. Individual intermediates before division can be wider. The timeout is cooperative and cannot preempt the native call.

## Measured scope

The contracted proxy charges two limb products per frozen dot term. It treats fixed radix splitting and joining as bit manipulation outside the proxy, even though C++ expresses the split using division and remainder. It also omits comparisons, integer-width dependence, allocation, control and copying. These costs occur in elapsed time. For (n,d,m) = (248,896,16) the four direct estimates are 739200, 979076, 1221366, 1466064. Contracted estimates are 752641, 1003294, 1253706, 1503880. The driver applies the old shape gate and adds 10000 units to the respective contracted numeric limits. At the original numeric ceilings the five width-two cases and one width-four case would fail contracted admission.

The driver recomputes damping and the direct first code, proposes the keys, runs a checked sweep, applies any repair including conversion, then stops the timer. Loading, reference construction, resident input validation and widening, library setup, comparisons and receipt construction remain outside. Widened input arrays are shared. The order alternates in the reviewed driver. Each method has one warm-up and four measured calls per full-size configuration. The measured difference combines the algorithm change and the native front end. The ledger's native scratch and output counts exclude Python storage and allocator overhead.

The offline audit checks 4 tiny cases and 24 full-size configurations. Across full sizes it validates 192 timed returns, 96 pairs. All 80 pairs needing repair have lower total time for the contracted version. Per method, counting each configuration once, 344064 codes were returned and 608 recomputed. Of those 608, 384 were deliberately withheld. The other 224 were unresolved on constructed tie inputs. The audit checks source digests, prior successful direct ledgers, sweep stops, actual cuts, prefix and result digests, synthetic input reconstruction, damping and energy consistency, charge breakdowns, stage sums and medians. Original panel identity and truth rely on existing pinned receipts. I did not reopen the panels, rerun Spark timings or review the upstream checked sweep proof.

## Reproduction

Run from the project root with the review files in a separate directory R and a Python 3.11 environment containing NumPy. Local runs used Apple Clang 21.0.0 on arm64, Python 3.11.15 and NumPy 2.3.5. The reviewed local script outputs are deterministic. Release and undefined-behavior sanitizer outputs matched exactly.

~~~sh
export PYTHONPATH=scripts OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
g++ -std=c++17 -O3 -fPIC -shared -Wall -Wextra -Werror -fno-fast-math -ffp-contract=off scripts/tc_tail.cpp -o "$R/native.so"
python3.11 -B "$R/contracted-review.py" --lib "$R/native.so"
python3.11 -B scripts/test_tc_tail_native.py "$R/native.so"
python3.11 -B scripts/exact_tc_c2_contracted.py --lib "$R/native.so"
python3.11 -B "$R/contracted-receipts.py"
~~~

The independent score comparison used original-unit rational normal equations and closest-grid search with an even-code preference. It checked 1204 exact scores and codes on 29 banks and 96 cuts, including 24 halves and 17 clips, 96 one-unit-below-cap stops and 37 guard stops. To replay the local sanitizer check, add -fsanitize=undefined -fno-sanitize-recover=undefined when building the shared library with Apple Clang and repeat the independent comparison. The two shipped test scripts also reproduced the saved native and repair test JSON byte for byte with the release build.
