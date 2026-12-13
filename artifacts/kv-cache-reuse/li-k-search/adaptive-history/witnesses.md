# Four boundaries of the adaptive-history statement

## Selecting an expensive build

Consider a toy builder with an input \(x\in\{0,\ldots,m-1\}\) and one random word \(U\) uniform on that set, where \(m\ge3\). Its cost \(c(x,U)\) is \(m\) if \(x=U\), and one otherwise. For **each** fixed \(x\), the expected cost is \(\mu=2-1/m\). It may reveal its word after finishing.

Start with \(x_1=0\). Stop after the first build if its cost is \(m\). Otherwise use \(x_2=U_1\), draw a fresh independent \(U_2\), then stop. The second input uses all the first build's randomness. Given *any* first word on which the second build starts, its expected cost is still \(\mu\). Thus \(\mathbb ET=2-1/m\) and \(\mathbb E[c_{\mathrm{total}}]=\mu+(1-1/m)\mu=\mu^2\). With \(m=8\) this is \(225/64\). Conditioning on the final event \(T=1\) gives expected total cost \(m\). Even at a fixed horizon of two, always setting \(x_2=U_1\) and conditioning on \(x_2=0\) forces the first cost to equal \(m\).

Giving the current word to the controller *before* commitment permits \(x=U\), which incurs \(m\) on every outcome. Reusing the previous word for the second build makes the legal choice \(x_2=U_1\) equally expensive there. Within a single fixed-input build, if equality denotes a failed trial, repeating the same word for \(r\) trials makes the all-failure probability \(1/m\). Fresh independent trials give \(m^{-r}\). This finite example diagnoses the conditioning step. The actual ordinary builder uses fresh rounds and a verified exhaustive fallback. [Uniform node bound](../partition/proof.md#a-finite-sample-with-an-exact-allocation-test)

Random widths give a separate obstruction to a numerical bound in terms of the append count alone. Before the first append choose \(J\ge1\) with \(\Pr(J=j)=2^{-j}\), and supply a numerator of width \(2^J\) and denominator one. Every input is finite, yet the expected number of supplied numerator bits is \(\sum_{j\ge1}2^{-j}2^j=\infty\). The stated writer charges reading the input fields. Equation (1) accordingly retains the actual width under the expectation. [Source field accounting](../rational-inputs/proof.md#rational-partition-predicates)

## Reusing a call mark

Take one pool row with \(q=k=0\) and an empty supplied window. Its physical weight is one. Use four equally likely mark atoms \(J/4\), \(J=1,2,3,4\). Read once at threshold \(2\). A hit selects threshold \(4\) for the next call, and a miss selects threshold \(1\). Each call's grid has one rational threshold and is fixed before that call's designated mark.

| First and second reply | Fresh second word | Reuse the first word |
| --- | ---: | ---: |
| Hit, hit | \(1/8\) | \(1/4\) |
| Hit, miss | \(3/8\) | \(1/4\) |
| Miss, hit | \(1/2\) | \(1/2\) |
| Miss, miss | \(0\) | \(0\) |

After a first hit the fresh second call has hit probability \(1/4\). With a reused word it has probability \(1/2\), because that word is already known to be \(1\) or \(2\). Sharing within one call coordinates heads and levels. Freshness at the next call gives the conditional law in (2). [Finite shared-mark theorem](../shallow-sampling/proof.md#iid-finite-marks)

## Confidence after selecting a call

For a toy stochastic issuer with known target coordinate one and RMS one, let a new uniform five-bit word give output two on word zero and one otherwise. Its conditional probability of exceeding 5% RMS is exactly \(1/32<1/20\) at each call. If the first output is two, stop and return it. Otherwise make one more call and return its result. The probability that the returned output is two is
\[
                1-(31/32)^2=63/1024>1/20 .
\]
The decision to start the second call uses only the first result. This example concerns the logical consequence of a per-call confidence guarantee. The released one-level issuer has its own proved error law. [One-level construction](../shallow-sampling/proof.md#a-paid-one-level-threshold-and-fp32-output)

## A native issuer can change the next append

This example uses the specified BF16-value, FP32-output deterministic issuer. All unlisted coordinates are zero. With \(q=e_1\), supply two rows
\[
            (k_1,v_1)=(0,e_1),\qquad
            (k_2,v_2)=(-e_1/64,-e_1).
\]
The unscaled dot deficits are \(0\) and \(1/64\). Both are in the first score bin of width \(1/32\). Every score-bin cut used in the weighted sums contains both rows. The separate maximum search can distinguish them. All block and value-group counts are exact on these raw leaves. The same positive step coefficient multiplies opposite values. The issuer's numerator is zero and it emits FP32 zero. [Step coefficients and native output](../shallow-sampling/relative-issuer.md#nonnegative-differences-of-coefficients)

The first coordinate of the dense output is \(o=(e^u-1)/(e^u+1)\), with \(u=1/(64\sqrt{128})\) and \(M=1\). From \(e^u\ge1+u\) and \(\sqrt{128}<12\),
\[
       o\ \ge\ \frac{u}{2+u}\ >\ \frac1{1537}\ >\ \frac5{8192}
                        \ >\ \frac1{2048}.
\]
Also \(o=(1-e^{-u})/(1+e^{-u})<u<1/512\), well inside the strict \(0.019M\) certificate for the issued zero. Since \(5/8192\) is exactly representable in FP32, nearest-even rounding of the dense output is also above \(1/2048\).

Let the observed coordinate choose the third value. Append \(+e_1\) when it exceeds \(1/2048\), and \(-e_1\) otherwise, with key zero either way. Use \(q=0\) for the next query. The dense run appended \(+e_1\) and its next true mean is \(+e_1/3\). The deterministic issuer run appended \(-e_1\) and its next true mean is \(-e_1/3\). On the latter prefix the issuer returns the nearest FP32 representation of \(-1/3\) in the first coordinate, with zero in the others. Both prefixes have RMS one. This exhibits a difference of \(2/3\) in subsequent dense targets using only inputs allowed by the theorem. The hand calculation and exact finite checks concern this constructed decision rule. Its frequency and consequences in a learned decoder are empirical questions. [Exact checks](check.py) · [Receipt](receipt.json)
