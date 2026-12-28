# From local arithmetic to a strict head decision

For the [pinned head](tc-head-replay.md) and the [one-block compact reader](tc-online-reuse.md), the [challenge](../lean/DecisionCertificates/StrictCutoff/KernelChallenge.lean) fixes original features $x,v$, weight rows $W$, labels $y,t$, a single decoded cutoff $\tau$ and two traces. Its target is
$$
 (x^\top v)\big(\operatorname{softmax}(Wx)-e_y\big)^\top
             \big(\operatorname{softmax}(Wv)-e_t\big).
$$
In particular, packing a candidate changes a trace, while the target still uses $x$. The [proof of `Guard.solve`](../lean/DecisionCertificates/StrictCutoff/Kernel.lean) concludes that the reported endpoints contain this target, any early decision equals the strict comparison and exact resolution on the ambiguous branch gives the same answer. A score enclosure is a conclusion here.

The [separate decision challenge](../lean/DecisionCertificates/StrictCutoff/Challenge.lean) works for any linear order with decidable comparisons. A missing or reversed report requests exact work. On a valid interval $[l,h]$, $l>\tau$ accepts, $h\le\tau$ rejects, and $l\le\tau<h$ requests exact work. Equality at the upper end rejects even for a negative threshold. The [proof](../lean/DecisionCertificates/StrictCutoff/Proof.lean) uses the same threshold word on both paths and requires the fallback result only when needed. Decoding, finite checks and constructing an exact answer are obligations for the caller.

## What the stronger proof consumes

| Hypothesis | Meaning in the replay |
| --- | --- |
| `Exp` | Over an ordered field, $E(0)=1$, $E(a+b)=E(a)E(b)$ and $1+a\le E(a)$. The intended real exponential is supplied externally. |
| Distinct rows and label membership | Every class occurs once. Both labels belong to this head. |
| `Evaluated`, twice | A 16-lane product on the actual used features, local errors, measured norms, a computed radius, guarded shifted masses, two reductions and rounded divisions on one common row per side. |
| `Terms` | Computed positive, negative and two tail contributions on the specified masks agree with reductions on those same rows. The masks themselves need no exact ranking. |
| `GainSteps` | Both radii are below 16 and the computed multiplicative allowance follows the stated elementary operations. |
| `Feature` and `Outward` | Two bounded reduction trees for the feature dot and its absolute sum, endpoint inequalities in the correct direction and a reported hull enclosing all four corner products. |
| Correct fallback when requested | The Boolean result agrees with the same exact score and threshold if the interval is ambiguous. |

The statement does not verify IEEE decoding, a compiler, a particular array traversal or the Python fallback. Matching the [implementation](tc-strict-product.md) to the hypotheses requires finite data throughout, exact widening, the stated packing and lane order, no reassociation or contraction in the strict loop, and covered addition trees. It also requires unchanged operands and matching IDs on every reread. The NumPy square in the compact code must act as the rounded product, and every outward operation must satisfy its indicated inequality. The [stale-input examples](tc-online-reuse.md#which-equalities-can-be-trusted) show why checking a few probes cannot establish identity.

## Dot trees and measured norms

The [tree proof](../lean/DecisionCertificates/StrictCutoff/Dot.lean) allows signed terms. It bounds each term's perturbation by its magnitude times $\gamma_D=Du/(1-Du)$ with $D=d/16+17$ for these logits. A depth limit alone would be insufficient without the nominal expression and local error constraints. The [radius proof](../lean/DecisionCertificates/StrictCutoff/DotRadius.lean) covers measured sums of squares, square roots and the four rounded operations combining the norms. The bound $\gamma_D\le 3Du/2$ at the allowed sizes leaves room for replacing exact norms by measured ones. For the feature dot, two possibly different reduction trees justify an absolute allowance of $2^{-41}$ times the **computed** absolute sum.

A check of the correspondence on the input domain is short. The represented factors are multiples of $2^{-55}$ and are at most $2^{12}$ in magnitude. Products lie on the $2^{-110}$ lattice. Rounding preserves it since any coarser grid is a multiple of this step and finer grids represent each such value exactly. A subtree with $s$ terms has absolute value at most $s2^{24}$ by monotonicity and representability of this upper bound. Thus every computed logit has magnitude at most $2^{34}$, the span is at most $2^{35}$ before its much smaller guard, and any positive gap is at least $2^{-110}$.

The [exact controls](../artifacts/tc-decision-sprint/t-dot-checks.txt) include $2^{24}+1-2^{24}$, which can return zero in binary32. Replacing 1 by $2^{-30}$ can give zero even in binary64. A packing example rounds $1025/1024$ to 1. Its error would exceed the arithmetic allowance $9/4194304$ alone.

## A positive mass without a library exponential

The [scalar challenge](../lean/DecisionCertificates/StrictCutoff/MassChallenge.lean) specifies the nested degree-16 polynomial, reciprocal and nine squarings. Write $u=2^{-53}$, $\delta=17/2^{57}$ and $T=2^{-38}$. The [error relation](../lean/DecisionCertificates/StrictCutoff/MassAlgebra.lean) `Near E x y c` means both quantities are nonnegative and each is at most the other times $E(c)$, for $c\ge0$. This allows zero without taking its logarithm.

* The [polynomial proof](../lean/DecisionCertificates/StrictCutoff/MassTaylor.lean) derives the analytic error using finite differences and the three exponential laws. For $0\le a\le1/2$ it partitions $[0,a]$ into $2^{53}$ steps of length $au$. Induction gives a fractional loss at most $2au\le u$ in each direction. This is one proof by induction, with no enumeration of the grid. At $a=1/2$ the last monomial is $1/1371195958099968000$ and the polynomial is $753573314139152971/457065319366656000$.
* In the [rounding proof](../lean/DecisionCertificates/StrictCutoff/Mass.lean), 48 Horner roundings and one reciprocal use $49\delta$. The analytic approximation and argument perturbation add $\delta$ each. Nine squarings give $(512\cdot51+511)\delta=26623\delta$. The two strict ratio bounds use $E(26623\delta)<1+T$. Substituting the original logit adds its logit radius.
* The [nearest projection proof](../lean/DecisionCertificates/StrictCutoff/MassNearest.lean) assumes nearest projection on the dyadic values $k/2^e$ with $0\le k\le2^{53},0\le e\le1074$ for nonnegative arguments through $2^{40}$. Either nearest choice at a midpoint works. Given the logit range and gap above and a passing **rounded** span guard, `Nearest.arithmetic` and [`Binary64.range`](../lean/DecisionCertificates/StrictCutoff/MassRange.lean) establish the scalar `Guarded` and `KernelSteps` assumptions. `Nearest.mass` combines the results and proves that the mass lies in $[2^{-448},1]$. These assumptions do not cover every later gain operand.

For intuition about underflow, the nested polynomial stays between 1 and $3/2$ down to the penultimate stage and below $7/4$ at the last stage. A rounded reciprocal is at least $9/16$. The first three squares can be compared with exact dyadics through $(9/16)^8>2^{-7}$. Six more squares give the lower bound $2^{-448}$. A sum of no more than 200,000 masses is bounded by $2^{18}$ by comparison with unit leaves. Nonzero normalized entries are at least $2^{-466}$ and products of two are at least $2^{-932}$. These lower bounds justify normal-range reasoning for the positive products and sums. Outward endpoint operations allow gradual underflow separately.

## Reductions and cancellation

The [reduction proof](../lean/DecisionCertificates/StrictCutoff/Reduction.lean) requires a tree of depth at most 200,004 with nominal sum and nominal absolute sum both equal to the intended nonnegative expression. It bounds the relative error by $1/40000000000$, then charges $R=2^{-35}$ in the exponent. A rounded peak times a rounded nonnegative sum fits the same format. [`Scaled.tail`](../lean/DecisionCertificates/StrictCutoff/KernelFixture.lean) moves an exact scale to the leaves, then charges the final multiplication as one more perturbation.

After the common shift cancels, a normalized entry or off-label total costs $e(r)=2(T+r+R)+\delta$. The [masked terms](../lean/DecisionCertificates/StrictCutoff/Terms.lean) cost $e(r_x)+e(r_v)+R$ before subtraction. The [gain proof](../lean/DecisionCertificates/StrictCutoff/Gain.lean) uses a reciprocal, five squarings and $s=1+2^{-32}$. Its rounded factor is at least $E(r+2^{-33}-96\delta)$. The rounded product and square thus supply at least $E(2r_x+2r_v+4\cdot2^{-33}-387\delta)$, enough even after the compact variant's additional rounded multiplication by $s$.

The [overlap identity](../lean/DecisionCertificates/StrictCutoff/Overlap.lean) splits the gradient into positive contributions and a separately computed negative term. Dense reading inspects every class and has zero omitted contributions. Compact reading uses the lower of two peak-times-sum bounds on the uninspected part. The [inflation theorem](../lean/DecisionCertificates/StrictCutoff/Inflation.lean) and outward corners finish the proof without a relative error assumption on a nearly cancelling signed result.

## A nonempty example and implementation boundaries

[`Witness.demonstrated`](../lean/DecisionCertificates/StrictCutoff/KernelFixture.lean) instantiates the arithmetic challenge with exact rounding, the supplied exponential laws, two zero weight rows, distinct labels and $x=v=(1/4)^{16}$. The true score is $-1/2$. The deliberately loose interval $[-2,-1/8]$ rejects at zero and requires repair at $-1/2$. The tie rejects.

The [native probes](../artifacts/tc-decision-sprint/t-kernel-review.py) and [output](../artifacts/tc-decision-sprint/t-kernel-review.txt) separate two implementation boundaries.

1. Set $w_0=e_0,w_1=-2^{-13}e_1$ and $x=v=256e_0+2^{-32}e_1$. The exact span of the two computed logits is $256+2^{-45}$. Its binary64 subtraction rounds to 256 and passes. Raising the second feature by one binary32 step makes the span check fail. The [exact mass fixture](../lean/DecisionCertificates/StrictCutoff/MassFixture.lean) includes the endpoint with logits $(0,-256)$ and computed masses $(1,1791475246126001/2^{420})$.
2. With four identical rows $2048e_0$, $d=240$, $x=v=2048e_0$ and distinct labels, the FP32 radius is 16 despite a zero logit span. Dense scoring requests repair and returns true, false, false at the predecessor of $-2^{20}$, the exact tie and the successor. The compact writer aborts at that radius.

The [Python replay](../scripts/check_tc_arithmetic.py) and [Lean evaluator](../lean/DecisionReplay/Arithmetic.lean) compare individual logits with rational lane calculations, masses with two nearest-rounding calculations, gain pairs and one-row calibration decisions. The [results](../artifacts/tc-decision-sprint/lean-arithmetic.log) cover 92,304 coordinate products, 244 mass tests, 85 gain pairs and 233 one-row cases. This tests correspondence on small inputs. The [head timings](tc-head-replay.md) and [reuse timings](tc-online-reuse.md) come from separate charged runs.
