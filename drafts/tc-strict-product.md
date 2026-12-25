# A checked strict cutoff for a small CPU head kernel

The target is the [T2d precision question](../investigation/fb1b77f6-13da-4d19-9342-60b74adb781a.md). Use the [head score](strict-head-signs.md) $S=H(p-e_y)^T(q-e_t)$, $H=x^T v$, $p=\operatorname{softmax}(Wx)$ and $q=\operatorname{softmax}(Wv)$. Compare with the **same** represented finite cutoff $\tau$ everywhere. The Qwen cutoffs are binary32 words widened exactly to binary64. The small predecessor and successor controls instead use binary64 words. In particular the cutoff is never packed with the candidate.

[Kernel](../scripts/tc_strict_dot.cpp) · [Replay](../scripts/replay_tc_t2_certified.py) · [Decision proof](../lean/DecisionCertificates/StrictCutoff/Proof.lean) · [Exact comparator](../scripts/exact_tc_t2_fallback.py)

## Arithmetic contract

The [arithmetic proof](tc-kernel-proof.md) now derives an enclosure from local rounding and reduction obligations in Lean. The correspondence of those operations to the compiled C++ loops, NumPy reductions, data layout and endpoint instructions is a separate written argument. The proof gives no guarantee about a replacement library kernel.

The guarded path takes a finite bias-free binary32 head exactly representable in BF16. Each nonzero input magnitude lies between $2^{-32}$ and $2^{12}$ inclusive. The width is a multiple of 16 at most 1,024 and there are at most 200,000 classes. The packed mode rounds only candidate features to BF16 with nearest-even bit rounding and widens them before the FP32 kernel. FP32 uses the original features. The validation path and the wide repair always use the original features in the FP64 kernel. A pair of ordinary library products, with either FP32 or FP64 operands, serves as a timing and disagreement control.

Assume binary32 and binary64 round-to-nearest with ties to even for elementary arithmetic, correctly rounded square root, IEEE gradual underflow, exact widening, and no reassociation, contraction or extended intermediates in the C++ loop. The Python bound uses binary64 NumPy operations, sums by ordinary additions in any tree and adjacent representables via nextafter. The certificate does not rely on BLAS or a vendor exponential error bound. The driver checks inputs before using the C++ entry points. Unsupported shapes, values or rounding modes stop the run, as does a **rounded** within-row logit range exceeding 256. Passing the raw C++ span check alone does not establish the input conditions. These are domain restrictions, not claims about arbitrary finite logits. A rejected call produces no decision.

### Dot products

Let $z$ be the used candidate feature, after packing if applicable. Let $D=d/16+17$ and $u=2^{-24}$ or $2^{-53}$. In each logit a product travels through at most $d/16$ lane additions and 16 final additions. Nonzero products and partial sums lie on a lattice of step at least $2^{-110}$, and absolute sums are at most $2^{34}$. No underflow or overflow occurs in these dots. The relative error per term in the expanded sum is at most $(1+u)^D-1\le Du/(1-Du)$. Cauchy–Schwarz gives a uniform logit radius
$$
 r=\widehat M\{(1+2^{-32})\widehat{\|x-z\|}+2Du\widehat{\|z\|}\},
 \qquad M=\max_i\|w_i\|_2.
$$
Hats are measured binary64 norms. The absolute packing differences are exact by proximity. Products of binary32 values in binary64 are exact. Positive sums, the root and final operations use fewer than 1,040 rounding steps on each path. Their relative uncertainty is below $2^{-42}$ per norm and below $2^{-40}$ combined, covered by the two inflations. For the feature dot, $2^{-41}$ times the computed sum of absolute products bounds its absolute error by the same argument. Widen both feature endpoints by a neighbor.

### Positive masses

Subtract the same computed anchor from the exact and approximate logits of each row. This changes neither distribution. For a computed logit $z_i$ and computed maximum $m$, use $a=(m-z_i)/512$, sum the positive Taylor polynomial for $e^a$ through degree 16 by nested multiplication, take the reciprocal, and square nine times. The kernel checks $0\le a\le1/2$. The exact difference before rounding divided by 512 is at most $1/2+2^{-52}$. Its perturbation is at most $2^{-53}$. Through the reciprocal each monomial passes through at most 49 rounded operations. The omitted positive tail is bounded by $2(1/2)^{17}/17!<2^{-63}$. With $u=2^{-53}$ the absolute log error before squaring is below $55u$ (use $|\log(1+e)|\le |e|/(1-|e|)$). The nine squarings amplify this by 512 and add at most $511\cdot 2u$ in log error. The resulting absolute log error is below $2^{-38}$. All masses are positive normal doubles, even products of two normalized masses exceed $e^{-513}/(200000)^2$.

For a radius $r<16$, let $F$ be the computed value of
$$
 (1+2^{-32})(1-r/32)^{-32}.
$$
At or above 16, the dense procedure requests repair. The compact writer stops without a return. Since $e^r\le(1-r/32)^{-32}$, $F$ covers each mass multiplicatively in both directions. It also has ample slack for the reductions. The computed reciprocal and five squarings cost less than $2^{-44}$ in log error. Each positive sum of at most 200,000 terms costs less than $2^{-35}$, even in serial order. A normalized entry or off-label probability sum is a ratio, so its log uncertainty is at most $2r+2(2^{-38}+2^{-35})+2u$. A product of two such entries followed by another positive sum and at most four elementary operations is therefore covered by
$$
 G=(F_x F_v)^2.
$$
Indeed the extra log allowance from four slack factors exceeds $8\cdot10^{-10}$ after rounding, whereas the combined error above is less than $2\cdot10^{-10}$. Zero terms are exact.

### Cancellation and strict comparison

Write $p^0,q^0$ for the probabilities with their own label entries set to zero and let $P,Q$ be the respective off-label masses. Sum these directly, never by subtracting a nearly unit probability from one. Compute
$$
 A=(p^0)^Tq^0+\mathbf 1_{y=t}PQ,\qquad B=p_t^0 Q+q_y^0 P.
$$
The unscaled alignment is $A-B$. Both components are sums of nonnegative terms, so an enclosure is
$$
 [\widehat A/G-\widehat B G,\ \widehat A G-\widehat B/G].
$$
Round out each endpoint operation, then multiply by the feature interval using all four corners, again outwards. Accept if the lower endpoint exceeds $\tau$, reject if the upper endpoint is at most $\tau$, otherwise repair. This handles either sign of $H$. A full recomputation in the guarded FP64 kernel is charged once per ambiguous candidate across all validation examples and both cutoffs. Still unresolved small cases use exact dyadic products followed by the rational tie test and outward exponential refinement. Wide cases get the independent [directed audit](../scripts/audit_tc_t2_cutoff.py). If even that fails to separate, form the full exact rational logits and use the [multiplicity filter](tc-sparse-ties.md) followed by coefficient grouping and rational refinement. Missing, reversed or nonfinite reports request repair. A nonfinite cutoff is rejected as invalid input. The rational algorithm terminates given sufficient resources but supplies no practical uniform precision bound or wide-tie budget. A failure of the input or kernel contract, including an unsupported logit span, stops the replay before any answer is returned.

### What the comparison measures

Time starts with resident, shape-checked arrays. Input validation is recorded separately. Per call, include head preparation, validation, candidate products, mass formation, signed reduction, comparison, and all repairs. Both cutoffs share one pass. Library modes use library products, binary64 exponentials and the same signed reduction, without a certificate. The reference is a separate guarded FP64 call. Compare every timed flag with it, check overlap of the first-stage and reference intervals, and require identical repair masks and decisions across repetitions. Overlap is a diagnostic, not evidence of containment by itself. Independent small exact controls and directed witnesses complement the arithmetic argument. The timing samples concern one CPU worker and the stated caps. They do not describe native BF16 device throughput.
