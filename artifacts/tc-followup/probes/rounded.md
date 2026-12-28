# Making the entire order survive ordinary binary32 reductions

The exact [single-function classifier](same-function.md) admits a bad reduction order for a particular dot product. The opposing head and hidden terms are much larger than the differences between levels. [An independent test](../reviews/same-function/review.md) gives a top-set reversal. Here is a version safe under the operations below. Keep the examples and candidate gradients, and append four zero columns to the matrix $A$, with zero coordinates on $\theta$. Leave the shears as identity on those coordinates.

## Change only the query

Use $(0,1/32,0)$ instead of $(0,1/2,0)$ for $H_q$. In the direct hidden query vector $b$ use $1/16$ instead of 1 at the cancellation coordinate. Keep 1 at the variable block's start. In the four new coordinates use $(1,15/32,5/32,1/32)$. Its squared length **including the query head** is
$$
 (1+4+1024+1024+225+25+1)/1024=9/4 .
$$
Still $b^\top S=0$. The head direction and all full cosines are unchanged. Use the zero-logit version with unit signed inputs and multiplier two for an all-dyadic pre-loss and gradient computation. At these inputs a linear reduction selects a single nonzero term or adds zeros, except the equal terms that cancel exactly. The loss cotangent at zero is exactly $\pm1/2$. These observations concern exact binary32 coordinates, independent of how a library might implement a fused loss.

## Scoring contract

Use one occurrence of each coordinate, round-to-nearest binary32 multiplications, arbitrary binary addition trees and correctly rounded square roots. Divide the dot by the product of the two norms. Ordinary multiply-add contraction is allowed. Reuse of known exact norms is also allowed. Do not use reduced-precision products, pre-normalization of individual coordinates, approximate reciprocal kernels or independently perturbed gradients. The update comparison continues to use the exact represented gradients.

The only three nonzero candidate-query dot terms are
$$
             a_i/32,\qquad -a_i/32,\qquad 3j_i\,2^{-34}.
$$
Every partial sum is a multiple of $2^{-34}$ of magnitude less than $2^{-11}$. Thus every reduction order is exact here. The head dot is exact too. No nonzero square in the norm reduction is subnormal. Fewer than 90 nonzero entries participate in any gradient norm. This includes the two readout entries, a cancellation entry, 38 variable entries, a signed axis, 34 completion positions, two fixed entries and one matrix entry. Adding exact zeros is harmless. Each squared norm is a sum of nonnegative products. Following each summand through the reduction bounds the computed squared norm between $(1-u)^{90}$ and $(1+u)^{90}$ times the exact value, where $u=2^{-24}$. Taking square roots, rounding, multiplying norms and dividing put every nonzero score within factors $(1-u)^{100}$ and $(1-u)^{-100}$ of its exact value. Indeed the two square roots together cost 90 perturbation powers from their inputs and two from rounding, followed by two more for multiplication and division. Use $1+u\le(1-u)^{-1}$.

Consecutive positive full levels differ by a factor of at least $1064/1063$. The smallest adjacent ratio of head cosines occurs at the largest insider values. One can check all 63 adjacent pairs directly by squaring. Every ratio exceeds $(1-u)^{-200}$, so all rankings and all restrictions to pilot samples agree with exact scoring. The same update separation now applies to the actual rounded ranking decision. The probe lower bound holds with exact gradient replies even when the tester also knows this rounding algorithm. The proofs do not cover independent errors in a network backward pass or a fused kernel that violates the stated rules.

[Integer checks](rounded.py) · [Output](rounded.txt)
