# Does the counterexample rule out a whole class?

**Yes. It rules out a universal promise of a best code, even after optimizing all encoders and all real codebooks in the stated class.** There need not exist a single minimizer. This is stronger than failure of a search method. It is narrower than ruling out a sharp lower bound. The examples have a sharp lower bound, a sequence of better codes and a proof that no finite one can attain it. They do not contradict a theorem of [Sao et al.](https://arxiv.org/html/2609.05641v1#S10).

The distinction is operational. When the reconstruction words live on a fixed finite grid, there are only finitely many choices to check. In these counterexamples only the **number of indices per draw** is limited. The entries of the public books can grow arbitrarily large. For a finite source, putting them in a closed bounded box restores existence under the stated compact encoding rules. The measured [W4A8 workload](shared.md) is finite and has attainable answers.

## The decoder matters

One shared matrix index and two private indices select words $U,v,W$. The receiver outputs $Uv,UW$, using the same $U$ twice. The books and their allocation are chosen before the draw. The largest sender class sees everything and may randomize. The rate counts all $rhq$ possible triples from book sizes $r,h,q$, including unused triples. No new book, transform, arbitrary joint lookup table, decoder seed or remapping is supplied on each use.

The simplest positive example that survives free allocation has **four draws, three bits, one shared $3\times2$ matrix, one vector and one three-column second product**. The second product always has rank two, the maximum at that inner dimension. Every input entry is positive. Here is the entire frontier at eight available triples.

| Second squared-error budget | First squared-error answer |
|---|---|
| Below 0 | Infeasible |
| From 0 up to but excluding 0.0001 | Infimum 0, no minimum |
| 0.0001 or greater | Minimum 0 |

There is an elementary reason. The four distinct first targets must occupy all four first-message cells. The second products force separate private words and keep the two low draws on one shared matrix. The two high first targets are independent, so the first private words must form a basis. The two low first targets are on one line. Exact recovery would force their matrix to send the entire basis to that line. Its second product would lose a fixed transverse component and pay 0.0001 in mean squared error. In contrast a nearly collapsed matrix and a growing private correction get the second product exactly right while the first error tends to zero. Three rank tests exclude every reassignment or alternative split. The argument even allows stochastic encoding.

**What repairs it.** Twelve possible triples suffice for an exact fit and fewer cannot work. This means a fourth bit in fixed-length use. If only the *used* triples were charged through a free arbitrary lookup table, the exact construction could list just four. That is a different decoder. Under a signed entry cap $A$, the least first error at fixed $0\le B<0.0001$ is asymptotic to $(0.01-\sqrt B)^2/(10 A^4)$. The [uniform review](../reviews/joint-cap/review.md) gives finite two-sided relative bounds. [Full proof, inputs and constructions](../shared/theory/rectangular-rate.md) · [Independent assignment audit](../reviews/joint-rect/review.md) · [Rational checks](../shared/theory/check_rectangular_rate.txt)

## A sharp threshold by matrix dimensions

For a joint sender and a finite source, let the shared matrix have $m$ rows and $k$ inner columns, $k\ge2$. Require every first product to be a nonzero vector and every second product to have $n$ columns and rank $k$. Thus $m,n\ge k$. The table gives the **first total integer bit rate** at which there exists a law in the class where both errors can approach zero without ever reaching it. The example law may depend on the rate.

| Shared rows | Second output columns | First possible rate | Smallest rate's witness size |
|---|---|---:|---:|
| More than $k$ | More than $k$ | 3 | 4 draws |
| Exactly $k$ | More than $k$ | 4 | 8 draws |
| More than $k$ | Exactly $k$ | 4 | 8 draws |
| Exactly $k$ | Exactly $k$ | 5 | 20 draws |

This compares *possible nonattainment of simultaneous zero*. The lower-rate guarantees do not cover positive optima. The proof below threshold puts each connected group of second-product factorizations into bounded coordinates, then uses either alignment of the first word or a change in allocation to join the groups. If $m=k$, the identity is available as a common matrix. If $n=k$, an invertible second word can be absorbed into the matrix. Either freedom costs the obstruction one more bit. Dropping the nonzero-vector condition permits a two-bit failure even with rank-two second products. The [audit](../reviews/shape-size/review.md) supplies that example.

For every rate at or above the threshold, a positive law in the proof has infimum zero at every nonnegative budget. The exact-first cutoff is $4\delta^2/N$, with $N$ the number of draws and $\delta$ an explicit source parameter. One additional bit restores exactness. In the case $m>k=n$ the exact packed capacity can distinguish joint and separate senders even when both round to the same bit rate. At eight matrix groups the counts are 90 and 96. Separate field rounding for the 90-slot construction needs eight bits, while the 96-slot construction fits seven. The [shape argument](../shared/theory/shape-rate.md) uses a different law from the 0.0001 example above. [Threshold audit](../reviews/shape-core/review.md) · [Uniform cap audit](../reviews/shape-cap/review.md) · [Exact checks](../shared/theory/check_shape_rate.txt)

## Which assumptions change the answer?

| Contract | Result and boundary |
|---|---|
| Scalar with zeros allowed | [Two bits suffice](../shared/theory/scalar-rate.md) even for a joint sender with arbitrary allocation. One bit always admits a minimizer at feasible budgets on a finite scalar source. Strictly positive scalar products restore existence. [Audit](../reviews/scalar-rate/review.md) |
| Positive, square width two, one bit per field | In the [first positive example](positive.md) the exact-first cutoff is $1565/7252$ for joint and 1 for separate encoding. Lean and 384 exact joint assignment checks support this case. |
| Free allocation and a sufficiently wide matrix | If $k\ge n_1+n_2$ a joint sender can place arbitrary product pairs side by side in the shared book. Conditional means and a single possible randomized state suffice. At every feasible budget a best code exists and can be found by enumerating assignments and their edges. This can be exponential. [Proof](../shared/theory/bit-allocation.md#joint-access) |
| Separate weight and input senders | For every total rate of at least three bits there is a positive width-two example where no reallocation attains the first infimum below second budget 1. A matrix chosen without seeing both requests cannot use the preceding construction. [Audit](../reviews/allocation/review.md) |
| No parallel distinct labels, two vector products | [Five bits with a prescribed split](../shared/theory/vector-closure.md) can already fail on eleven draws. The $4,2,4$ books exclude every reassignment. Changing to $8,1,4$ allows an exact joint fit. The smaller four-slot dependence in the same proof only obstructs a particular assignment. [Five-bit audit](../reviews/five/review.md) · [Compatibility audit](../reviews/vector-closure/review.md) |

In the two-bit scalar example the three first targets are $0,128,4$ and the second targets $0,0,4$. The first minimum is $8/3$ at zero budget. At budget 1 the first infimum drops to zero with no minimizer. At $8/3$ it is attained. The [capped solution](../shared/theory/scalar-rate.md#exact-solution-for-a-prescribed-cap) reduces every budget to one scalar optimization above a conservative input-dependent cap. This law uses a zero and widely different input magnitudes, which motivated the positive examples.

## What a finite register costs

Return to the **square two-column** example with three fixed index bits, one per field. Store its 16 entries once at $b$ bits each. Use exact products and loss aggregation. With zero second budget the least first error for a common signed fixed-point format is eventually the following multiplier times $2^{-2b}$, after choosing the split between integer and fractional bits.

| Format | Odd $b$ | Even $b$ |
|---|---:|---:|
| Two's complement | 8 | 4 |
| Symmetric, both extremes excluded | 10 | 8 |

At the real joint cutoff $C=1565/7252$ the deterministic order is $K^{-2}$, with $K=2^{b-1}$. A joint randomized encoder achieves order $K^{-4}$, paying for its own coins. With at most $s$ fair bits its order is $\min\{K^{-2},K^{-4}+2^{-s}\}$. Exact first output requires $C+\Theta(K^{-2})$ in either case. These are eventual statements. At nine register bits two switch points are in the opposite order from their eventual ordering. At 13 fractional bits an asymptotic random switch would demand probability greater than one. Neither small-width case is silently counted.

[Integer construction and converse](../shared/theory/positive-fixed.md) · [Integer audit](../reviews/fixed/review.md) · [Stochastic audit](../reviews/mixed/review.md) · [Additional smaller caps](../shared/theory/positive-small-caps.md) · [Small-cap audit](../reviews/small-caps/review.md)

These laws separate transmission, storage, precision and randomization. They make no prevalence claim on real models and no assumption that finite representability makes optimal search cheap. They narrow what a general answer to [Open Problem 4](https://arxiv.org/html/2609.05641v1#S10) could promise. The joint shape theorem also gives a way to test future claims. Check the shapes and ranks first, and specify whether the receiver stores a Cartesian product of fields, a free pair table or a fixed representable grid.
