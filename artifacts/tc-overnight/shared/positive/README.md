# Positive sources with no best three-bit code

Even with zero second error, the first error can be made arbitrarily small. **No code can make both errors zero.** This holds for a joint stochastic sender and unrestricted real entries in the three fixed decoder books. The approaching codes use separate deterministic senders and strictly positive entries.

[Positive.solution](Positive/Proof.lean) proves the four-draw case of [the positive vector example](../theory/positive-vectors.md). The states are equally likely. A message consists of one bit for a matrix $U_i$, one for a column $v_j$ and one for a column $w_k$. The decoder returns $U_i v_j$ and $U_i w_k$. The two losses are mean squared Euclidean errors.

| State | First target | Second target |
|---|---|---|
| $L_1$ | $(1,1)$ | $(2,4)$ |
| $L_2$ | $(2,2)$ | $(2,4)$ |
| $H_1$ | $(4,7)$ | $(3,6)$ |
| $H_2$ | $(11,20)$ | $(3,6)$ |

All entries of the actual source matrices and input columns lie in $[1/20,7]$. Both the source matrix and the paired target columns have determinant at least one on each draw. The constraint $D_2\le B$ is infeasible when $B<0$. The following thresholds apply at every nonnegative budget.

| Access | Infimum of $D_1$ | Budgets attaining it |
|---|---:|---:|
| Separate, including shared coins | $0$ | $B\ge1$ |
| Joint, including arbitrary joint message kernels | $0$ | $B\ge1565/7252$ |

## How the thresholds arise

Zero first error fills the four cells indexed by $(i,j)$ with distinct targets. Put $L_1$ at top left. Either the lows occupy one row, or each row contains one low and one high. At least one row has linearly independent columns, so the two first private words form a basis. Expressing the second words in that basis turns each row into the matrix of its two first targets.

* If both lows occupy one row, both predictions there lie on the diagonal. The closest point to $(2,4)$ is $(3,3)$, at squared distance 2. Two such errors cost 1 after averaging. Separate weight senders must use this layout since the low source matrices coincide.
* In a mixed row, using a single second word costs at least $5/2$ before averaging. Otherwise each row uses both words, leaving two matchings between rows. For each of the four mixed layouts, Lean checks four normal-equation witnesses for a word used on two draws. In the winning layout the rows are $[L_1,H_2]$ and $[H_1,L_2]$. Pairing $L_1,H_1$ costs $845/1813$, and pairing $H_2,L_2$ costs $720/1813$. Their sum divided by four gives $1565/7252$.

The local construction with positive entries bounded by $A\ge16$ gives $D_2=0$ and $D_1=1800/A^4$. Its only first errors are $12(1,2)/A^2$ and $36(1,2)/A^2$ on the lows. At $A=16$ the mean is $225/8192$. The largest second private entry is $A$, so this sequence needs a growing cap. At the exact cutoffs the endpoint constructions allow signed and zero entries.

## Proof map

All declarations below are in the `Positive` namespace.

| Checked statement | Formal role |
|---|---|
| [Challenge, Source, PositiveFamily, CoversKernels, Answer](Positive/Challenge.lean) | Source, product decoder, local information, probabilities and precise claims |
| [source, local_allowed, local_row](Positive/Source.lean) | Actual products and determinants, local functions on the inputs, identical low observations |
| [first_zero](Positive/Loss.lean), [exact_layouts](Positive/Rows.lean), [transfer](Positive/Coordinates.lean) | Exactness on each draw, six possible layouts and the common basis |
| [least_squares, mixed](Positive/LeastSquares.lean), [pure_price and mixed₁ through mixed₄](Positive/Prices.lean) | Squared excess identity, two matchings and 16 exact certificates |
| [exact_first, deterministic_bound](Positive/Lower.lean), [table_bounds](Positive/Probability.lean) | Both lower bounds and their extension to finite mixtures, including zero masses |
| [product_sum, covers_kernels](Positive/Kernel.lean) | Product law on complete assignments preserves any additive loss for a per-draw joint kernel |
| [local_endpoint, joint_endpoint](Positive/Endpoints.lean) | Explicit codes attaining both cutoffs |
| [approachBooks, positive_family, small_positive](Positive/Approach.lean) | Local positive books, entry cap, positive determinants, exact losses and arbitrary accuracy |
| [solution, kernel_threshold, no_zero_pair, no_minimum](Positive/Proof.lean) | Main theorem, direct joint kernel bound and strict improvement below threshold |

A separate table comes from three functions of the respective observed inputs. Randomization is a finite distribution on such tables with the books fixed. Sampling input-independent random tapes before encoding induces this distribution because there are only finitely many tables on the four states. This interpretation of local coins is a written reduction. The joint kernel conversion itself is checked in Lean. The three bits can be arbitrarily dependent within a draw.

The proof uses Lean's field, linear order and ordered ring structures, with `Rat` instantiated in the replay. It requires no Archimedean hypothesis or Mathlib construction of the reals. The result covers the four-state one-bit law. The sharp asymptotic cap constant, other alphabet sizes and the minima of the individual losing layouts remain in the written treatment. The checked $1800/A^4$ is a construction bound.

## Verify

The written evidence is `positive-vectors.md` at SHA-256 `682d6c5c29621b148ec2d3f32b0aec9b7a6f34113982c669589384d911bfd27a` on the sprint based at `40977a9`. Use Lean 4.36.0 with its `leanchecker` and Python 3.11. From this directory run

~~~sh
set -eo pipefail
shasum -a 256 -c SHA256SUMS
python3.11 -B verify.py | diff -u verification.txt -
~~~

[verify.py](verify.py) builds 13 modules in fresh temporary storage with warnings as errors and replays each module with `leanchecker`. [ReplayPositive.lean](ReplayPositive.lean) queries all 41 public theorem dependencies. The driver allows only `propext`, `Classical.choice` and `Quot.sound`. It compares 15 rational fixture lines against Python fractions, covering the four draws, both endpoints, seven caps, and a joint kernel and its 81-entry product table. The first [transcript](verification.txt) line identifies the platform.

A separate clean Lake check can be run in a fresh copy with the same toolchain already on the path.

~~~sh
export LEAN_NUM_THREADS=1
lake --no-cache --wfail build Positive
lake env lean -j1 -M512 -DautoImplicit=false -DwarningAsError=true --run ReplayPositive.lean
~~~
