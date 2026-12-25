# A whole class of shared decoders can lack a best code

Even **three bits per draw, strictly positive data and two independent targets per draw** can give a feasible second-error budget with no least first error. The sender may inspect everything and randomize. Optimizing the books as well as the sender does not restore a minimum. The problem is in the set of available reconstructions, so changing the optimizer cannot repair it.

The result rules out a *universal attainment guarantee* for the product decoder below. It does not refute a theorem of [Sao et al., §10](https://arxiv.org/html/2609.05641v1#S10). Their Open Problem 4 asks for sharp finite-rate laws. Specifying which quantities have finite representations is essential to such a law.

## What is fixed and what can change

Each draw has one real $2\times2$ weight $X$ and two columns $Y_1,Y_2$. Its targets are $XY_1,XY_2$. The receiver has a public book of matrices $U_i$ and two books of columns $v_j,w_l$. It decodes three indices to
$$
        U_i v_j,\qquad U_i w_l .
$$
The sender may choose the three indices together, possibly at random. Separate senders use their own inputs only and can share input-independent coins. In either case **the books are fixed across draws**. We may design them from the distribution. Arbitrary finite real entries, unbounded magnitude and precision, and no per-draw side channel or postprocessing are allowed. The one-bit example stores 16 real entries and transmits three bits. Public book capacity and per-use rate are different resources.

Let $D_t$ be the mean squared Euclidean error on product $t$. Among all codes with $D_2\le B$, how small can $D_1$ be?

## Four equally likely draws

| Draw | Product 1 | Product 2 |
|---|---:|---:|
| $L_1$ | $(1,1)$ | $(2,4)$ |
| $L_2$ | $(2,2)$ | $(2,4)$ |
| $H_1$ | $(4,7)$ | $(3,6)$ |
| $H_2$ | $(11,20)$ | $(3,6)$ |

These are actual shared products. Put $g=(1,1)^\top$, $z=(1,2)^\top$ and let $E$ have diagonal 1 and off-diagonal $1/20$. On low draws set $X=[g\ z]E^{-1}$, $Y_1=E(j,0)^\top$, $Y_2=E(0,2)^\top$. On high draws take $X=[g\ 3z]E^{-1}$, $Y_1=Ef_j$, $Y_2=E(0,1)^\top$, where $f_1=(1,1)^\top,f_2=(2,3)^\top$. Every input entry is in $[1/20,7]$. Each weight and each two-column target matrix has determinant at least one.

Use two words per field. Negative budgets are infeasible. For **every** nonnegative budget the first infimum is zero, with the following exact cutoffs for attaining it.

| Sender | Smallest $B$ allowing $D_1=0$ |
|---|---:|
| Separate, including shared coins | $1$ |
| Joint, including arbitrary message probabilities | $1565/7252\approx 0.2158$ |

**An approaching sequence.** Decode the two weights as $[g\ \epsilon z]$ and $[g\ 3z]$. Use first words $f_j$ on both rows and second words $(0,2/\epsilon)^\top$ on the low row and $(0,1)^\top$ on the high row. Every second prediction is exact. The two low first errors are $\epsilon z,3\epsilon z$. Thus $D_1=25\epsilon^2/2$. With $\epsilon=12/A^2$, a common change of coordinates makes every book entry strictly positive and at most $A$ for $A\ge16$, without changing either product. At $A=16$ this gives $(225/8192,0)$. Doubling the cap divides the first error of this code by 16.

**Why zero fails.** Four different first targets use all four first-message cells. At least one matrix has to produce two independent first targets. The two first words are therefore a basis. With separate senders the identical low weights force both low targets into the same matrix row. It maps that entire basis onto the diagonal. Its closest second prediction to $(2,4)$ is $(3,3)$, at squared distance 2. The two low draws alone cost $1$ on average.

A joint sender can move the lows to different rows. In the first-word basis the matrices then have the two assigned first targets as columns. Up to relabeling there are four mixed layouts. Least squares on all possible second-word assignments gives the four optima $5/4,101/292,2909/2768,1565/7252$. In particular the last layout wins. The [exact matrices and two second words](../shared/theory/positive-vectors.md#four-draws-and-an-extra-word) attain its threshold. Zero mean first error forces zero error at every used message. Randomization cannot improve on the best compatible deterministic second choices. The [separate endpoint](../shared/positive/Positive/Endpoints.lean) gives equality at 1. At $B=1/4$ joint encoding therefore achieves zero first loss and separate encoding has **no minimizer**. At $B=0$ neither has one.

## A magnitude bound and more bits

With fixed finite field sizes, finite inputs and a closed bound on book entries, compactness restores existence whenever feasible. For signed real entries in $[-A,A]$, write $F_A(B)$ for the best first error. For each fixed $0\le B$ below the applicable one-bit threshold,
$$
     \lim_{A\to\infty} A^4 F_A(B)=\frac9{10}(1-\sqrt B)^2 .
$$
At and above the threshold the optimum is eventually zero. At $B=0$ this constant is $0.9$, whereas the strictly positive approaching code above has constant $1800$. They serve different purposes. The [cap proof](../shared/theory/positive-vectors.md#pure-assignments-and-the-cap-converse) bounds how much a large second word can move a prediction off the diagonal. The [uniform extension](../shared/theory/positive-uniform.md) also covers budgets moving with the cap. Near the joint cutoff a small change of a mixed table can be cheaper. Its cost varies quadratically in the distance to the cutoff.

For **every** triple of positive integer bit counts there is a finite positive law with this failure at $B=0$. The law can depend on the rates. For $p,h,q$ words, respectively, the construction takes $h(p+q-2)$ draws. It separates first labels so that every near-perfect solution must occupy the entire $p\times h$ table, then rules out alternative assignments by rank and by the second targets. With two first words, joint access always lowers the attainment threshold for this family. With at least three, the family has the same threshold under both rules. The threshold computation may take factorially many assignments and exponentially many least-squares fits. There is no efficient-search claim.

* For this width-two model with independent paired targets, if any one field has only one word, simultaneous zero, whenever approachable, can be achieved under the [stated kernel hypotheses](../shared/theory/positive-vectors.md#where-closure-returns).
* On the fixed four-draw law, adding a third first word already solves the separate-sender problem at zero budget. Giving the decoder a free remapping would also change the question.
* In [the scalar example](attainment.md) zeros matter. Strictly positive target products give existence at inner width one. Bounded source entries and positive inputs alone provide no such guarantee at width two.
* The [measured W4A8 policy](shared.md) has a finite menu of representable reconstructions. It has minima at every feasible budget. Some cannot be chosen by any weighted sum of the losses. Failure of that particular optimization method is logically independent of nonexistence in the real-book model.

These are constructed obstructions. Their frequency on trained models has not been estimated. The useful precheck is which decoder contract is being used and whether the books are compact. It is unsafe to infer compactness from the number of transmitted indices.

## Evidence and limits of the verification

* [Lean challenge](../shared/positive/Positive/Challenge.lean), [proof](../shared/positive/Positive/Proof.lean), [instructions](../shared/positive/README.md) and [independent formal review](../reviews/positive-formal/review.md). `Positive.solution` proves the four-state law, approximating family and sharp thresholds. The proof checks all joint kernels. The reduction of arbitrary input-independent randomness at separate senders to finite tables is a written argument. The clean 4.36.0 build, 13 kernel replays, 41 axiom reports and 15 exact fixtures passed. An independent rational check compared 384 joint and 32 separate assignments.
* [General proof and checks](../shared/theory/positive-vectors.md), [assignment review](../reviews/positive-vectors/review.md), [limit review](../reviews/positive-limits/review.md) and [uniformity review](../reviews/positive-uniform/review.md). The larger alphabets, sharp asymptotics and statements about other widths are mathematical arguments with exact checks on small instances. They are outside the Lean theorem.
* [Classical partial-matrix distinction](attainment.md#earlier-result-and-what-the-argument-adds). A divergent unused entry can obstruct completion for fixed indices. Here one must additionally exclude **every reassignment of indices**, including those available to a randomized joint sender. No historical priority claim is made.
