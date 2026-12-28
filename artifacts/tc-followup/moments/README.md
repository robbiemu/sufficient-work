# What one stored bit must predict

**A finite-rate converse for factor reuse**  
Research note for the [review of PR 22](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428) and [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10)

A weight can be encoded after seeing two requests or stored before either arrives. Even with one bit and three fixed levels, these two information rules give different answers to what the best distortion is, how to attain it and what can be learned from calibration. The distinction survives knowing all the separate spectra and the entire distribution of magnitudes.

**Main result.** In the bounded model below the statistic that controls the price is the gain per unit of second loss on an actual sign reversal, or the corresponding gain *predicted from the weight alone*. For the joint sender the price and a feasible encoder can both be recovered to worst error of order $m^{-2}$ from $m$ deterministic adaptive expectation queries. For the stored weight, even randomizing the queries and adding any finite number of full samples leaves the worst expected pricing error at $127/1024$, exactly the zero-query value. The worst regret of an actual feasible encoder is twice that. A bound on the variation of the conditional reversal probability changes this conclusion sharply.

## One worked example

Take $x$ uniform on $[0,1]$ and put $Z=7/8+x/8$. A fair independent sign $R$ gives the shared weight $X=RZ$. Private factors are $Y_1=S\in\{-1,1\}$ and $Y_2=Z$. Thus the desired products are $RZS$ and $RZ^2$. Let $p(x)$ be the probability of $S=-1$ given $x$, and require only $\int p=1/16$.

Use three public nonempty books of ternary scalars. The product of their sizes is at most two, including unused triples. Install at most four ternary entries plus the split. Decode $UV$ and $UW$ using one shared $U$, with no other information, transform, clipping or scale. The sole transmitted bit can be placed on any one of the three inputs. The books are fixed before the draw. A joint sender may use all three inputs. With separate senders each index depends only on the corresponding input. Source-independent coins are allowed. Errors are expected squared losses. The second constraint is a hard ceiling on that expectation.

In the upper eighth of $x$, use a fair reversal in **A**. Divide that same eighth into eight equal cells numbered zero to seven and reverse with certainty on cells $\{0,3,5,6\}$ in **D**. Everywhere else set $S=1$. These four indices and their complement have the same count, sum and sum of squares. So integration over the cells gives exactly the same two calibration totals in both laws,
$$
       4\mathbb E[Z\,\mathbf1_{S=-1}]=127/512,\qquad
       4\mathbb E[Z^2\,\mathbf1_{S=-1}]=12097/49152.
$$

At $B=1$ the joint sender can send $RS$ and use $V=W=1$. It pays only $\mathbb E(1-Z)^2=1/192$ on the first product. The separate weight sender can do the same in D because its magnitude predicts the reversal exactly. In A the sign cannot be predicted on that interval. The least first loss becomes $1/192+127/512=389/1536$. All 108 book installations are covered by the [allocation proof](calibration.md#exact-curve-when-the-law-is-known). [Independent arithmetic](../reviews/calibration-price/)

If only these two totals were queried, another feature could distinguish this particular pair. The stronger claim is that **for every calibration algorithm with finite bounds** on the allowed resources there are hard laws. The hard law can depend on the algorithm and is chosen before the random seed and samples. The example does not purport to defeat every possible measurement at once.

## Which statistic prices every budget?

Set $d_1=\mathbb E(1-Z)^2$, $d_2=\mathbb E(1-Z^2)^2$, $b=B-d_2$, and $C=4\mathbb E[Zp]$. Below $b=0$ the problem is infeasible. Otherwise start at $d_1+C$ by sending $R$, with the two fixed private signs positive. Changing a correct unit sign at magnitude $z$ costs $4z$ extra. Include a fraction of the following switches up to total spend $b$, taking the largest positive saving per cost first.

| Information at the sender | Spend density | First saving density | Ratio |
|---|---:|---:|---:|
| Joint, switch only on a reversal | $4Z^2p$ | $4Zp$ | $1/Z$ where $p>0$ |
| Weight stored before the inputs | $4Z^2$ | $4Z(2p-1)$ | $(2p-1)/Z$ |

The cost-weighted tail of the positive ratios, together with the baseline, suffices. A threshold with fractional use of ties attains the answer. The multiplier at the threshold proves a matching lower bound. The [full proof](calibration.md) excludes every competing allocation and derives the dual formula. A finite conditional table can be scanned, sorted and indexed in $O(N\log N)$ arithmetic and comparisons and $O(N)$ space, then queried in $O(\log N)$ per budget plus any cost of writing a rule. One first has to obtain the table. If the alternative is just two totals per magnitude bin, a scan suffices to build them. The errors below concern exact integrals, not empirical estimates from an uncharged data source.

## How much calibration suffices?

One expectation query names an integrable real function of a single draw, including any fixed features, and receives its exact expectation. This idealized oracle is more precise than finite-sample averages. A conditional probability function supplied as a primitive, unbounded data, and arbitrary nonlinear oracles on the underlying law change the information model.

| Class | Worst price error | Worst excess loss using a feasible policy |
|---|---:|---:|
| Joint, arbitrary measurable $p$ | $\Theta((m+1)^{-2})$ | $\Theta((m+1)^{-2})$ |
| Separate, arbitrary measurable $p$ | $127/1024$ | $127/512$ |
| Separate, $p$ is $K$-Lipschitz in $x$, fixed $K>2$ | $\Theta_K((m+1)^{-1})$ | $\Theta_K((m+1)^{-1})$ |
| Separate, $K\le2$ | Zero with one query | Zero with none |

The rate statements use deterministic adaptive choice of at most $m$ queries before the requested budget, with a guarantee over the entire curve. In the unrestricted separate row the exact constants hold **also** for randomized adaptive choice with any fixed finite number of additional independent samples, in worst expected error. Even one requested budget, $B=1$, forces both constants. All selectors retain their original randomization rights.

* **Constructive upper bounds.** Use the two reversal totals in each equal bin. The joint threshold cuts at most one bin, whose mass and ratio variation are both small. A feasible separate rule can need fractional decisions throughout the magnitude range. A Lipschitz bound controls the variation in each bin. At $K=2$ a reversal probability above one half anywhere would already exceed the prescribed mass by the area under a cone. Sending $R$ is therefore optimal at every budget.
* **Sharp deterministic lower bounds.** Small polynomial perturbations invisible to the measurements can move a joint threshold. Tents on a plateau of conditional probability one half change which separate sign is optimal. Permitting arbitrarily rapid variation lets a nearly deterministic sign rule give the same transcript as a fair sign on the upper eighth. Price uncertainty alone would not lower-bound decision regret, so [the policy proof](policy.md) compares the same returned decision across the alternatives.
* **Why randomness does not cure the unrestricted case.** Rapidly varying binary digits are nearly invisible to fixed integrable averages. Exact observation could distinguish a tiny nonzero number from zero. A bounded continuous perturbation in countably many directions makes the full adaptive transcript distributions close in total variation. Mixing over fine digits hides the pattern from any fixed number of raw samples too. [Proof](randomized.md) · [Oracle check](../reviews/randomized-oracle/review.md) · [Deployment check using one additional hidden draw](../reviews/randomized-deploy/review.md)

## How much can ordinary moments miss?

The next statements change the source class. Keep each pair's common magnitude law public. Distinguish a pair chosen for a given order from a single pair matching all orders.

* On the same bounded interval, now varying the common marginal across pairs, the largest joint gap at matched total degree $s$ equals **$8q$ times a best uniform approximation error** and has order $1/s$, with $q=1/16$. This holds even including mixed products with the specified singular values. At most $4s+2$ magnitudes suffice for attainment. The separate gap has supremum $1/4$ for every finite order. [Proof and finite rational witnesses](diameter.md)
* In a different bounded example with $Y_2=1$ there is a separate gap of **$7/16$ at $B=1/2$** at every finite order. One can even keep one continuous magnitude marginal across the sequence of pairs. [Construction](separation.md#bounded-example-at-every-finite-order)
* With overload, a **single pair** agrees in ordinary joint moments of every order and in the joint law of the specified singular values. The cheaper source reverses when the weight must be stored before the private inputs arrive. For a fixed ternary grid at $B=13269/32768$, joint first optima are $61/128$ and $1053/2176$. Separate optima are $77/128$ and $1053/2176$. A tied matrix lift also matches mixed moments with the specified spectra. Here the sender observes unclipped values and the loss is against the original targets. [Derivation](separation.md#a-single-pair-at-every-order-with-overload)

The bounded all-orders distinction matters. If one fixed bounded pair agreed in every ordinary joint moment, polynomial approximation on the compact box would imply the same joint law. Forcing nearest lookup of each individual factor can also erase the bounded separation. [Boundary checks](../reviews/onebit-books/review.md)

## Relation to the review and to the PR

The [posted review, extension B](https://github.com/robbiemu/sufficient-work/pull/22#issuecomment-8076557428) proposed a several-column sign-count statistic. The [independent replay](../reviews/bit/review.md) checks that extension, including its boundary. For two columns of unit magnitude, reversing both together with probability $1/32$ gives joint price $(1/4-2B)_+$. Reversing the two exclusively with the same individual rates leaves the joint price at $1/4$. Both separate prices are $1/4$. The scalar developments here isolate a different issue, the information needed to learn how the sign depends on the stored magnitude.

These are mathematical examples with specified grids, coupling and bit rules. No claim is made that these source classes describe deployed weights or that the schemes accelerate inference. The [exact tiled calibration packet](../codec/README.md) stores data on a known finite instance and therefore poses a different problem. Conditional sign alignment is an additional instance invariant in this finite-rate model. Other rates, nearest lookup, unknown transforms and general vector or nested-lattice encoders remain subject to the [broader criterion](../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).

## Replay and review

Run from the repository root using Python 3.11 and the standard library. These are arithmetic and finite-control checks. The theorem for arbitrary measurable queries and the infinite product identity require their proofs.

```sh
set -eo pipefail
folder=artifacts/tc-followup/moments
for name in separation calibration policy diameter randomized
do
    python3.11 -B "$folder/$name.py" | diff -u "$folder/$name.txt" -
done
```

Internal reviews cover [bounded books](../reviews/onebit-books/review.md), [all moments](../reviews/every-order/review.md), [price](../reviews/calibration-price/review.md), [rates](../reviews/calibration-rates/review.md), [policy](../reviews/policy-regret/review.md), [mixed moments](../reviews/moment-diameter/review.md), [adaptive oracles](../reviews/randomized-oracle/review.md) and [deployment](../reviews/randomized-deploy/review.md). No independent outside-author assessment or maintainer decision is claimed.
