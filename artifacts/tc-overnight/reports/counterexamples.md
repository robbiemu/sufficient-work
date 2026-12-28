# What has the counterexample ruled out?

**Two classes of universal guarantees fail.** One concerns existence of a minimizing code with finitely many indices and arbitrarily large reconstruction entries. The other concerns determining the exact error from a fixed list of moments, even on a tiny bounded grid. Both conclusions allow evaluating the best possible encoding strategy in the stated class. Neither is a contradiction of [Sao et al., Open Problem 4](https://arxiv.org/html/2609.05641v1#S10), which asks for a characterization.

## A checked one-bit example with actual minima

Draw a fair sign $R$ independently of a magnitude $Z$ and sign $S$. Use one weight $X=RZ$, two inputs $S$ and $1$, and the same decoded weight on both. The second product wants the weight itself. The first wants its sign reversed only when $S=-1$. The one transmitted bit may be allocated to any factor. Every entry of the three fixed reconstruction books is in $\{-1,0,1\}$.

| Magnitude $Z$ | Probability | Chance of a reversal, law A | Chance of a reversal, law B |
|---|---:|---:|---:|
| $3/4$ | $15/56$ | $3/64$ | $1/64$ |
| $7/8$ | $28/56$ | $1/64$ | $3/64$ |
| $1$ | $13/56$ | $3/64$ | $1/64$ |

The two laws agree on all individual input and target distributions, the joint list of their singular values, and even the joint moments of the **input and target entries** through degree three. The moment claim does not include mixed moments with the singular values as extra variables. The distinguishing event is how much *magnitude* falls on draws with a sign reversal. The right quantity is $C=4\,\mathbb E[Z\,\mathbf1_{S=-1}]$. At the smallest feasible second budget $d_0=11/448$ the two first optima are **$477/3584$ and $479/3584$**.

To check this by hand, send the sign of $X$, and set both private words to one. Both products incur the ordinary rounding loss $d_0=\mathbb E(1-Z)^2$. The first additionally pays $4Z$ on a reversal. On such a draw switching the transmitted sign moves that same charge to the other product. A joint randomized sender can spend any fraction of the charge. If the shared sender sees only $X$, the reversal is too rare to justify changing its nearest sign. All other bit allocations and ternary books obey the [matching lower bounds](../shared/theory/one-bit-moments.md#rate-grid-and-answer).

For every law with $3/4\le Z\le1$, independent fair $R$ and reversal probability at most $3/64$ conditional on each magnitude, the complete result is

| Second budget | Best first loss, joint randomized | Best first loss, separate senders |
|---|---:|---:|
| $B<d_0$ | Infeasible | Infeasible |
| $B\ge d_0$ | $d_0+\max(0,C-(B-d_0))$ | $d_0+C$ |

One scan of the finite table can check the conditional sign assumptions and compute both statistics. A finite moment order chosen in advance **cannot** give this answer uniformly. For every order the [interpolation construction](../shared/theory/one-bit-moments.md#two-sources-invisible-to-all-moments-through-a-chosen-order) supplies another pair of sources with that many moments matched. The grid, rate and scalar dimensions stay fixed. The number of atoms increases. The joint curves agree again after both have spent the whole charge. There is no rate-independent lower bound on the size of the separation claimed here.

[Author checks](../shared/theory/check_one_bit_moments.txt) · [Independent hull and boundary check](../reviews/one-moment/review.md). For example, with constant $Z=3/4$ and reversal probability $1/4$, outside the stated condition, the separate first prediction zero costs $9/16$ versus $13/16$ for sending the sign and using it on both products. A priori the restriction has work to do.

## No method can always return an optimizer in the real-book model

Consider arbitrary finite real matrices in three public books, fixed before a draw. A joint sender sees everything and can randomize. The decoder uses one shared word $U$ twice, returning $UV$ and $UW$. Count all Cartesian triples of indices, including unused triples. This limits the number of entries available to choose from, without limiting the magnitude or precision of an entry.

**Choose any finite nonempty list of budgets strictly between 0 and 1/2.** There is a finite source in dimensions $9\times5$, $5\times7$, $5\times1$ where exactly those nonnegative budgets lack a first-error minimizer. Every such budget is feasible. Every other nonnegative budget has a minimizing code. The converse allows arbitrary reassignment of every draw and reallocation of all bits. Deterministic separate encoders suffice on the constructive side.

For one prescribed point, $9/50$, the [first construction](../shared/theory/forced-budgets.md) uses 19 atoms and six bits. The entire lower envelope through $B=1/2$ is $(4-2B)/20$. At $9/50$ the sharp first lower bound is $91/500$. An ordinary finite code has first error $73/400$ if the repair parameter is $1/10$. Sending that parameter to zero takes the first loss down to the bound while keeping the second loss exactly fixed.

The obstruction is a zero that must serve two incompatible purposes. Three independent high-amplitude columns force the message fields by rank. On the main row the best projection needs five independent directions in total. It maps one of the first private columns to zero, forcing the column itself to be zero. A different draw needs the same column to give a unit vector. One can use an arbitrarily small nonzero column with an arbitrarily large multiplier on the second row. No finite decoder can do that with an actual zero. This happens for both possible optimal orientations of the main plane. An envelope calculation alone misses the contradiction.

[Exact product checks](../shared/theory/check_forced_budgets.txt) · [Allocation and encoding audit](../reviews/forced-assignment/review.md) · [Price, equality and tail audit](../reviews/forced-price/review.md). Mixing entire decoder books at shared random endpoints could fill the missing points. The theorem fixes the decoder books across draws. A different [four-positive-draw construction](bit-budgets.md) gives a missing interval with only three bits.

## Can these effects occur together?

Yes. In [the balanced matrix construction](../shared/theory/moment-budgets.md), fix a list and a finite moment order. There is one law for every subset of the list. All laws have identical separate input marginals, the stated joint singular spectra, all joint moments through that order, and the same unbounded-book infimum curve and linear-price values. Exactly the chosen subset of budgets lacks minimizers. The trick is to exchange two sets of positions whose addresses average all the relevant powers equally. Changing the dependencies changes which private columns must be used twice.

A single sufficiently fine **bounded** uniform grid turns the existence differences into strict differences of attained errors at the selected budgets. Compactness gives a positive gap at each formerly missing point. At an attainable point first leave a little second-budget slack, then round the realizing code. An exhaustive grid search is specified for algebraic inputs. There is no practical bit-width or runtime guarantee. This grid is an allowed alphabet for the reconstruction entries. Encoding need not round each input entry to its nearest scalar. [Exact address checks](../shared/theory/check_moment_budgets.txt) · [Independent audit](../reviews/moment/review.md).

The earlier [fixed-routing version](../shared/theory/missing-budgets.md) is useful for a different reason. There the physical source can stay identical while the prescribed sender changes. Capping every decoder entry by $A$ costs order $A^{-4}$ at each missing point and affects neighborhoods of width of order $A^{-2}$. Releasing the routing constraint can repair **that** example. The larger rank-forcing construction removes this particular escape.

## What survives

All finite menus in the [trained W4A8 workload](shared.md) still have optima at every feasible budget. Their deterministic menu, activation words, clipping and deployment cost differ from these examples. The counterexamples are mathematical stress tests. They establish neither that the pathologies are common on trained checkpoints nor that one can estimate the necessary statistics cheaply in general. The open problem is to identify sufficient information under each rate, clipping, transformation and reuse model.
