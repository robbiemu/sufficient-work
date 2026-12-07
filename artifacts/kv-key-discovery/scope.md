# What ordinary mass coverage requires from exact retention

Take a causal cache with \(n\) visible rows, and write \(p_{hi}\) for their exact softmax probabilities for head \(h\). Suppose the approximation retains one common set of exact keys and discards the others. Each discard set \(O\) meeting a simultaneous mass limit \(\eta\) satisfies
\[
  \sum_{i\in O} p_{hi}\le\eta \quad\text{for every }h.
\]
An exact window is always retained. The remaining rows can be organized into disjoint physical units of a common width \(B\), and each unit is retained or omitted as a whole.

## A lower bound even with exact score knowledge

For any nonnegative \(\lambda_h\) summing to one, give a unit \(C\) cost \(a_C=\sum_h\lambda_h\sum_{i\in C}p_{hi}\). A feasible omission of \(k\) units costs at most \(\eta\) in this mixture. Any \(k\) omitted units cost at least the sum of the \(k\) smallest \(a_C\). Use any computable lower bound on each cost to relax the constraint, sort the lower bounds, and stop when their prefix sum first exceeds \(\eta\). The maximum feasible count over the real costs is bounded above by the relaxed count. Taking the minimum omission count ceiling over mixtures lower-bounds the exact retained rows. To bound the minimum retained count from above, construct a feasible omission by testing the original head constraints with upper probabilities.

For instance, take heads \((.45,.45,.05,.05)\) and \((.05,.05,.45,.45)\) with \(\eta=.10\). Each head alone can discard two rows. The equal mixture assigns .25 to every row, so a common discard set must be empty. The six-head replay tries all uniform mixtures on subsets of size one, two, four and six. Directed score, exponential, normalization and sum bounds keep its lower and upper conclusions on the correct sides. Its greedy upper score is a feasible comparison, not an optimality claim.

A context-independent upper bound \(\Delta\) on one head's score span gives \(\max_i p_{hi}\le e^\Delta/n\). Any feasible exact retention therefore contains at least \((1-\eta)n e^{-\Delta}\) rows. This proves a worst-case obstruction to sublinear explicit row retention for fixed \(\Delta\). The statement does not bound bit complexity for arbitrary lossless encodings or methods that use summary contributions in place of explicit retained rows. It also does not prohibit a sublinear randomized sample that represents the ordinary attention mass through reweighting.

## Translating ordinary mass to weighted value RMS

For one head, let \(p_i\) be the full probabilities, \(r\) the omitted probability, \(M^2=\sum_i p_i\|v_i\|^2\), and \(c\) the exact retained-and-renormalized output. Then
\[
  c-y = \sum_{i\notin O}p_i\,\frac{r}{1-r}\,v_i-\sum_{i\in O}p_i v_i,
  \qquad
  \frac{\|c-y\|}{M} \le \sqrt{\frac{r}{1-r}} .
\]
This is the vector Cauchy–Schwarz bound with coefficients \(r/(1-r)\) and \(-1\). It is sharp with aligned values proportional to the coefficients. A guarantee of 5% of weighted RMS from mass alone therefore requires \(r\le1/401\), roughly 0.2494%. K3's stated 2.5% ordinary mass cap gives 5% in units of the largest value norm by triangle inequality. These scales can differ: with 40 identical weights, 39 kept zero values and one omitted unit value, the omission fraction is 2.5% and the output error is 15.81% of weighted RMS.

On actual input values we can often do better. Let \(s^2=\sum_{i\notin O}p_i\|v_i\|^2/(1-r)\) be the retained conditional second moment. With an outward bound \(V^+\) on every visible value norm and a valid mass upper \(\eta\ge r\), we have
\[
  \frac{\|c-y\|}{M}\le
  \frac{\eta}{\sqrt{1-\eta}}\frac{V^++\|c\|}{s}.
\]
The numerator is bounded by \(r(V^++\|c\|)\), and \(M\ge\sqrt{1-r}\,s\). Use outward enclosures for \(s\) and \(c\) and add any retained-output rounding error in units of a lower bound on \(M\). A zero retained second moment may require exact completion. The bound uses a single append-maintained norm maximum and the retained values that the estimate already reads.
