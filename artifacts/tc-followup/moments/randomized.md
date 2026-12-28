# Even randomized calibration and raw samples can miss the shared sign

Keep the [bounded one-bit law](calibration.md#fixed-problem-and-scope), separate senders and arbitrary measurable reversal probabilities. Give the calibrator **both** $k$ independent full training draws and $m$ exact real expectations of any integrable single-draw features. It may now use an independent random seed to choose the features and adapt them freely to the draws and earlier replies. It does not see the new test draw. For any finite $k,m$ the minimax errors at the single second budget $B=1$ are exactly

| Task | Worst expected error |
|---|---:|
| Estimate the optimal first loss, measured by absolute error | $127/1024$ |
| Output a feasible separate policy, measured by first loss above optimum | $127/512$ |

Here the worst case is over a **fixed law chosen before the algorithm's seed or samples**, and expectation is over calibration randomness and samples. The constants are unchanged for the whole curve with expected supremum error, or the supremum of expected error, since the [price](calibration.md#why-unlimited-finite-calibration-can-fail) and [policy](policy.md#separate-with-arbitrary-reversal-probabilities) upper bounds use zero queries and hold simultaneously. The hard constraint is on the second mean loss at deployment. Policies use the declared books and coins, with feasibility for each returned policy almost surely. The lower bound on regret here needs only the first loss at $B=1$.

Use the usual measurable decision model, including jointly measurable query functions of history, seed and a fresh draw, and measurable rules for using the returned policy. Require query functions integrable on the possible laws at that history. For each fixed perturbation size $\epsilon$ the hard laws below have density between $\epsilon$ and two relative to the reference law $p_*$. Thus failure of absolute integrability under that reference is a measurable test, and the query can be replaced by zero at such histories without affecting either actual experiment. This gives a finite intercept and an integrable conditional sign difference also on histories used for comparison. The proof uses no restriction on real precision, continuity in the transcript or complexity of a query. A query of the *conditional probability itself*, a nonlinear oracle on the law or infinitely many observations are outside the claim.

## Idea

A single random linear measurement can distinguish a constant probability from a member of a countable collection of deterministic alternatives. Merely fixing the random seed in the earlier vertex proof would leave the worst law dependent on the seed. We instead add a small continuous perturbation to both experiments. Its coordinates keep the finite transcript distributions close even if the exact query answers are read at arbitrary precision. Signs can still be nearly deterministic in one experiment and nearly unpredictable in the other.

Write $x$ for the uniform coordinate, $Z=\ell+Lx$, $\ell=7/8$, $L=1/8$, $q=1/16$, and $I=[1-2q,1]$. All the probabilities below vanish outside $I$. Put $p_*=1/2$ on $I$. Let $r_n$ be the sign of the $n$th binary digit after rescaling $I$ to a unit interval, using values $-1,1$ and arbitrary choices on dyadic endpoints. Extend by zero. It has integral zero and
$$
             \int_I g r_n\longrightarrow0\quad\text{for every }g\in L^1(I).   \tag{5}
$$
Indeed approximate by a step function on a fixed dyadic partition, whose integral against every later digit is zero. Take a sequence $h_j$ of functions bounded by one, zero off $I$, with zero integral, including the centered indicator of every dyadic interval inside $I$. If $\int g h_j=0$ for all $j$, then $g$ is constant almost everywhere on $I$. This follows by uniqueness of the finite signed measure on all dyadic intervals.

For $0<\epsilon<1/4$ let $U_j$ be independent uniforms on $[-1,1]$ and define
$$
 \eta=\epsilon\sum_{j\ge1}2^{-j-1}U_j h_j,\qquad
      p_A=p_*+\eta,\qquad
      p_{D,n}=p_*+\eta+(1/2-\epsilon)r_n .
$$
We have $\|\eta\|_\infty\le\epsilon/2$. Every law has mass $q$. On $I$ both signs have positive probabilities bounded away from zero for any fixed $\epsilon$, even in the second experiment. These are **priors over laws for the proof**. First draw one law and then generate all data and answers using that law.

## Why exact adaptive replies cannot distinguish the experiments

First fix any seed and any values of the training draws as outside parameters, independently of $U$. We compare the conditional query experiments under the two *original* priors on $U$, with those parameters supplied. After this step we restore the actual training samples.

At a fixed history every query has reply
$$
        c+\sum_{j\ge1}a_j U_j+\beta_n,\quad
        a_j=\epsilon 2^{-j-1}\int_I g h_j,\qquad
        \beta_n=(1/2-\epsilon)\int_I g r_n,                              \tag{6}
$$
where $c$ is its expectation under $p_*$ and $g$ is the conditional difference for a minus versus a plus. In A the final term is zero. Coefficients are absolutely summable. At each fixed history $\beta_n\to0$. Moreover every linear dependence among the rows $a$ of queries along a history is the **same dependence** among their shifts $\beta_n$, for every $n$. The corresponding combination of functions $g$ is constant on $I$ by the separating property of $h_j$, and $r_n$ has mean zero.

**Claim.** With these outside parameters fixed, the total variation distance between the two distributions of the entire transcript tends to zero as $n\to\infty$.

Here are details to handle arbitrary adaptive choices. Pad the procedure to $m$ queries with zeros. Keep a reply as a new coordinate $y_i$ only if its coefficient row increases the rank of the previously kept rows. Otherwise the reply is a known affine combination of previous replies and constants, the same in both experiments by the shift observation. Use elimination in arrival order, pivoting on the first unused nonzero column of each residual row. Whether the next row is retained, and its pivot if so, depend only on the preceding replies. All tests are measurable, since the columns are countable. The full history and pivot list can thus be reconstructed from the retained replies by the same recursion in both experiments.

Partition into countably many cases by the positions of the retained rows and ordered pivot list $J=(j_1,\ldots,j_d)$. Fix one case. Integrate over all nonpivot uniforms $U_{\bar J}$ and the $d$ retained real replies $y$. Denote by $A_J(y)$ the square matrix of the retained rows on these pivot columns. On the domain where the case holds it is invertible. Under either experiment the pivot values are given by
$$
 U_J^{(n)}(y,U_{\bar J})
   = A_J(y)^{-1}\big(y-c(y)-A_{\bar J}(y)U_{\bar J}-\beta_n(y)\big).
$$
Use superscript $A$ for zero shift. Relative to product probability on the nonpivots and Lebesgue measure on $y$, the density on this case is
$$
       \frac{\mathbf1_{\text{case holds at }y}
                    \mathbf1_{\{U_J^{(n)}\in[-1,1]^d\}}}
                  {2^d|\det A_J(y)|}.                                      \tag{7}
$$
For rank zero use a single possible retained tuple and density one on its case.

To justify (7), insert the indicator of the case into the original integral. Conditional on all nonpivots, change variables one pivot at a time. At the first retained query change $U_{j_1}$ to $y_1$ holding the other coordinates fixed. Earlier dependent replies were fixed constants. At the next retained query hold $y_1$ fixed and substitute the first pivot expression. The new reply is affine in the remaining pivots with nonzero second pivot coefficient. Continue, restricting at each step to the case's prefix tests, which only involve the preceding $y$ values. Later tests can remain indicators in the integrand. Each one-dimensional substitution contributes the reciprocal absolute pivot coefficient. Their product is $1/|\det A_J(y)|$. This uses repeated integration of affine substitutions with earlier replies **fixed** and requires no derivative of a query with respect to the transcript.

For each fixed $y,U_{\bar J}$ in the case the pivot values converge to the zero-shift solution. Under the A density they lie in the open cube almost surely because all original uniforms are interior almost surely. Thus on A-almost every point the two densities agree eventually. Integrate their minimum, dominated by the A density, and sum over the countable cases. Overlap tends to one. Forgetting the nonpivots and reconstructing dependent replies gives the claim. Integration over a common random seed or other independent outside parameters preserves the conclusion by bounded convergence.

## Restoring the training samples

For a fixed $k$, temporarily generate the training samples independently of $U$, using $p_*$ or $p_*+(1/2-\epsilon)r_n$ respectively. Keep the actual query oracle unchanged. Within either experiment this changes the joint distribution of samples, seed and replies by total variation at most $k\epsilon/2$. Indeed with the same magnitudes and fair signs the reversal indicators can be coupled by identical uniform draws, each changing with probability at most $\epsilon/2$. All replies agree when the histories agree.

Relative to training samples from $p_*$, the modified second sample law has density bounded by $2^k$. Consequently the fixed-parameter claim and bounded convergence allow us to replace its conditional query experiment by A's with error tending to zero in total variation. For clarity, integrate the conditional variation bound against the reference samples and seed, then multiply by $2^k$. This step still holds if the queries were chosen using the data.

Finally choose $n$ uniformly from $1,\ldots,N$ in the second experiment. The modified second sample mixture converges in total variation to the reference samples. To see this, at the reference samples its density is the average over $n$ of
$$
            \prod_{i:x_i\in I}\big(1+(1-2\epsilon)\sigma_i r_n(x_i)\big),
$$
where $\sigma_i=1$ on a reversal and $-1$ otherwise. Conditional on which samples lie in $I$ and on their signs, these products have mean one and are independent over $n$ under the reference law, since the rescaled magnitudes in $I$ are independent uniforms. Their second moments are bounded by $4^k$. The average therefore converges in $L^1$ to one by the variance bound. A common conditional query kernel cannot increase total variation.

It follows that the actual joint distributions of the calibration data, seed and transcript in A and the second mixture have total variation at most $k\epsilon+o_N(1)$ at fixed $\epsilon$. The statement covers any bounded number of samples interleaved with queries by supplying the samples in advance.

## From indistinguishability to the sharp constants

At $B=1$ the optimal separate first excess is $4\mathbb E[Z\min(p,1-p)]$ by the [allocation theorem](calibration.md#exact-curve-when-the-law-is-known). It is at least $M-2\epsilon$ in A and at most $6\epsilon$ in the other experiment, where $M=127/512$. An estimate has sum of expected absolute errors across the two priors at least
$$
          (M-8\epsilon)\big(1-k\epsilon-o_N(1)\big)
$$
for sufficiently small $\epsilon$, by integrating on the common part of the two transcript distributions. At least one fixed law has risk arbitrarily close to half this lower bound or greater. Let $N\to\infty$ then $\epsilon\downarrow0$.

For **regret**, a policy chosen using the transcript might attempt to predict the high-frequency signs directly from $|X|$ at deployment. Denote the full calibration record by $Y$ and the returned policy at this budget by $\pi_Y$. For every fixed policy its first loss at $p_*$ is at least $d_1+M$ even without the second constraint, since all beneficial switches fit and the allocation proof covers the unrestricted first optimum. Its loss on $p_{D,n}$ differs from its loss at $p_*$ by at most
$$
      2\epsilon+\left|\int_I g_{\pi_Y} r_n\right|,
$$
where $g_\pi$ is the difference between conditional first squared losses under the two reversal signs, bounded by four. This uses bounded targets and outputs and only the single deployed draw. For fixed $Y$ this last integral tends to zero by (5). To average it **with the correct dependence on $n$**, use the earlier conditional comparison for each $n$ before averaging. Under the modified second samples the joint law after replacing the query kernel is dominated by $2^k$ times A's modified law. Thus the expected absolute integral tends to zero there by dominated convergence. Restoring the second query kernel changes it by $o_n(1)$ since the integral is bounded. Restoring the second samples costs at most $2k\epsilon$ in expectation. Hence on the second prior alone the expected regret is at least $M-8\epsilon-2k\epsilon-o_n(1)$. Send $n\to\infty$ then $\epsilon\downarrow0$. This proves the sharp policy lower bound.

## Limits

This fixed-rate example separates statistical access from the knowledge of a conditional source model. No fixed finite calibration budget guarantees smaller worst errors over *all* measurable $p$. For a particular fixed regular law increased data can help. An externally certified bound on conditional variation changes the class, as in [the Lipschitz result](policy.md#separate-with-regular-reversal-probabilities). There is no empirical assertion about the frequency of rapidly oscillating sign patterns on trained weights.

[Finite controls](randomized.py) · [Transcript](randomized.txt)
