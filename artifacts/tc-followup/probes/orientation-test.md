# A model check using residual coherence

[The conditional model](orientation.md) predicts small off-diagonal inner products among residual directions. The relevant variance dimension can be much smaller than parameter count. As an additional diagnostic take the mean square of those correlations
$$
     A=\binom{n}{2}^{-1}\sum_{i<j}\langle u_i,u_j\rangle^2 .
$$
Do **not** count these pairs as independent. For $1/d<a<1$ the model implies
$$
 \Pr(A\ge a)\le\exp\{-\lfloor n/2\rfloor\,{\rm KL}(a\,\Vert\,1/d)\},
 \qquad
 {\rm KL}(a\,\Vert\,b)=a\log(a/b)+(1-a)\log[(1-a)/(1-b)].
$$
Choose a uniform matching of $l=\lfloor n/2\rfloor$ disjoint pairs independently of the vectors. The conditional expectation of the matched average given the vectors is $A$. By convexity, the moment generating function of $lA$ at $t>0$ is at most that of the matched sum. Conditional on a matching its summands are independent, in $[0,1]$, with means at most $1/d$. Thus the latter generating function is at most $(1+(e^t-1)/d)^l$ by the chord inequality on the unit interval. Markov and $e^t=a(d-1)/(1-a)$ give the result. Take a limit at $a=1$. A **fixed** average across panels of equal size has the same tail bound, without cross-panel independence, by applying convexity once more to the average of the exponentials. No extra sample factor is gained from such averaging. A single highly aligned pair does not necessarily drive this statistic.

Also report the mean signed alignment $B$. Distinct pairs have zero covariance as in (13). Its variance is at most $1/(d\binom{n}{2})$, so Cantelli bounds either preselected tail at distance $h>0$ by $1/(1+d\binom{n}{2}h^2)$. Cauchy–Schwarz gives the same variance bound for a fixed average across the panels. A two-sided comparison uses $1/(d\binom{n}{2}h^2)$ capped at one.

Use all 64 residuals after projecting on all four full queries. Check nonzero lengths, numerical conditioning and positive definiteness. For each of the two Pythia transfer banks, compute the centered direction diagnostics on the readout, attention and final-third proposals, for both query choices. For the 26 Qwen subjects use the 2,040 distinct archived choices. Keep the predeclared dimensions 64 and 1,024 and the 5% risk cutoff separately. The tail functions are additional exploratory model checks selected after seeing the earlier results and the first two Qwen subjects. Condition on the declared observations and interpret tails for the **specified model**. This is no test that individual releases have a particular posterior risk or that training tasks are sampled independently. Calculations from the stored Grams are numerical for this diagnostic.
