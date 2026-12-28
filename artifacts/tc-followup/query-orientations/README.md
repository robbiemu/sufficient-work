# Can a shared signal explain the hidden query scores?

**It helps too little on the observed panels to support the higher proposed precision.** With the 90% suffix and candidate lengths, a conditional model at precision 1,024 would approve 31 of 104 first-query update directions without any new full probes. All 31 met the target. Yet on the same bank a necessary moment check gives an upper tail probability of .02150 even after allowing a shared signal of unknown strength. The model at 64 survives that check and approves 18. The elementary deterministic comparison approves 17. None of these tests released a readout-only prediction on this bank.

[Study plan](../plans/query-orientations.md) · [Conditional theorem and sharp example](../probes/structure/README.md) · [Reader](check.py) · [Decisions](prices.csv) · [Counts](counts.txt)

This is an exploratory, retrospective test on all enrolled untied Pythia panels. No model was rerun. The earlier outcomes were known. It complements the [four-query study](../probes/orientation-test.md), which starts with the selected sets already supplied.

## Conditional model and decision

Pay for a full query $q$, projected candidates $v_i=Pg_i$ and all **full lengths** $n_i$. Use readout alone, or the complete suffix chosen from query energy, or readout plus all [key lines](../papers/selection.md#5-a-mechanism-and-a-limit-on-its-interpretation). Use 64 candidates with positive norms and projected lengths. Let $S$ be the first 16 in decreasing projected cosine $k_i$ with the projected query. The true scores can be written
$$
 b_i+s_iU_i,\quad b_i=\frac{\langle v_i,Pq\rangle}{n_i\|q\|},\qquad
 s_i=\frac{r_i\|(I-P)q\|}{n_i\|q\|},\qquad r_i^2=n_i^2-\|v_i\|^2,
$$
where $U_i$ is the cosine between the two hidden components. These lengths are positive on the panels. Do not disclose $U_i$ to the decision. A hypothesis is that some common latent $0\le t\le1$ makes
$$
          \mathbb E U_i=t k_i,\qquad \operatorname{Var} U_i\le (1-t^2)/d
$$
conditional on the observed information and latent effects. The magnitude of the visible cosine is allowed to predict the signed hidden cosine. The control fixes $t=0$. Neither requires independence. The assumption is about a distribution of hidden gradients given these observations. The meaning of $d$ is a precision, with no inference from parameter count.

For each pair in proposed order, put $\beta=b_i-b_j$, $\gamma=s_i k_i-s_j k_j$ and $a=s_i+s_j$. If $\beta>a$, the pair cannot reverse. Otherwise the deterministic comparison allows one reversal. The conditional rule bounds its probability by one unless $\beta,\beta+\gamma>0$, in which case it uses
$$
              p_{ij}=\frac{a^2}{a^2+d(\beta^2-\min(\gamma,0)^2)}.
$$
For the centered control take $\gamma=0$. This follows from the one-sided variance bound on the score difference, maximizing over $t$. Exact ties can conservatively count as reversals.

Sum the reversal bounds and divide by 505 for Kendall below one half. For fewer than 12 hits, sum only over the proposed cut and divide by 25. Five exchanges imply 25 crossings. For direction write $L=\|P d_S\|>0$ for the centered sum using coefficients $\mathbf1_S-1/4$. Weight each cross-cut probability by
$$
               \min\!\left(1,\frac{\|v_i-v_j\|^2+(r_i+r_j)^2}{.36 L^2}\right).
$$
With $h$ exchanges the difference of centered sums is the sum of the $h^2$ differences of exchanged rows divided by $h$. Its squared length is bounded by their sum of squared lengths. A failed or undefined angle at cosine .8 requires squared change at least $.36 L^2$ by distance to the boundary cone. Thus a failure forces at least one unit of weight on realized crossings, including when a weight is capped. This argument avoids conditioning on the unobserved winners.

For each endpoint separately release when its bound is strictly below .05. The deterministic rule releases when the corresponding bound from possible crossings is strictly below one. It can approve more rankings because 504 possible inversions are safe even without a tail inequality. These results keep both rules separate. They are sufficient tests. The score and target decisions on retained numerical Grams use exact integer comparisons. The probability and model screens use numerical evaluations. Real deployment at a numerical boundary needs outward bounds or abstention.

## Test the assumption using the purchased audit data

Now reveal the full query dots for verification. For each panel use averages $A=\overline{U^2}$, $B=\overline{Uk}$, $C=\overline{k^2}$ over candidates. The smallest normalized mean squared residual is
$$
 Z=\inf_{0\le t<1}\frac{A-2Bt+Ct^2}{1-t^2}
  =\begin{cases}A & B\le0,\\
 (A-C+\sqrt{(A+C)^2-4B^2})/2 & B>0.
 \end{cases}
$$
The derivative has the sign of $(A+C)t-B(1+t^2)$. The limit gives zero for $U=k$. If the true $t$ equals one then $U=k$ almost surely. Otherwise evaluating at the true $t$ gives $\mathbb E Z\le1/d$ by the variance hypothesis. The unknown strength is allowed to change per panel. The centered control instead uses $A$. For any fixed group of panels, even with arbitrary dependence, $\Pr(\overline Z\ge z)\le1/(dz)$ by Markov. Each value below is a **single** exploratory check. No adjustment for the many related experiments or independence claim is made.

| First query | N | Mean $A$ | Mean $Z$ | Upper tail at 64 | Upper tail at 1,024 |
|---|---:|---:|---:|---:|---:|
| Readout | 104 | .032328 | .027611 | .56589 | .03537 |
| 90% suffix | 104 | .053846 | .045425 | .34398 | .02150 |
| Key lines | 32 | .068013 | .058648 | .26642 | .01666 |

The profiled residual remains far larger than $1/1024$. A correct release on this sample cannot validate its assumed population law. Failure to reject at 64 likewise gives no calibration guarantee.

## Releases and cost

Entries are counts for **Kendall / at least 12 hits / centered direction**. Every released target was actually good. An empty release set has undefined conditional error. The signal and centered rules had the same first-query counts. The mean-query suffix at 1,024 instead gives 41 hit approvals with signal against 44 without.

| First query | Good | Deterministic | Signal at 64 | Signal at 1,024 |
|---|---:|---:|---:|---:|
| Readout | 4 / 10 / 8 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 |
| Suffix | 104 / 103 / 100 | 25 / 22 / 17 | 3 / 19 / 18 | 20 / 43 / 31 |
| Key lines | 32 / 32 / 29 | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 4 / 1 |

For example, `hellaswag5-letter` kept 14 winners with centered cosine .984819. Only the two high-precision models approved the direction. On `70-math` the 14 hits had centered cosine .765907. All these rules withheld that direction. The [ranking pilot](../reports/measurements.md) was a separate experiment.

For the 104 first suffix queries, pay 744 validation blocks, all readouts, 20,608 candidate blocks, a length lookup for each of the 6,656 rows and $O(64^2)$ pairs per panel. Projected differences and $L$ also need vector operations. Refusal completes all rows. For the 31 direction releases, 73 refusals require 4,672 full rows. Resuming partial work gives 40,512 candidate visits against 47,616 direct. Restarting gives 56,320. Key lines require a full reverse sweep regardless. A new length bank costs at least a complete gradient pass in the acquisition used here. Charging that pass on first use consumes all direct savings. No faster norm method is assumed. Obtaining the hidden dots to test the model requires full information too. Audit, loading and timing are separate. These checks use no time advantage claim.

## Replay

Run at the repository root with Python 3.11. The three symbols in the decision columns of [prices.csv](prices.csv) denote the three targets in order. A plus means a correct release, an exclamation mark a wrong release and a dash a refusal. The [summary](report.py) lists releases, wrong decisions, full rows, resumed and restarted block counts for each target.

~~~sh
set -eo pipefail
d=artifacts/tc-followup/query-orientations
python3.11 -B "$d/check.py" | cmp - "$d/prices.csv"
python3.11 -B "$d/report.py" | cmp - "$d/counts.txt"
shasum -a 256 -c "$d/inputs.sha256"
(cd "$d" && shasum -a 256 -c SHA256SUMS)
~~~
