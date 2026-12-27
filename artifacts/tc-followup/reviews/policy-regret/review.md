# Internal review of policy regret

**Supported under the stated assumptions.** I checked [policy](../../moments/policy.md) and its [calibration premise](../../moments/calibration.md) at the revisions in [inputs.sha256](inputs.sha256). The ceiling bounds the true **expected** second loss for every admissible law. The budget comes after deterministic single-draw expectation queries. Selector coins are independent of the source. Books stay fixed for the draw.

## Book and information checks

The floors are $d_1=1/192$ and $d_2=1163/61440$. Sending $R$ costs at most $1/4$ in first excess. A missing first sign costs at least $3/8$. A constant second product needs at least $17/32$ in excess, above the $1/2$ sufficient to buy every profitable switch in either row. At large budgets a separate private bit alone still lacks $R$ and pays at least $3/4$ first excess. A shared sign with a zero second prediction or opposite orientations offers no extra first choices. For $b<1/2$ opposite orientations cost at least $4\ell^2(1-q)-b>1/4$ on the first task. Thus the two switching rows suffice even with optimization over installations.

Thresholding gain per cost gives the displayed dual, including ties and zero budget since positive ratios are bounded. Recovering each dual value at its own threshold spend proves the reverse sup norm inequality. Both binned rules match actual spend when replacing a threshold by cost-weighted fractions. Ratio oscillations give the stated $4L/(\ell^2 n^2)$ and $4(2K/\ell+L/\ell^2)/n$ bounds.

Fix a transcript and budget. Averaging over the fair sign and coins gives conditional losses $g_+(x),g_-(x)$. Integrating $(1-p)g_++pg_-$ proves affinity even for a joint policy reacting to $S$. The same holds for fixed queries. Perturbations preserve integrability by domination on the changed cells. Equal replies therefore preserve the entire adaptive path. Randomized queries, repeated data draws and law-dependent selector information would need separate analysis.

## Separate encoder

For arbitrary $p$, the proposed threshold $u=63/64$ spends $191/98304$ in second excess. Below that spend, $b/\ell<M$. At or above it, the coefficient of $4p$ in the first excess is $\min(Z,u)$, giving $M=127/512$. At $B=1$, compare half reversal on the top eighth with certain reversal on its middle half. Both have $C=M$. The second law can flip every reversal and reach zero excess, while the proposed rule still pays $M$. The first law has optimum $M$.

Against arbitrary queries the vertex proof needs at most $m+2$ fractional cells, including one equality for the policy's first loss. Each contributes at most $4q/n$ to the optimum. Feasibility at the new law is imposed by the task, so preserving a second policy loss is unnecessary. Taking the supremum gives the full $M$. For estimation one drops the policy equality. The upper envelope also checks out. Truncation and redistribution lose at most $4Lq\lambda\le Q_0\lambda$ with $Q_0=49/256$, and for $\lambda\ge1$ the bound $C\le1/4\le M+Q_0$ suffices. The lower envelope follows from the joint multiplier one and nonnegativity. Thus the sharp price error is $M/2$.

At $K=2$ the least mass supporting height $1/2$ is the endpoint triangle of area $1/16$. Any higher peak forces strictly more. For $K\le2$ sending $R$ is optimal. One total suffices for estimation, with zero queries already enough at $K=0$. For $K>2$ the plateau and ramp fit since $a+1/(2K)<1/4$. Tents meet continuously and stay in range. At least $n/2$ saturated coordinates give $4\int Z|v|\ge\ell a^2/(2n)$. Both endpoint optima drop by that amount or more. Their common policy has mean loss equal to its base loss. This proves the regret lower bound and half that bound for estimation. The constants depend on $K$.

## Joint encoder

Both polynomial perturbations have absolute value at most one before scaling, as checked at endpoints and derivative zeros. Their cell moments cancel through degrees three and two respectively. The quartic's $|t|$ integral is $-1/24$, giving $qL/(48n^2)$ in dual value. The cubic has left-half moments $1/8,0,-1/24$. With $n=m+1$, a nonzero query null vector exists. At a saturated cell the common excess budget $H'_{p_0}(1/u)$ makes the two dual slopes $\pm d$, with $d=q(3u^2-h^2)/(12n)\ge q/(6n)$.

The clamped reciprocal cutoff is 1-Lipschitz for nonnegative multipliers, so the slope bound is $A=8q/L$. Moving by $\pm d/A$ stays positive and gains at least $d^2/(2A)$ at each endpoint. Dual values at the original multiplier average to the base optimum. Feasibility on **both** endpoints and affinity therefore force base regret at least $qL/(576n^2)$. This uses the freedom to select a budget after fixing the queries.

## Reproduction and scope

From the repository root, all three outputs matched byte for byte with Python 3.11.15.

```sh
set -eo pipefail
src=artifacts/tc-followup/moments
rev=artifacts/tc-followup/reviews/policy-regret
shasum -a 256 -c "$rev/inputs.sha256"
python3.11 -B "$src/calibration.py" | cmp "$src/calibration.txt" -
python3.11 -B "$src/policy.py" | cmp "$src/policy.txt" -
python3.11 -B "$rev/check.py" | cmp "$rev/check.txt" -
(cd "$rev" && shasum -a 256 -c SHA256SUMS)
```

The supplied scripts check finite book frontiers, selected binning errors, thresholds and polynomial arithmetic. The pure-law zero in the calibration control follows analytically from deterministic signs. The policy script checks one varying cell at a time. [Independent quadrature](check.py) verifies the worked pair, signed tents and complete joint integrals including the other cells for one and three cells. The all-query conclusions rely on the proof.

For the [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) this isolates the value of reversal information under scalar one-bit factor reuse with exact calibration. General vector and nested-lattice books, clipping, transform costs and noisy calibration remain outside this result.
