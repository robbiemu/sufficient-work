# A shared W4A4 mask learned from four-coordinate constraints

This [H2 test](../../records/4a6fa615-aab3-48ae-97f3-97ba5c9ebda7.md) asks when one mask can improve the actual layer output, building on the [peak counterexample](layer.md). A scalar layer with a prescribed family of operands has an exact answer in terms of parity constraints. The held-out comparison below tests a learnable subclass. The labels have a common hidden rule by construction. This is a synthetic result with a known structural prior.

## When output error is a parity constraint

Take one group, width $d=2^k\ge4$, normalized Walsh, and on **each** rotated operand independently use step $9/70$ times its largest absolute value, round to nearest with ties to even, clip to $[-7,7]$ and multiply back. The theoretical calculations use real arithmetic. Let $w=e_0$ and take three indices $0<a<b<c<d$ with $c=a\mathbin{\mathrm{XOR}}b$. The support is $(0,a,b,c)$. On it take activation
$$
 (81,673,-27,673\tau),\qquad \tau\in\{\pm1\},
$$
zero elsewhere. The reference output is $81$. For a shared mask $s$ put $p=s_0s_as_bs_c$. The activation and weight use the same mask.

The characters at $a,b$ take all four sign combinations equally often. Their product is the character at $c$. After removing a common $s_0$ and permuting the output coordinates to absorb the signs at $a,b$, the raw transformed weight is constant one. Up to order the raw activation and codes are as follows.

| Condition | Raw values, each repeated $d/4$ times | Integer codes | Quantized dot product |
| --- | --- | --- | ---: |
| $p=\tau$ | $1400,-1292,108,108$ | $7,-7,1,1$ | $81$ |
| $p=-\tau$ | $54,54,1454,-1238$ | $0,0,7,-7$ | $0$ |

For example the first row has activation step $180$ in raw units and weight magnitude $0.9$ after quantization. Applying the normalization to both operands gives $180(0.9)(7-7+1+1)/4=81$.

Allow arbitrary perturbations of $\ell_1$ norm at most $1/4$ per activation and $1/512$ to the common weight. Raw coordinates move by at most those amounts. For activation magnitudes $a'$ at peak $P$, both endpoints obtained by dividing $\max(0,a'-1/4)$ by $(P+1/4)9/70$ and $a'+1/4$ by $(P-1/4)9/70$ give the same clipped codes as before. Even the smallest perturbed weight magnitude gives code seven since $(1-1/512)/(1+1/512)>6.5\cdot9/70$. Thus the codes, including the relative signs, persist. The reference changes by at most
$$
 1/4+(673+1/4)/512 < 1.566 .
$$
With $p=\tau$ the prediction changes by at most $81((1+1/5600)(1+1/512)-1)<0.174$. Squared relative error is below $0.0005$. With $p=-\tau$ the prediction stays zero and squared relative error is one. This is a pointwise separation for all masks and all these perturbations.

## Learning all the constraints

Suppose a hidden sign vector $h$ satisfies $\tau=h_0h_a h_b h_c$ on every triple. Calibrate on one triple per non-power-of-two $c$ from 3 through $d-1$, taking $a$ to be its least set bit and $b=c-a$. The active positions and $\tau$ are readable from the numerical rows by thresholding magnitudes above one and reading the sign at $c$. Fix $s_0$ and $s_{2^j}$ positive, then set $s_c=s_as_b\tau$ in increasing order. This uses $d-k-1$ equations. A dense calibration bank requires reading its entries too.

For a proof put $r_j=s_j h_j$ and $u_j=r_0r_j$. Then $u_0=1$, and $u_c=u_a u_b$ on every calibration triple. By induction $u_c$ is the product of the unit values for its set bits. It follows that $u_{a\mathbin{\mathrm{XOR}}b}=u_a u_b$ for **every** pair. Thus the learned mask satisfies every held-out triple, with no access to its label. These calibration equations are independent because each introduces a new variable. They are also necessary in number for exact prediction on the whole class. Over the binary field, all sign vectors giving the same full triple labels differ by a global sign and a character, a space of dimension $k+1$. For a worst-case guarantee, even allowing the learner to choose the supports, take zero perturbations and no side information about $h$. Each observed triple then contributes only one bit about that quotient.

At $d=8$, calibration uses $123,145,246,167$, writing triples without commas. Their first three equations imply the label on $356$ by multiplication. Conversely if the four labels on $123,145,246,356$ have product $-1$, the product of the mask parities is still $+1$. Every mask incurs at least one severe error on four **distinct** supports. Any three equations are independent since each proper nonempty subcollection leaves some index with odd multiplicity. Thus the minimum fraction of severe errors is exactly $1/4$. More generally for prescribed labels, minimizing the severe count on this family is exactly minimizing the number of violated binary parity equations. The clean learning rule requires consistency.

## Frozen CPU comparison

The [plan](bank-plan.md) was written before the timed fit. [The receipt](fit.json) records all calibration candidates, scores, selected masks, phase times, six warmups, 54 measured trials, seeds, source hashes and environment. The trial used width and group size 128, a single output, the existing [FP32 quantizer](../../scripts/replay_hadamard_practical.py), and double-precision reference and reconstructed dot products. We used an arm64 CPU, Python 3.12.16, NumPy 2.5.4 and single-threaded numerical libraries. Times include bank preparation, reference, construction, all calibration scoring, selection and a fresh winner score. Startup, data generation and held-out scoring are excluded for every arm. The deterministic selector sees the numerical calibration bank and knows the structural rule. Search takes the lowest calibration SSE among plain and a prefix of random masks for each of nine seeds.

After freezing on 120 calibration rows, the replay constructed the 2,547 remaining triples with an independent perturbation stream. The supports as triples are disjoint. Coordinates, the weight and the latent rule are shared. Each row is one scalar prediction. The aggregate is total squared error divided by total reference energy. The p99 is nearest rank for individual squared relative errors. Severe means strictly above 3%. Ranges show the extremes across all seeds at each budget.

| Selector | Median calibration ms | Aggregate | p99 | Severe rows |
| --- | ---: | ---: | ---: | ---: |
| Plain | 0.449 | 0.50648 | 1 | 1,290 |
| Parity fit | 0.551 | $1.035\cdot10^{-7}$ | $1.979\cdot10^{-7}$ | 0 |
| Plain + 1 draw | 0.676 | 0.48921–0.51080 | 1 | 1,246–1,301 |
| Plain + 2 draws | 0.895 | 0.49431–0.51669 | 1 | 1,259–1,316 |
| Plain + 3 draws | 1.118 | 0.48607–0.51669 | 1 | 1,238–1,316 |
| Plain + 4 draws | 1.335 | 0.48607–0.51669 | 1 | 1,238–1,316 |

The fit lies between the zero- and one-draw medians. Its total SSE was $1.72922$ on reference energy $16\,710\,259.957$. Its maximum individual error was $2.017\cdot10^{-7}$ or less. It passed all three prespecified thresholds and beat all 36 measured search winners. Timing order here describes this machine and these implementations. A calibration budget of four draws is a small search, and some of the winners recur across budgets. Replay validates the recorded decisions and time accounting. A repeat run has its own timings.

Run `python3 -B artifacts/h-geometry/bank.py --check` from the root with NumPy, adding `--json` for all outcomes. A separate `--fit PATH` writes a new receipt at a nonexistent path. Replay it with `--check PATH`. The [frozen test](bank-plan.md) gives the seeds and split. This supplies a positive comparison within a specified synthetic class and an incompatible bank outside it. It provides no measurement on natural language data, new model inference or a guarantee on arbitrary layers.
