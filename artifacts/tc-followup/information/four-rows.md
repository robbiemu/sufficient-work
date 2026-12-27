# When do a few more gradient rows buy any guaranteed advantage?

**Four rows are necessary and sufficient** under the following observable condition and angular target. The improvement can be tiny. On a replay with full fallback this rule cost **94 more rows in expectation** than an immediate 5% approval coin offered on the same eligible requests. Treat the theorem as locating where information first becomes useful for a guarantee. We would use [deterministic certificates](common.md) for the recorded workload.

## The game

Use Euclidean gradients $g_i$. The proposed readout and full sets are already scored and fixed. With $c,d$ their centered indicator vectors define
$$
 x=\sum c_i g_i,\quad y=\sum d_i g_i,\quad
 X=\|x\|^2,\quad Y=\|y\|^2,\quad Z=x^\top y.
$$
The known fields include projections $p,q$ of $x,y$ on one common visible space, upper bounds $r_i\ge\|g_i\|$, and the **actual switched rows** with $c_i\ne d_i$. Thus $D=\|x-y\|^2$ is known. Let
$$
 C=\sum |c_i|r_i,\qquad F=\sum |d_i|r_i,\qquad R_0=\|p+q\|^2.
$$
Check these conditions before sampling common rows, with $\rho=4/5$ and $\nu=1/50$.
$$
 C,F>0,\qquad \|p\|\ge\nu C,\qquad \|q\|\ge\nu F,\qquad
 R_0-D\ge -4\rho\|p\|\|q\|.                                     \tag{8}
$$
The first two length bounds hold when the projected signal in each centered update is at least 2% of its total possible row length. The last check is particularly natural when the switched sum is small compared with the shared signal. If $R_0\ge D$, it holds automatically.

Require approval probability at most $\alpha=1/20$ separately on every completion with cosine below $0.8$. Seek a guaranteed probability **strictly greater than $\alpha$** on every completion with cosine at least $0.807$. No minimum coverage in between. Probabilities are over independent private coins. Prior payments for scoring and all switches stay in the account. Only individual row probes may reveal the remaining information. This result asks where any *uniform* gain begins. It does not promise near-certain approval or a useful cost saving.

## Four suffice

By (8), $4Z=\|x+y\|^2-D\ge -4\rho\|p\|\|q\|$, so $\cos(x,y)\ge-\rho$. In particular
$$
                     P=25 Z^2-16 XY
$$
is nonpositive on every failure. For every high-quality input it is at least $(25\cdot0.807^2-16)\|p\|^2\|q\|^2$.

Sample $i,k$ independently with masses $|c_i|r_i/C$, and $j,l$ independently with masses $|d_j|r_j/F$. Make all four draws independent, including repeats and already paid IDs. Read each new row once. Write $G_{ij}=g_i^\top g_j$. Compute
$$
 W=\operatorname{sgn}(c_i d_j c_k d_l)
 \frac{25G_{ij}G_{kl}-16G_{ik}G_{jl}}{41r_i r_j r_k r_l} .
$$
Zero denominators are never drawn. Cauchy–Schwarz gives $|W|\le1$. Expanding the products gives $\mathbb E W=P/(41 C^2 F^2)$. Approve with probability $\alpha(1+W)$. Thus every failure respects the cap, and the guaranteed high-quality approval rate is at least
$$
  \alpha+\frac{\alpha(25\cdot0.807^2-16)\nu^4}{41}
              =0.05+\frac{11249}{205000000000000}.
$$
A different normalization may give a better bound. The gain guaranteed by this rule need not be close to optimal. Without a lower cosine bound, taking $x=-y\ne0$ gives positive $P$ on a failure. Without the other two bounds, [very small centered sums](wide-gap.md) can defeat uniform improvements even under a wide angular separation.

## Why three can fail

Here is a 16-of-64 example with **one exchange**, true unit candidate lengths and $\min(X,Y)\ge2/5$. The hidden variables are four signs on common winners. The update test reads their parity.

Use two readout coordinates and a third visible coordinate with query $(1,0,1)$. For $\delta=1/100$ use the following visible row parts, times $\delta$. The squared length is $6\delta^2$ throughout.

| Group | Count | Visible part in units of $\delta$ |
|---|---:|---|
| Common winners | 15 | $(2,1,1)$ |
| Readout only | 1 | $(1,1,-2)$ |
| Full only | 1 | $(-1,1,2)$ |
| Common losers | 47 | $(-2,1,-1)$ |

The readout cosines in table order are $2/\sqrt5,1/\sqrt2,-1/\sqrt2,-2/\sqrt5$. Full scores order the four groups by $3,-1,1,-3$ respectively. Both cutoffs are strict. All three visible coordinates can be disclosed. With $v=x+y,\ w=x-y$, their visible parts are $46\delta(2,0,1)$ and $2\delta(1,0,-2)$. They are perpendicular. Thus $R_0=529/500$ and the visible difference has squared norm $1/500$. In the construction $D=1$, so $R_0>D$ and $\|p\|^2=\|q\|^2=0.265$. Taking $r_i=1$ gives $C=F=24$ and (8).

For signs $\sigma_1,\dots,\sigma_4$ put $s=\sum_i\sigma_i$. We will realize
$$
    R=\|v\|^2=47/5-(17/50)s^2,\qquad
    T=v^\top w=(21/50)s,\qquad D=1 .
$$
Hence $4X=R+1+2T,\ 4Y=R+1-2T$ and
$$
            \cos(x,y)=(R-1)/\sqrt{(R+1)^2-4T^2}.
$$

| $\lvert s\rvert$ | Cosine (rounded) | Label |
|---:|---:|---|
| 0 | 0.807692 | high |
| 2 | 0.792568 | failure |
| 4 | 0.811279 | high |

These are precisely the two parity classes. Give either class its uniform law. Every strict subset of the four signs has the same distribution under the two laws. Even adaptive sampling of at most three rows gives the same transcript law, since each next unseen sign is fair. Thus the cap on each failure forces mean approval over the good class at most $\alpha$. A coin attains that limit even with no probes. On this particular finite family, reading the four rows decides everything.

### Realizing the hidden coordinates

Use hidden squared length $H=1-6\delta^2$ on every row. Put $W_0=1-20\delta^2$, $h=17/50$, $t=21/50$. Choose perpendicular hidden units $e,f$.

* On the two switches take hidden parts $\pm\sqrt{W_0}e/2+\sqrt{H-W_0/4}f$ respectively. Their difference makes $\|w\|=1$.
* In a separate three-space take four regular simplex vectors with diagonal inner product $3(h+t^2/W_0)$ and off-diagonal $-(h+t^2/W_0)$. Add $te/\sqrt{W_0}$ to each to form $I_i$. Now $I_i^\top w=t$, their pairwise dot is $-h$ and the diagonal is $G=3h+4t^2/W_0$. Give four common winners the hidden rows $(2/3)\sigma_i I_i+\sqrt{H-4G/9}f$. Their varying contribution to $v$ is $\sum_i\sigma_i I_i$. The square root is real.
* Set $U=47/5-R_0-16(h+t^2/W_0)>0$. Use the remaining 11 common winners and 47 common losers to make the net fixed hidden contribution to $v$ equal $\sqrt U f$. This is possible in a plane containing $f$ perpendicular to $e$ and the simplex. The [polygon interval](../probes/completion.md) starts at zero and ends at $40\sqrt H$, from 11 lengths $3\sqrt H/2$ and 47 lengths $\sqrt H/2$. The needed adjustment is less than $1+1+6=8$ by the three fixed contributions.

Squaring the sum gives the stated $R$ since $\|\sum\sigma_i I_i\|^2=16(h+t^2/W_0)-hs^2$. All variation is local to individual rows. The [binary classifier realization](wide-gap.md) makes these actual gradients at common zero logits. Treating every hidden feature as available to a white-box rule would change the game.

## Archive and prices

We applied the [frozen calculation](../plans/nondegenerate.md) to the 645 ambiguous requests left after all switches. These use supplied lists from 22 of the 26 archived Qwen panels. We use the query span as the visible space and the [fixed dyadic scale](fixed_access.py) for the readings. In units where the entries are integers, set $r_i$ to the upward integer square root of the diagonal. Use four times the centered coefficients throughout. These rescalings preserve the decision. The 645 observations all satisfied both 2% length conditions.

| Last check in (8) | Pairs | Pass at 0.8 | At least 0.807 | Switches paid |
|---|---:|---:|---:|---:|
| $R_0\ge D$ | 559 | 339 | 325 | 5,668 |
| Only the relaxed test | 77 | 1 | 1 | 1,196 |
| Neither | 9 | 0 | 0 | 158 |

On the 636 eligible pairs the guaranteed gain based on the actual projected lengths ranged from about $3.12\cdot10^{-8}$ to $6.19\cdot10^{-6}$, with upper median $4.10\cdot10^{-7}$. Actual expected approvals were 17.0157 on 340 passes and 14.7827 on 296 failures. The greatest individual failure approval probability was below 0.05. Thus even the risk among approvals would be poor on this particular mixture. These are analytic probabilities over draws, not sampled approvals.

For expected cost, a common row $j$ is saved exactly when approved and never sampled. Its probability is
$$
 \alpha\frac{41(C-|c_j|r_j)^2(F-|d_j|r_j)^2+
 P(x-c_jg_j,y-d_jg_j)}{41 C^2 F^2}.
$$
This follows by summing the draw expansion on ordered tuples avoiding $j$. The offline cost audit uses the measured full Gram. The policy sees only paid entries and sampled rows. Charge all switches, all new rows, and on refusal the rest of the 64, including full fallback for all nine ineligible pairs. The four-row rule costs 39,682.35 expected returns of 41,280. The same 5% blind coin with the same eligibility check costs 39,588, and a blind coin on all 645 costs 39,567.1. All were charged for the switches. By comparison, the [verified ordered policy](../reviews/common-replay/review.md) settles these 645 with 7,022 switched and 21,924 common returns, without risking false approvals on this contract.

This uses known numerical scores, repeated requests charged independently and previous measured outcomes. There is no time or deployment claim. The [code](four_rows.py) checks the sign construction, a separate exact enumeration of 256 ordered draws on a four-row table, every eligibility decision, every risk bound and the cost identity. Run `python3.11 -B artifacts/tc-followup/information/four_rows.py` and compare to [the transcript](four-rows.txt).
