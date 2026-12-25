# Positive vector cap and joint transition

**Verdict.** The sharp real-entry cap coefficient and the four-draw moving-budget limit hold under the stated contract. I found no obstruction from stochastic encoding, assignment ties, first-table perturbations or the endpoints. This is an independent Codex mathematical review with an exact Python 3.11.15 replay. It targets the [positive-vector argument](../../shared/theory/positive-vectors.md) and its [script](../../shared/theory/positive_vectors.py) and [output](../../shared/theory/positive_vectors.txt) at the hashes in [inputs.sha256](inputs.sha256), against project base `40977a929f31`.

The law, finite field sizes and observation rules stay fixed as the entry cap grows. Books are fixed per code, common coins are at the encoders, and there is one shared matrix lookup. A public random choice between decoder books would change the optimization. The sharp constant concerns signed real books. The positive approaching sequence establishes a different existence claim.

## What forces the coefficient

Write $d=\sqrt{D_1}$ and let $\delta>0$ be the minimum first-label separation. For $d$ small, every draw has a cell at distance at most $\sqrt{N}d$ from its target. The $ph$ disjoint balls exhaust the $ph$ cells. On each draw the probability of leaving its designated cell is at most
$$
 u=Nd^2/(\delta-\sqrt N d)^2 .
$$
This bound survives arbitrarily small and cap-dependent probabilities. Choosing a nearest second word on each designated row gives mean loss at most $B/(1-u)$ and uniformly bounded predictions at bounded budgets. This choice is used as a lower bound even for local policies. The same low input $X$ fixes the low row marginal in the local model, forcing the low labels into one row.

A mixed limiting assignment has rank two in each row. The common first book forces the stacked matrix to have rank at most two. Two independent reference columns then supply a common basis, with every other row's selected pair independent as well. This excludes a loss of compactness from inverting the selected matrices near a mixed limit. The normalized second words used by the nearest choices stay bounded.

For $h\ge3$ I checked the exclusion of mixed limits. A repeated collinear pair would require a repeated ordered ratio of distinct low amplitudes. For two lower amplitudes the integer offsets have cross-product remainder below $L$, fixing their sums and products. Pairs involving $2$ separate. Thus the rows with lows $1$ and $2$ each have a single low. Their second physical coordinate lists cannot be proportional because the high coordinates are near $7$ or equal $20$ and no doubling is possible. In their span a row with a shifted high slot exists by counting. The shift perturbs each three-column determinant by at most $0.096/L^3$, below the unshifted quantum $1/(2L^3)$. Removing the shifts therefore leaves the same two-dimensional span. The two parts vanishing on the low slot would be proportional, which the separated tilt ratios exclude.

For a pure assignment a misplaced $20$ gives a two-coordinate projection distance at least $18/\sqrt{5.21}>7$, greater than $6\|r\|$. With all final slots correct, pair the decreasing lower components of $r$ with the increasing high coordinates, counting each value $p-1$ times. This gives the smallest total pairing. Some row then has distance at least $6\|r\|$. The independent check optimizes the maximum distance over histograms of the row entries and attains this bound for all $2\le p,h\le5$.

In that row the two lists $a',x'$ in the argument stay uniformly independent. Their limits are $a,x$, with errors $O(d)$. Writing $y'=\alpha a'+\beta x'$ therefore gives $|\alpha|+|\beta|=O(d)$ and permits cancellation of the full-row-rank first book. The projected first loss and the bound from a missing high product give
$$
 d^2\ge (1-u)\frac{q-1}{2N}\beta^2(6\|r\|-O(d))^2,
 \qquad B\ge(1-u)\Phi(2A^2|\beta|+O(d)).
$$
The second inequality uses the bounded designated low predictions in the $\alpha$ term and the sum of two products of capped entries in the $\beta$ term. At exact first fit both coefficients vanish, giving the pure cutoff $B_0$. Below the applicable cutoff only pure limits remain. The upper construction gives $d=O(A^{-2})$, so $2A^2|\beta|$ is bounded and every limit is at least $\theta_B$. The factor $36/4$ yields the stated $9(q-1)\|r\|^2\theta_B^2/(2N)$. When $B=0$ the largest low multiplier forces $\theta_B=2$. At $B_0$ the real construction can use $\theta=0$ with the specified zero quotient. Inverting the displayed $D$ gives the two coordinates $3y/(A-4)\pm x/2$, so the divergent contribution and the bounded remainder fit for $A\ge16$.

## Independent check of the moving budget

In the one-bit case $s=7/5$, $r=(-2/5,1/5)$ and $\Phi(\theta)=(2-\theta)_+^2/4$ for nonnegative $\theta$. This gives $K(B)=9(1-\sqrt B)^2/10$ on $[0,1]$. For the four mixed first tables the [independent script](check.py) enumerates the eight partitions of second assignments per table modulo swapping the two words. It computes each stacked least-squares residual by summing squared three-row minors of the augmented matrix and dividing by the sum of squared two-row minors of the design matrix. The four minima are $5/4$, $101/292$, $2909/2768$, $1565/7252$. At the last one the groups are $\{L_1,H_1\}$ and $\{L_2,H_2\}$. The gap to the next distinct choice is $15/1813$.

Perturbing a single first prediction coordinate changes just one design column. Each squared-minor sum is quadratic in the step. Centered differences of those sums and the quotient rule give the exact gradient $G'$ independently of the displayed gradient formula. They confirm
$$
 C=1565/7252,\qquad H^2=4\|G'\|_F^2=4455805000/5959274797.
$$
Keeping the displayed second words and moving the first table along $-4G'/H^2$ by $t$ gives exactly
$$
 D_1=t^2/H^2,\qquad D_2=C-t+\frac{679558907730493}{571800908103120}t^2 .
$$
In particular $t=(\tau+1/A)/A^2$ is eventually feasible for every fixed $\tau\ge0$. The mixed exact code itself fits at $A\ge20$.

For the lower bound, the designated prediction error matrix satisfies $\|\Delta\|_F\le2d/\sqrt{1-u}$. The nearest choices cost at most $B+O(d^2)$. The finite gap and smooth least-squares functions near the invertible target matrices restrict those choices to the winning partition. Taylor expansion gives $C-B\le H d+O(d^2)$. Thus even perturbations coupling multiple slots and probabilities cannot improve the mixed leading coefficient. At $B=C-\tau/A^2$ the pure lower bound still uses $K(C)$, and the better of the two achievable constants gives the claimed minimum. At the tie both branches give the same limit. At $\tau=0$ it is zero. Applying the fixed-budget formula at $C$ itself would incorrectly retain a positive constant.

## Scope and replay

This checks a specific fixed product decoder with shared weights, free precision and an entry cap on every field. It supplies an example and a sharp converse within that model. The [GF settlement criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also requires several other rate models and general invariants. Those remain open here. The finite checks support the algebra. The asymptotic claims rest on the arguments above.

Both output comparisons passed byte for byte. From the repository root after placing this bundle in the linked location, run

```sh
review=artifacts/tc-overnight/reviews/positive-limits
theory=artifacts/tc-overnight/shared/theory
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
shasum -a 256 -c "$review/inputs.sha256"
(cd "$review" && shasum -a 256 -c SHA256SUMS)
(cd "$theory" && python3.11 -B positive_vectors.py | cmp - positive_vectors.txt)
python3.11 -B "$review/check.py" | cmp - "$review/check.txt"
```
