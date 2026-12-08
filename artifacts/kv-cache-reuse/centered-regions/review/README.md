# Independent review of the centered regional certificate

I reproduced the centered output bound and the warm traffic results at checkout eda48b7fa944d70c9bf6cc8c53ad1610204168ba. The whole-key regional policy loses at paired p95 in both development workloads and on both fourth-panel workloads. The separately frozen split-plane route, replayed with the centered value reader in both arms, wins all 64 fourth-panel calls against the corresponding full exact-key reader. This supports the output certificate and the fixed-prefix traffic comparisons. K3's ordinary missed-mass and append-work criteria remain open.

## Emitted vector

For a head let $Z=\sum_i m_i$, $N=\sum_i m_i v_i$, and $E=\sum_i m_i\|v_i\|_2^2$, using exact class masses and the exact local tail. The relative error of the emitted binary64 vector $x$ is $\|N-Zx\|_2/\sqrt{ZE}$ when $ZE>0$. The respective positive reductions of lower masses and squared lower norms bound $Z$ and $E$ from below.

Use midpoint anchors $a_i$ for known values and anchor $h_i$ at the upper mass endpoint for every omitted value. Define $N_0=\sum_{\mathrm{known}}a_i v_i$ and $D_0=\sum_{\mathrm{known}}a_i+\sum_{\mathrm{omitted}}h_i$ as exact real quantities. The residual has the decomposition

$$
 N-Zx=(N_0-D_0x)+\sum_{\mathrm{known}}(m_i-a_i)(v_i-x)
       +\sum_{\mathrm{omitted}}\bigl(m_i v_i+(h_i-m_i)x\bigr).
$$

The known term has both a vector-triangle cap and a coordinatewise triangle cap. Either bounds the same vector, so the smaller is valid. For $m_i\in[l_i,h_i]$ and $\|v_i\|_2\le \nu_i$, the unread contribution is at most $m_i\nu_i+(h_i-m_i)\|x\|_2$. Its maximum occurs at one of the two endpoints. The lower endpoint matters even for an exactly zero unread value, because the anchor still contributes to $D_0$.

For example, exact known mass 4 at value 5 and one unread value of norm at most 1 with mass in [1, 6] give $x=2$. The residual cap is 11 at the lower endpoint and 6 at the upper endpoint, and value 1 attains both endpoint caps. Moving the known value to 0.5 changes the emitted center and makes the upper endpoint control the cap.

The implementation pays for finite-binary64 numerator accumulation, denominator accumulation and the residual of the actual division. The numerator slack dominates ordinary binary64 sum-of-products rounding on the supported reduction length and the additive $2^{-600}$ exceeds aggregate subnormal rounding for the replay dimensions. The directed residual of the computed numerator and denominator accounts for the fact that $x$ is rounded. Invalid or unusable intermediate certificates inside the query gate trigger a charged exact retry. Malformed input or regional layout construction can fail before the retry gate and prevent emission. The forced tests exercised ordinary exact retry in each arm. The integer-score retry was outside those forced tests.

A separate rational harness checked 32,056 mass vertices for emitted-vector error and lower scale. Cases included both attained omission endpoints, zero unread values, cancellation, BF16 extremes, subnormal masses, unavailable lower RMS, and known residuals that improve under the coordinate cap.

## Frozen receipts

I reran both nominal-32K development histories and one history of each family on the fourth panel. All fields matched the original parsed receipts on 38 calls. I checked all 130 calls against their native Q, K, V and store hashes, reconstructed archived BF16 words from the native dictionary, and recalculated value masks, complete-bank byte sizes, packed singleton and pair codes, raw key bytes, aligned posting-line unions, publication, ordinary unopened mass, and paired and marginal totals. For the staged composition the paid key bytes and selected suffix lines came from the pinned key replay. I independently formed the native class weights on all calls and checked 252 representative class masses with exact rational BF16 dots and 90-digit exponentials. The entire development and fourth composition reproduced byte-for-byte from the exported mass boxes.

| Panel | Workload | Regional wins against packed exact K | Regional paired p95 | Staged and centered wins against full and centered | Staged and centered paired p95 |
| --- | --- | ---: | ---: | ---: | ---: |
| Development | PG-19 | 28/33 | +12,416 B | 32/33 | −14,592 B |
| Development | RULER | 27/33 | +2,944 B | 32/33 | −8,704 B |
| Fourth | PG-19 | 21/32 | +52,480 B | 32/32 | −25,472 B |
| Fourth | RULER | 21/32 | +17,408 B | 32/32 | −6,912 B |

The full and centered split-plane format is the least costly tested exact-key control on these calls. Regional fourth-panel wins drop to 4/32 on PG-19 and 7/32 on RULER against it. Staged and centered fourth-panel paired p95 changes are −0.07606 and −0.02070 percentage points of the original joint BF16 traffic, respectively. The two development staged losses are +2,304 B on book 26239 at 16K offset 31 and +896 B on seed 40 at 24K offset 55. All arms stayed within the directed 5% cap. The maximum fourth-panel staged and centered dense-audited errors were 3.23065% and 3.14353% of weighted value RMS. There were no replay retries. The staged composition asserts first-box success and leaves the native staged recovery path to the separate key replay.

Regional publication leaves fourth-panel deficits of 5,346,944 B on PG-19 and 3,488,000 B on RULER over eight calls per source. A separate native post-RoPE K reread makes those deficits 72,193,664 B and 70,072,576 B. For the staged composition the original key-route publication adds 265,344 B and 190,464 B over the exact counterparts and leaves 1,892,480 B and 1,416,960 B of savings. These are fixed-prefix, modeled line reads. Ordinary unopened mass on the fourth panel reached 9.26% for PG-19 and 8.06% for RULER. This study supplies neither a live latency test nor a bound on Li's perturbed candidate process.

[Audit commands](reproduce.sh) · [Rational check](check_corners.py) · [Native traffic check](check_ledgers.py) · [Inputs and evidence hashes](EVIDENCE.md)
