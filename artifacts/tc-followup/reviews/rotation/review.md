# Independent check of the paid output rotation

**Supported at every fixed header passing (21).** I checked the [proof](../../lattices/rotation.md), [screen](../../calibration/rotation.py) and [plan](../../plans/rotation.md) at the revisions in [the input manifest](inputs.sha256). The deterministic all-budget conclusion and the simultaneous quarter certificate hold in the stated joint encoder. All 168 archived pairs pass. The [GaugeFloors criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) also covers clipping, other codes and couplings, overload and more general reuse constraints. This internal Codex review supports a restricted nested-lattice result.

## Conditional loss and attainment

Fix the data, price, header and sign choices before drawing the independent continuous dithers. The coarse half-width minus the fine half-width is $15/2$ or $255d/2$ respectively. At equality only a null set of draws hits a boundary. The output inverse preserves the Frobenius norm. Centering and independence cancel all cross terms, and the weight and input error Grams have expectations $pI$ and $qI$ with $p=m/12$ and $q=32d^2/12$. Reusing one weight draw affects dependence between products and leaves both expectations unchanged. For centers $\sqrt p\,OM,X_i/\sqrt p$ the variance terms are $64pq+pq\|M\|_F^2+\|X_i\|_F^2$ and the bias term is $\|C_i-MX_i\|_F^2$.

Completing the square in each $X_i$ gives the ridge input, including the conditional choice at an unpriced endpoint. In the relaxation dropping cell constraints while retaining the additive moments, singular alignment pairs the largest signals with the smallest inverse weights. Each squared size minimizes $\sigma^2 z+\tau^2/(1+z)$ at $(\tau/\sigma-1)_+$. The 64 columns suffice for all mixed ranks, even if $m$ or $k$ is smaller. Positive left axes lie in the image of $A$, so $L=\sqrt p\, A^+ M$ and $R=(I+M^\top M)^{-1}M^\top A/\sqrt p$ have the required dimensions and give the common maps. An inner orthogonal change acts on those maps on opposite sides. This recovers (22) from the [width argument](../../lattices/width.md) and [earlier boundary review](../lattice-boundary/review.md). Allowing actual wrap would change the moments.

At every price the resulting $S=MM^\top$ is a continuous spectral function of the mixture. Thus
$$
D_i(t)=64\sigma^2+\sigma^2\operatorname{tr}S+
        \operatorname{tr}\big(C_iC_i^\top(I+S)^{-1}\big)
$$
is continuous through zero modes, repeated singular values and both endpoints. The implementing signs may jump. Comparing priced optima at two prices orders $D_2$ nondecreasingly. Intermediate budgets therefore bind at some price, and above $D_2(1)$ one uses the first-task optimizer. At $B=D_2(0)=h(0)$ the supporting quotient lies between $D_1(t)$ and $D_1(0)$ since $D_2(t)\ge B$ and the endpoint pair is a competitor. The two bounds agree in the limit. Smaller $B$ is infeasible. This uses a single fixed header and allows new maps and signs for each budget.

For example, at $m=72,d=3/2$ take only the first column of each target nonzero, respectively $30e_1,30e_2$. This is a passing header with $\sigma=6$. In units of $\sigma^2$, the endpoint loss pairs are $(93,73)$ and $(73,93)$. Price $9/25$ gives active sizes $2,3$, losses $(232/3,301/4)$ and support $76$. The second ceiling $301/4$ thus has exact first minimum $232/3$ in these units.

## Bounds and sign choices

Put $P=pu$ and $K=225/4$. For $j$ active modes, Cauchy–Schwarz gives $Z\le\sqrt j F/\sigma-j$. At $\sigma=\alpha F$ for $F>0$ and $\alpha\le1/16$, the right side increases through $j=64$. Its maximum $8/\alpha-64$ gives $PZ\le64K$. Larger steps only help. For $P>K$ the weaker $Z\le8F/\sigma$ gives exactly the replacement $P/450$. The all-zero case gives $Z=0$. After signing the orthogonal columns of $M$ and multiplying by a normalized Hadamard, every rescaled weight column has squared norm $pZ/64$. The inverse inner rotation sends each input through the signs before the Hadamard.

For a unit input column the squared coefficients of one signed sum add to $1/64$. For a unit output column they add to at most $2/m$ because of the DCT entries. Cosine products give orthogonality since $\sum_{j=0}^{m-1}\cos(\pi a(j+1/2)/m)=0$ at integral $1\le a<2m$. Conditional on the inner signs the output columns are fixed. Fresh outer signs therefore obey the same exponential-moment argument. The two failure bounds are $2(64)^2 e^{-64v/2}$ and $2(64)m e^{-mu/4}$ when uncapped. Each is at most $1/2$ using $347/500>\log 2$. At the cap orthogonality suffices. This proves the two expected search bounds without independence across rows or tasks. Enumeration supplies a deterministic choice. The expected trial counts concern a separate randomized search independent of the dithers, and a capped sequence of sign trials can miss.

**The actual input box needs no inner sign search under (21).** This additional observation uses the diagonal singular frame before balancing. Each ridge column then has at most $\min(m,64)$ nonzeros. Cauchy–Schwarz bounds each transformed component by $g=\sqrt{\min(m,64)/64}$ times its column norm, for *any* inner signs. Since the ridge filter has norm at most $1/2$, it suffices that $gc/\sigma\le255/\sqrt{8/3}$.

* At $m\le19$ use $g^2\le19/64<v=2429/8000$ and the input test.
* At $20\le m\le38$ one has $u=1$. The weight test and $c\le F$ give $gc/\sigma\le(m+675)/\sqrt m\le695/\sqrt{20}<255/\sqrt{8/3}$.
* At $m\ge39$, $P\ge347\cdot14/1500$. Then $c/\sigma\le8+450/P<255/\sqrt{8/3}$, also valid on the replacement branch.

This argument concerns the physical input range. The stronger $\sqrt v$ fraction of each column norm can still depend on signs.

## A fixed DCT sign pattern can lose the support

For any preassigned sign vector $\epsilon$ of length $m=896$, give both targets first column $82\epsilon$ and all other columns zero. One common factor with one active feature suffices. The least passing header is word 32896, hence $d=3/2,\ \sigma^2=448$ and $F/\sigma=82\sqrt 2$. Every unrestricted optimum must have just one active left axis $\epsilon/\sqrt m$ by strict improvement along that signal and strict cost for every extra mode. Its rescaled mean weight has squared length $p(82\sqrt 2-1)>8512$. The output transform using $\epsilon$ concentrates that whole length on the constant row. Its squared capacity is only $64(15/2)^2=3600$, regardless of the inner frame.

Multiply $\epsilon$ componentwise by repeated $(+,+,+,-)$ instead. For this signed unit vector the constant DCT coefficient and the coefficient at row $m/2$ have magnitude $1/2$. Other even rows vanish. For odd $i$, subtract twice the sum on every fourth coordinate from the all-ones sum. The geometric series bounds the coefficient by
$$
\frac{2\sqrt 2}{m|\sin(2\pi i/m)|}
  \le \frac{2\sqrt 2}{m\sin(2\pi/m)}
  \le \frac{\sqrt 2}{3}<\frac12,
$$
using the sine chord on $[0,\pi/6]$. Each weight row now has squared length below $p\cdot115/4<3600$ and the inner Hadamard splits it equally. Thus no single preassigned DCT sign pattern covers this family. The minimum number of sign bits for a smaller public menu remains open.

## Quarter threshold and a matching boundary

The concave function $x-(\sqrt x-\sigma)_+^2$ applied to the 64 squared singular values gives $h(t)\le16\sigma\sqrt E$ for mixed energy $E\ge64\sigma^2$, including cancellation of the additive constant. Under (23) this is at most $E/4$. The preceding support argument at second ceiling $E_2/4$ then attains both bounds. A zero task still pays $64\sigma^2$. At the three measured row counts the two norm coefficients are below $1/100$ and the largest adjacent header ratio is $257/256$. The stated $3/2$ condition works when the required step is in range. The replay checks that replacing one unit column by the same column divided by 100 breaks the quarter target already at the constant term.

Take $m=144$, the smallest step $d=2^{-128}$ and $A$ the embedding of 64 coordinate axes. Give each target 32 orthogonal columns of length $Nd$, with $N=63$ or $64$. The chosen header is zero and $\sigma^2=32d^2$, so both task norms are $N\sigma$. For disjoint blocks of axes the equal-price singular values all equal $N\sigma/8$. The two losses are equal by symmetry, and the equal-price lower bound gives the exact simultaneous relative optimum $16/N$. This attains the quarter threshold at 64 and excludes it at 63. If the two blocks coincide, each task retains its spectrum, maximum row and column norms and total energy. All prices now have 32 nonzero singular values $Nd$ and the exact ratio becomes $(32+8\sqrt2 N)/N^2<1/4$ in both cases. The failure of (23) alone leaves the decision open.

## Replay and costs

The [independent check](check.py) reconstructed the two sums and maximum diagonal from all 168 archived Gram triangles, matched their layer receipts and shapes, and selected steps by integer square root and rounding the significand. It checked the direct weight inequality for every active count, all flags, charges and the reported extrema. The [output](check.txt) includes 100 synthetic header comparisons at and just beyond exact boundaries, including rollover, overflow, the cap, the fallback and the strict size break at 43 rows. The DCT projection check is numerical. The sign-pattern bound above uses exact inequalities. The [original transcript](../../calibration/rotation.txt) also matched byte for byte.

All 14 development and 154 comparison pairs are eligible and smaller than their raw references. Weight thresholds bind throughout. The maximum sufficient upper bound is about 0.167937 at position 158. The driver divides by the smaller task energy, which is positive throughout these reused calibration pairs. The zero-task tests call the selection routine directly. The checks rely on the archived exact products' Gram summaries and do not regenerate the products or realize any measured encoders. The old decisions below were counted from the [archived summary](../../calibration/summary.json) without rerunning its interval certifications.

| Width 64 packet | Total bits | Sufficient quarter flags | Archived interval yes |
| --- | ---: | ---: | ---: |
| Original W4A8 | 83,364,480 | 1 | 48 |
| Original W8A8 | 161,221,248 | 168 | 168 |
| W4A8 with signs | 83,668,608 | 168 | Outside this check |
| Raw BF16 output reference | 311,427,072 | — | — |

Each rotated packet costs $16+257m+32768$ bits including all $m$ output signs, totaling 304,128 sign bits across 48, 72 and 48 projections of heights 128, 896 and 4864. The inner rotation cancels and needs no message. The decoder still spends $64^2m$ multiply-adds plus 64 inverse transforms and sign passes. Each outer trial adds 64 forward transforms and sign passes. The sender can spend $64mk$ multiply-adds on source products, plus scans, Gram formation, price search, frame lifting and range validation. Free ideal shared randomness and public transforms are contractual assumptions. These size comparisons give no runtime claim or guarantee for fresh inputs, individual draws, finite-precision dither or other headers.

Run from the repository root with Python 3.11.15 and the standard library.

~~~sh
set -o pipefail
X=artifacts/tc-followup
R=$X/reviews/rotation
shasum -a 256 -c "$R/inputs.sha256"
python3.11 -B "$X/calibration/rotation.py" | diff - "$X/calibration/rotation.txt"
python3.11 -B "$R/check.py" | diff - "$R/check.txt"
(cd "$R" && shasum -a 256 -c SHA256SUMS)
~~~
