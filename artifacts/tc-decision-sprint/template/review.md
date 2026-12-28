# Independent audit of cutoff information

I checked the fixed-head decision model against T, T2 and T2b. I checked the reasoning and exact examples locally. I did not verify the external literature, run a timed comparison or access trained models.

## Linear measurements

I checked draft `drafts/tc-linear-screens.md` at SHA-256 `8005578849342f764cedfd027ab3e56bc8867fe69f9c4e3c0dc196b474cd4efe`.

Fix the public affine maps, constants and batch. Every point in the affine kernel of a deterministic transcript induces identical subsequent queries and responses. Each variable penalty can grow arbitrarily unless its form lies in the observation span. This gives the acceptance condition. For rejection, the regularized minimizers have squared norm at most $2(\Phi(0)-\log D)/\epsilon$. Their projected weighted forms therefore tend to zero. The limiting simplex witness exists even at a boundary point because $p\log p$ extends continuously to zero. Its intercept is at least $\log D$. Weighted AM–GM gives sufficiency, including a tie. The span formula follows when a design can be selected for a particular instance and exact real constants are allowed. Solving the design problem during screening has its own cost.

I found two qualifications in that revision. Dividing out a positive exponential works when it accounts for the whole positive side. The inequality $1+e^{2z}>e^z$ holds everywhere despite a variable positive term. The mean formula needs unrestricted completion subject to the sum. With $a_1=a_2$ imposed, costs $(1,4)$ and mean zero the actual minimum is 5 while the free-group lower bound is 4. Attainment of the infimum is unnecessary for rejection at equality.

I rechecked the corrected draft at SHA-256 `fce1845aae600483b81bbbd3d98dbffc35619bf0a4b8088fcbc4007130689dad`. Both qualifications and the boundary distinction are now explicit. The stated real-space characterization holds under these hypotheses.

Two field choices need separate treatment. At $a=(0,1)$, costs $(1,1)$, $D=1+e$, the only supporting real normal has slope $e$. Any one rational probe has a rational kernel direction with nonzero derivative and a small rational perturbation accepts. Conversely, exact real coefficients can encode a rational head. On the ideal template an exact weighted sum of second coordinates plus $e^{1/2}$ times the weighted sum of third coordinates, with validation probabilities as weights, is injective. Clearing the common validation denominator gives distinct powers of the transcendental number $e^{1/2}$. This is an identification argument and gives no efficient decoding procedure.

## Template family

I checked `drafts/tc-template.md` at SHA-256 `431fb6a345c3feef465fa8e0d62c7cfa5abf5f30b1980beb115cbe828607f319`. I read the Lean challenge statements, the checked and necessary theorems and the axis-only fixture. I did not run a Lean build.

The centered error bound gives ordinary validation logits at most $4-(29/4)i^2$. At integer center $s$, another ordinary row at distance $k\ge1$ with a further increase of three has logit at most $7-(7+7/160)k^2$. In particular the two geometric tails together contribute less than two. At $|u-s|\le1/4096$, the draft's monotone quadratic majorant is still below $-1/32$ at $k=1$ and decreases by more than seven at each step. The selected logit error stays below a half. The simultaneous changes keep both special logits and the entire validation vector fixed.

The cleared coefficients for every ordinary label lie between $-13/48$ and $-11/48$ on the ordinary classes. For an acceptance, the cleared excess exceeds $19/96$ with denominator below 18. For rejection, it is less than $-Y/24$ with denominator below $2Y$, where $Y$ is the selected exponential. These give the advertised strict gap above $1/96$. The two special-label decisions have a separate direct proof.

For one ordinary-label example per selected index, a single accepted direction forces all $N$ ordinary logits to be determined. Any compatible kernel changing even one of them can make that row dominate. Two accepted directions have distinct slopes and force rank $2N$. With no accepted direction restrict to the $r$ second-coordinate axes for the rejections. With one acceptance use a common direction perpendicular to it on each rejecting row. The latter subspace has at most $k-N$ remaining independent measurements. In either case normalize a nonzero kernel vector on its largest absolute component to lower the chosen logit by three. Every other ordinary logit at this feature changes by at most three and rejection fails. These arguments hold for rational data with rational probes, or for real data with real probes. The corresponding upper counts are achieved by the stated direct measurements.

One sentence in the original revision needed correction. Separate coordinate changes can each flip a score without producing a collision in the kernel. A kernel direction that actually flips an output already gives a collision.

I rechecked SHA-256 `a44613ab85457b4dabd0e173d5c27cb97cbce12f995e5f29745c671bbd2f86f6`. This revision fixes the coordinate example and specifies the unchanged logits during simultaneous changes. The proof gives the stated ranks and score gaps, including the stated jitter range. The three scripts under `artifacts/tc-decision-sprint/template/` match the copies used for the independent checks.

The worked example has $D=1/16$ exactly. For fixed $y=1$, the two scores lie in $[0.440680,0.440681]$ and $[0.102853,0.102854]$. After the sum-preserving change the first score is in $[0.059409,0.059410]$. The failed test on the separately modified ideal head has $D=45/4$ and gives $[0.503163,0.503164]$ at $s=2,z=0$. These enclosures follow by applying the review script's `score_interval` to the candidate and validation logits.

## Independent controls

Run the following from this directory. I used Python 3.11.15.

~~~sh
timeout 12 python3.11 -B review.py
timeout 12 python3.11 -B all_labels.py
timeout 10 python3.11 -B supplement.py
~~~

The checks use reduced rational arithmetic and independent softmax enclosures. For a nonnegative shifted gap $x<96$ I bound $e^{-x}$ between $(1-x/n)^n$ and $(1+x/n)^{-n}$ with $n=2^{32}$, rounding every squaring outward on a $2^{-96}$ grid. For $x\ge96$ the upper bound is one grid unit. The contractions use $p\cdot q-p_t-q_y+\mathbf 1_{y=t}$ directly. The audit does not call the proposed selector or the repository fallback.

* [review.py](review.py) checked 151 heads at $N=1,2,3,5,8$, covering the ideal point, individual and mixed coefficient perturbations on the quadratic boundary, and $z=-1/40,0,1/40$. All 2,415 owner-label cases and 2,415 simultaneous off-row and owner changes cleared a certified gap of at least 0.120076. Separate exact kernel calculations produced 78 pairs with identical adaptive transcripts and opposite strict decisions.
* [all_labels.py](all_labels.py) checked all 40,842 label decisions on those original and perturbed cases. The minimum certified gap was at least 0.119543. Separate exploratory offsets $u=s\pm1/4096$ in $(1,u,u^2+z)$ each added 40,842 decisions, with gap at least 0.119471. Those offsets are outside the central feature specification.
* [supplement.py](supplement.py) checked 740 repeated-rejection examples using one polynomial coefficient more than the number of distinct rejected indices in narrow intervals. It also checked 36 finite-height collisions with up to three bounded integral probes. These are small controls for extensions and give no asymptotic evidence on their own.

## Selector and settlement boundary

I checked `scripts/exact_tc_t2_template.py` at SHA-256 `a2bb857cdff0fbe38c7a46996cae97a6ff936855660c592f737e8710fc4b9f7b`. From the repository root, with [selector_check.py](selector_check.py) beside [review.py](review.py), run

~~~sh
timeout 12 python3.11 -B scripts/exact_tc_t2_template.py
timeout 12 python3.11 -B artifacts/tc-decision-sprint/template/selector_check.py
~~~

The selector's tests passed. The 16-ordinary-class batch of 48 examples used 54 setup entries, 48 guards, zero full requests and zero candidate products against 864 matched dense products. Adding two outside candidates incurred two exact scores, 18 validation rows and 36 candidate products against 900 dense products.

I independently tested both setup modes across 240 batches, including heads passing only the maximum test, malformed special rows, feature misses by $2^{-120}$ and repeated calls. The direct enclosures confirmed 6,395 screened decisions and 1,600 returned scores. The raw symbolic inputs and exact work counters matched. Validation was constructed once in each of the 155 batches with fallback. The test also checked 27 uniform and six nonuniform exact ties and neighboring cutoffs, and ten malformed inputs. For the nonuniform cases $a=(0,0,r,r)$ and $b=(-r,0,0,-r)$ at $y=1,t=0$ give score $-H/4$ by direct contraction. I varied $H$ while keeping these logits fixed so the scores were $1/4$ and $1/4\pm2^{-120}$. Equality rejected.

This gives a conditional answer to T for this score and setup domain. The selector returns an exact symbolic score on each ambiguous valid input. Of $M$ indexed candidates with $F$ fallbacks, $M-F$ full requests are saved against the stated dense baseline. The nonlinear flag requires a full head scan. The implementation reconstructs validation once per call containing fallback. The linear obstruction applies only when every head compatible with the transcript must give the certified answer before fallback. The examples alone do not settle T2, which asks for matched dense, cold and reused-normalizer comparisons including elapsed time.
