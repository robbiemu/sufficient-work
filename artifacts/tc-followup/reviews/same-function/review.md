# Sharp probe caps at one fixed classifier function

The 31 and 62 probe caps hold in one orbit of the stated binary classifier. The 64 labeled candidates, the forward computation, the complete query gradient, every candidate readout gradient and all candidate norms can be public. A probe returns one candidate's full parameter gradient. Coverage is one on each perfect panel. On each fixed failing panel the release probability is at most $1/20$, over the tester's private randomness. The caps count distinct candidates before assurance. [Same-function construction](../../probes/same-function.md) · [Finite numerical game](../../probes/finite-keys.md)

| Assurance for the head's 16 choices | Least cap | Sufficient score levels | Upper risk at that cap |
| --- | --- | --- | --- |
| At least 12 hits | 31 | 234 | $1683/39104$ |
| Exact membership, or either raw or centered cosine at least $4/5$ | 62 | 70 | $1/24$ |

The shorter alphabets survive an independent check. The original query permits a binary32 reduction that changes membership. The revised query preserves the complete head and full orders under its specified arithmetic contract. [Shorter chains](../finite-keys/review.md) · [Revised query](../../probes/rounded.md) · [Exact replay](check.txt)

## What the forward pass and one gradient reveal

Write $K=I+S$ with $S$ supported on the private rows and variable columns. The private columns of $A$ equal $\ell I$, so multiplying $A$ by $K$ adds precisely the desired variable block. Any two such $S$ matrices have product zero. The query vector $b$ vanishes on the private coordinates. Consequently $(AK)(K^{-1}\theta)=A\theta$ and $b^TK^{-1}\theta=b^T\theta$ for every parameter value. At the specified checkpoint $S\theta=0$ as well. This fixes the full logit function, its input Jacobian and the activations of the stated graph, which evaluates $A\theta$ before contracting against the input. A graph exposing $x^TA$ would release a different intermediate.

For two members the direct shear is $I+S_2-S_1$. Each $S_i$ has Frobenius norm $8R/\ell=2^{-13}$. The direct shear and its inverse are within $2^{-12}$ of identity in operator norm, and its spectral condition number is at most $(1+2^{-12})^2$. The gradient transformation uses the inverse transpose on the corresponding parameter coordinates. Normalizing a perturbed vector moves it by at most $2\epsilon$ when the operator is within $\epsilon<1$ of identity. Two normalized vectors thus change their cosine by at most $4\epsilon$. A gap exceeding $8\epsilon$ survives. Here adjacent full scores can differ by just $2^{-33}$.

At a candidate the logistic derivative is $\eta/(4d)$ and the input coefficient is $\eta d$. Their product with the logit multiplier is one. The trainable parameters are $(u,\theta,A)$. Differentiation gives $(H_i,A_i^T,e_i\theta^T)$ and at the query $(H_q,b,0)$. At these checkpoints the trainable branch contributes zero to the logit on every input. The confident version obtains its predictions from the fixed linear offset $z$, with correct-class probabilities $3/4$ and $7/8$. The candidate labels can split 32 to 32. Its logarithmic offsets are fixed real coefficients. In the dyadic zero-logit version the corresponding factor is $2\eta(\eta/2)=1$ and the confidence is $1/2$.

The squared candidate norm is $5a_i^2/4+2\delta^2+2\ell^2+R^2+(h_i/D)^2+\|z_i\|^2=1$. The query norm is $3/2$. The readout and first hidden terms cancel in the full dot, leaving $3j_i2^{-34}$, so the exact score is $j_i2^{-33}$. The binary32 check factors the 68,096 candidate and level combinations into fixed rows and variable blocks. It also differentiates the logit by exact symmetric differences within each affine parameter block, then applies the logistic derivative. This gives 36,790 coordinate checks across both versions and all 65 example IDs. Matrix rows outside the input's support have zero derivative by the forward formula. [Checker](check.py) · [Output](check.txt)

Only the variable block of candidate $i$ depends on $j_i$. This preserves the numerical proof even for a tester that knows the decoder and every possible level. Free access to $A_{i,v_1}$ would reveal $j_i=(4096D/3)A_{i,v_1}$ directly. Thus the result compares checkpoints implementing the same function. It charges for hidden candidate information and assumes independent tester randomness.

## A single exchange and an orthogonal boundary

Choose the levels, in ID order, as $52$, then $55$ through $69$, then $1$ through $47$, then $53$. The full top set exchanges insider 1 with outsider 64. Changing the last level to 51 makes a perfect neighbor. Changing the first level to 54 instead makes another. Either edit changes only its own full-gradient reply. The failing panel has absolute update cosine at most 0.164043 raw and 0.083786 centered, rounded upward.

For an independent bound on all 768 swaps, drop the variable coordinates from every gradient. Call the resulting head and exchanged sums $a,b$. The discarded parts are orthogonal to all retained coordinates and have norms at most $CR$, where $C$ is the sum of absolute coefficients. We used $C=16$ for raw sums and $C=96$ after scaling centered coefficients to $3,-1$. The absolute cosine is bounded by $(|a^Tb|+(CR)^2)/(\|a\|\|b\|)$. Integer comparison gives at most 0.164047 raw and 0.083787 centered for every level assignment. The disjoint matrix-gradient entries of magnitude $\ell$ keep every selected raw and centered sum nonzero. The original analytic estimate also passes, with its displayed upper expression below $2234/3255<4/5$ using $31<\sqrt{1000}$. [Exchange checks](check.txt)

An orthogonal reparameterization preserving the objective as a function of parameters acts isometrically on gradients. This statement requires the direct query term to transform consistently. As a boundary take $f(x,y)=xA\theta+y b^T\theta$, $\theta=e_3$, $b=e_1$, $A=e_1^T$. An orthogonal swap of axes 1 and 2 changes the row to $e_2^T$ and fixes $\theta$. Both checkpoints realize the zero function. For a pure $x$ candidate and a pure $y$ query, the parameter-gradient dot changes from one to zero. Holding $b$ fixed makes this swap fail the global symmetry condition. The shears in the theorem satisfy that condition.

## What survives binary32 scoring

For the explicit panel above, put $p=a_i/2$ and $t=3j_i2^{-34}$. With known unit candidate norms, rounding $(p-p)+t$ then dividing by $3/2$ gives the exact keys. Rounding $(p+t)-p$ then dividing gives score words `31d55555` at ID 1 and `31d40000` at ID 64. Their effective levels are about $53.333332$ and exactly $53$. First reducing the hidden layer's dot and then adding the head dot, $p+(-p+t)$, gives the same pair. Both reductions change the full top set to the head set. [Explicit panel replay](check.py)

In the revised query the three terms in units of $2^{-34}$ are $a_i2^{34}/32$, its negative and $3j_i$. Every subset sum is integral with magnitude below $2^{23}$. Ordinary binary32 multiplication, any addition tree and multiply-add contraction therefore give the exact dot. The squared query norm is $2304/1024$, with exact nonnegative partial sums in units of $1/1024$. Its full norm and its head norm are both computed exactly. The four new candidate coordinates vanish and the extended $b$ still annihilates $S$. All preceding exchange estimates continue to apply. [Query specification](../../probes/rounded.md)

There are at most 79 possible nonzero candidate norm summands by the coordinate layout. The checker finds 67 as the maximum attained over this grid. All nonzero products are normal. Write $u=2^{-24}$. Each squared summand traverses one multiplication and at most 78 nontrivial additions. Bounding the computed squared norm by factors $(1\pm u)^{80}$ also covers arbitrary trees and ordinary contractions. After the square root, denominator multiplication and final division, each positive score lies between $(1-u)/(1+u)^{42}$ and $(1+u)/(1-u)^{42}$ times its exact value. The quotient of these factors is below $1+6\cdot10^{-6}$. The smallest adjacent head ratio occurs between IDs 15 and 16 and exceeds $1+30\cdot10^{-6}$. The smallest full ratio is $1064/1063>1+940\cdot10^{-6}$. These inequalities also verify the source's wider 12 ppm allowance.

With recomputed norms the scores can differ in their low bits. At ID 1, level 1, forward coordinate order gives squared norm and score words `3f7fffff` and `2f000001`. Reverse order gives `3f800000` and `2f000000`. The checker rounds products, sums, the square root and the final normalization by exact rational comparisons for this example. The guarantee concerns ranking from the represented gradients. The direction target uses the exact updates of the selected sets. Backward-pass errors, approximate reciprocals, separately pre-normalized coordinates and rounded update comparisons exceed this scoring contract. [Numerical replay](check.txt)

## Conditioning the adaptive lower bound

On a perfect left neighbor the current outsider marks are independent of the entire panel. On a perfect right neighbor its insider marks have that independence. The two bad-panel assurance events that miss their respective marks thus have split masses $y_s\mu_{j,s}$ and $x_s\mu_{j+1,s}$. Here $s$ counts insider probes and $x_s,y_s$ are the corresponding hypergeometric miss probabilities. A coupled run on the same seed has identical replies until it probes a changed ID. Early decisions can be padded with distinct dummy probes and their original outcomes retained.

Conditional on the bad panel's two sorted score lists and its edge, separate relabelings act transitively on assignments. The conditional law is uniform on their Cartesian product. One can first draw ordinary values in each stratum, then insert the marked ranks at independent uniform positions. A completed ordinary assurance path with split $s$ misses every insertion with probability $x_sy_s$. This yields intersection mass $x_sy_sz_{j,s}$ with $\sum_s z_{j,s}\le1$. ID-dependent public heads remain available to the path. The conditioning is on the underlying scores, before observing that path's split.

For example, permute insider levels $3,5,7$ and outsider levels $1,2,4$ independently. Start with one insider. Probe an outsider next on seeing 5, and a second insider otherwise. On the resulting $1+1$ split, the chance of missing both marks is $2/3$. The fixed-split product would be $4/9$. Over all 36 labeled assignments the joint event has probability $2/9$, equal to the ordinary-stack split weight $1/2$ times $4/9$. [Enumeration](check.txt)

Weight the outsider-miss event by $\min(1,\eta/(x_sy_s))$, using weight one when the product vanishes. The weighted overlap costs at most $\eta$ at each edge. With unit perfect coverage $X_j=\sum_s x_s\mu_{j,s}$, this gives $R_j\ge X_{j+1}+\sum_s v_s\mu_{j,s}-\eta$, where $v_s=\min(y_s,\eta/x_s)$ for positive $x_s$ and $v_s=y_s$ otherwise. If every fixed failing panel met risk $1/20$, each such edge average would meet it too.

At 61 probes, $y_s=1/16-x_s/3$ and $\max x_sy_s=1/384$. Edge weights $1,3,9$ cancel the two interior terms. The remaining lower bound on worst risk is $1/16-1/384-(3/16)/39=275/4992>1/20$. Three edges use 70 levels. At 30 probes we independently certified each of the 17 shorter-chain steps by an affine minorant $v_s\ge m x_s+c$ with $m\le0$. Given $X_j\le U$, this certifies $\sum_s v_s\mu_{j,s}\ge mU+c$. Using exact rational lines and rounding each resulting upper bound upward reproduces all 17 endpoints, ending at $10^6X_{18}\le-579$. Seventeen edges use 234 levels. Both prefixes fit the same-function decoder. The longer-chain replays give $62149297/1240574400$ at 30 probes and $5/96$ at 61. [Finite-key audit](../finite-keys/review.md) · [Independent dual checks](check.py)

For the earlier finite decoder the query norm is $5/4$ and $3a_i+4b_i=5\tau_i$ gives the claimed full cosine. Its audit encloses each labeled row over all 1,064 levels and propagates each endpoint with the sign of the update coefficient. The resultant pair of boxes contains the actual pair of updates even when their underlying levels are dependent. The replay gives upper absolute cosines of 0.136665 raw and 0.080568 centered. Its ID 1, level 1 score words are `34800001` and `34800000` in the two coordinate orders. [Finite decoder replay](../finite-keys/check.txt)

The matching uniform splits are $9+22$ for five exchanges and $16+46$ for one exchange. Any failing recall panel supplies five displaced insiders and five winning outsiders. Seeing one of each exposes an inversion. Any direction failure here requires different top sets. For a **known** alphabet of $64+d$ distinct levels, a displaced insider at position 48 or lower and a winning outsider above $48+d$ can each be recognized by one observation. At $d\le9$ at least one of the ten marked recall witnesses is recognizable. The $8+22$ split gives risk at most $911/20304$ at cap 30. At $d\le1$ any exchange has such a witness and a uniform sample of 61 misses it with probability at most $3/64$. The smallest sufficient adversarial alphabet therefore remains in $[74,234]$ for recall and $[66,70]$ for each other target. This leaves the intermediate sizes and the finite-alphabet coverage curve below the caps open. [Alphabet limits](../finite-keys/review.md)

## Scope and replay

As framed by the local selection report, LESSER §6 asks when head gradients predict full rankings or update directions ahead of selection. Identical forward information and unit candidate norms permit opposite answers for these finite top-set goals. Parameter access, typical behavior of a pretrained model, training outcomes and elapsed savings require additional evidence. The T criterion also asks for deterministic individual cutoff decisions and a savings count under named conditions. That criterion remains open here. A follow-up for this oracle is to determine the least known alphabet that forces either cap. [Selection report](../../../tc-overnight/reports/selection.md) · [T criterion](../../../../records/b5b93d2d-6e5b-4679-92be-417d295592cf.md)

This internal Codex audit used the local checkout at `8e0069e1566e73d77940a5c363b619a09b0ceaa7` and the pinned working-tree files. The following commands ran serially under Python 3.11.15 with assertions enabled. All four upstream replays matched their stored output. The universal claims about adaptive policies and floating-point trees use the arguments above. [Pinned inputs](inputs.sha256) · [Output manifest](SHA256SUMS)

~~~sh
set -e
set -o pipefail
bundle=artifacts/tc-followup/reviews/same-function
finite=artifacts/tc-followup/reviews/finite-keys
probes=artifacts/tc-followup/probes
shasum -a 256 -c "$bundle/inputs.sha256"
shasum -a 256 -c "$finite/inputs.sha256"
(cd "$finite" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$probes/same_function.py" | cmp - "$probes/same_function.txt"
python3.11 -B "$probes/rounded.py" | cmp - "$probes/rounded.txt"
python3.11 -B "$probes/check_finite.py" | cmp - "$probes/check_finite.txt"
python3.11 -B "$finite/check.py" | cmp - "$finite/check.txt"
python3.11 -B "$bundle/check.py" | cmp - "$bundle/check.txt"
(cd "$bundle" && shasum -a 256 -c SHA256SUMS)
~~~
