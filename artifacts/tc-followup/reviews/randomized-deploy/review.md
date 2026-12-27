# Randomized calibration and deployment

**Supports both sharp constants.** This internal check covers the
[randomized claim](../../moments/randomized.md) at the
[pinned revisions](inputs.sha256). Fix the algorithm, including any
independent seed distribution, and finite upper bounds $k,m$.
The law may depend on that algorithm. It is chosen before the realized
seed, samples and replies. One law generates all draws.

## Queries and samples

The revised integrability test works because each hard law has density
in $[\epsilon,2]$ relative to the reference. Integrability of the sign
difference alone would leave the intercept unchecked. A sign-independent
$1/x$ illustrates that problem.

For fixed external samples and seed, a dependent row has the same shift
relation since the centered dyadic indicators separate integrable
functions modulo constants on $I$. Thus the recursion for omitted
replies is common. Within each pivot case of (7), retain the case
indicator inside the integral. Successive one-dimensional substitutions
hold all earlier replies fixed, so each remaining coefficient is fixed
at its turn. The product of absolute pivots gives the determinant.
For fixed retained replies the pivot displacement tends to zero. The
reference pivots are interior almost surely even with adaptive selection
since there are countably many uniforms. Integrating the smaller density
over the disjoint union of cases gives overlap tending to one. This
argument requires no uniform conditioning bound on the matrices.

Write $w=|I|=1/8$ and $\alpha=1-2\epsilon$. For $s$ draws, removing
$\eta$ from their generation costs at most $sw\epsilon/2$ in TV on
each side by coupling their uniforms. The oracle retains $\eta$.
Only now can the query comparison use the original prior given samples.
Its pointwise TV bound integrates to $o_n(1)$ against reference data
and seed. The modified second data have density at most $2^s$, so the
same limit applies there. After this replacement both sides have a
common query kernel.

For the modified sample likelihoods $L_n$ under the reference,
$E L_n=1$, $E L_n^2=(1+w\alpha^2)^s$ and $E L_n L_j=1$ for $n\ne j$.
Indeed different digits are independent given active indices and
signs. Hence the uniform mixture has likelihood variance
$((1+w\alpha^2)^s-1)/N$. Together these steps bound actual mixture
TV by $sw\epsilon+o_N(1)$ for fixed $\epsilon$. A single digit alone
has one-draw TV $w\alpha/2$ after removing $\eta$.

## Prices and deployment

For the [separate books](../../moments/calibration.md), a missing first
sign costs at least $3/8$ in excess. A first-private bit lacks $R$ and
costs at least $3/4$. With both shared signs, switching on $p>1/2$
minimizes first loss even without the second constraint. Its second
excess is at most $8q=1/2<1-d_2$. At $B=1$ the optimal first excess
is therefore $4\int Z\min(p,1-p)$. Put $M=2\int_I Z=127/512$.
The excess is at least $M(1-\epsilon)$ in A and at most $3M\epsilon$
in D. Write $G=M(1-4\epsilon)$ for their separation.

* With $s=k$, any estimate pays a sum of absolute errors at least $G$
  on the common part of the record laws. This yields worst expected
  error at least $G(1-\mathrm{TV})/2$.
* With $s=k+1$, keep the last draw hidden until the policy is fixed.
  The realized squared loss is a common measurable function of the
  record, last draw and independent coins with range $[0,4]$. Its
  mean changes by at most $4\,\mathrm{TV}$. Consequently D mixture
  regret is at least $G-4\,\mathrm{TV}$, even when decisions use the
  new magnitude. This independently checks the deployment argument.

The original fixed-digit argument also works. After the conditional
query replacement its record law is dominated by $2^k$ times the
modified A law. The absolute digit integral is bounded by four and
tends to zero pointwise. Restoring the query kernel costs $o_n(1)$
and restoring samples costs at most $2k\epsilon$ in its expectation.

Take $N\to\infty$ first, then $\epsilon\downarrow0$. Prior averages
are bounded by the supremum of risks on fixed laws. The lower bounds
apply at one budget under either order of supremum and expectation.
For the matching upper bounds, summed excess is at least
$Q_0=4\ell^2q$ for every installation. Missing first signs and constant
second outputs each cost more. Matching orientations pay on reversals,
opposed orientations on agreements. The [zero-query rule](../../moments/policy.md)
costs at most $M$ first excess for $b\ge b_*=191/98304$ by
$Z(1-2f)=\min(Z,u)$. Below that switch point sending $R$ costs at
most $4q\le M+Q_0-b_*$. Thus both the optimum and that feasible
policy lie in $[(Q_0-b)_+,(Q_0-b)_++M]$. Its midpoint prices the curve.

## Replay

The [independent control](check.py) uses one training draw, one hidden
test draw and the modified sample laws with $\alpha=3/4$. It enumerates
digit cells exactly, letting the policy use the posterior majority
given training data and test magnitude. Regret goes from zero for one
candidate digit to $23241/262144$ for two. The supplied branch and
sample controls and [this transcript](check.txt) matched under Python
3.11.15. Run from the repository root.

~~~sh
set -e -o pipefail
r=artifacts/tc-followup/reviews/randomized-deploy
t=artifacts/tc-followup/moments
shasum -a 256 -c "$r/inputs.sha256"
(cd "$r" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$t/randomized.py" | cmp - "$t/randomized.txt"
python3.11 -B "$r/check.py" | cmp - "$r/check.txt"
~~~

The controls illustrate finite cases. The proof covers jointly
measurable adaptive single-draw expectations, bounded sample counts
and one independent deployment draw. This addresses the scalar
one-bit reuse case of [OP4](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md).
General vector and lattice books, clipping, transforms and
law-dependent side information remain outside this result.
