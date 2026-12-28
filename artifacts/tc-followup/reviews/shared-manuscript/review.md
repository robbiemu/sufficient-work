# Internal review of *The price of sharing a rounded matrix*

**Supported within the stated contracts.** This Codex review covers the [revised draft](../../papers/shared.md) at SHA-256 `d87848f5b83b4bafe59c1b5abbf2b1ca117ce1d1efe5bedc54077f92c798eba8` against [OP4 revision 0585605a](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The [inputs](inputs.sha256) pin the evidence from `8e0069e1566e73d77940a5c363b619a09b0ceaa7` and the local follow-up. The initial draft `83d8bf135be6` left the activation menu change and the sharpness example ambiguous. I rechecked both, the zero-commutator cases, the paid menu and the contact wording after revision.

## Floors and supporting prices

Correct product means within each mode are essential to the integer second-moment bound. Its two nonnegative gaps must vanish separately at a nuclear minimum. Matching support follows from the row and column norms of a dual contraction. At the second floor the same reasoning applies to each first-product row block, with **one** private basis across blocks. The zero spectral projector preserves the weight image because every positive eigenspace lies in it. This justifies the lift even for deficient factors. The three-row example gives $3/8$ despite noncommuting output Grams.

For [trace contact](../../axes/commutator/README.md) with $K\ne0$, equality forces orthogonal nonzero columns and disjoint two-entry tilts of maximal length. Expanding in both orders forces the opposite Gram's extreme eigenvectors on each tilt. Each tilted block costs $s_i(\sqrt2-1)$ and forces a zero eigenvalue in its own Gram. Under the spectral test the normalized contractions $P,Q$ preserve lengths through both products on $\operatorname{im}K$. Anticommutation there gives $[P,Q]Pz=-2Qz$ and $[P,Q]Qz=2Pz$, proving invariance before splitting the planes. This explains both tests. With columns $(3,3)^\top/8,(j,-j)^\top/8$ against $\operatorname{diag}(1,1/2)$, both $j=0,1$ pass the singular-value test. Only $j=0$ permits contact. Appending a common zero row raises the threshold and breaks the test. The oblique example gives $2/5>24(\sqrt2-1)/25$. Compact outer axes exclude limiting deterministic contacts between knots. Mixing endpoints covers the declining segment when both Grams are singular.

## Every second budget

The [rank-four frame theorem](../../axes/five-axes/README.md) allows new axes per budget. Private contractions by transposition followed by a common contraction preserve the two bounds in the required direction. Compactness and second-task singular alignment give a minimizer at every $B\ge N_2$. With one extra row the operator bound applies to each full column individually. The [circulation](../../axes/hyperplane/cuts.md) uses one shared state law and can join private choices conditionally on it. The image and row-space completions fit because $c-r\le k-a$. At full row rank of $A$ one may instead use identity pivots throughout. This argument makes no claim about realizing every unreduced embedding at higher codimension.

For a fresh check use four columns $(e_i,t_i,-(1+t_i)/2)^\top/4$ with $t=(-2,1,0,1/2)$, two per task. Take these columns as $A$ and split the identity into the input blocks. The squared column norms sum to $181/256$. Reflect using the dependency $(1,1,1,1,1,2)/3$ and delete row six. Row one now has coefficients $(11,1,6,-9)/19$ on the other four. The [check](check.py) verifies the column Gram, then all 28 atoms from the sampler on 16 shared states. Rational bounds prove positive masses. Separate radical coefficients cancel in every scalar and product mean and second moment. The attained losses $339/320,191/256$ concern these axes. The [simplex endpoint](../../axes/simplex-price.md) instead uses joint rank 14 and 980 bits. The lower bound $1/2560$ on its compression penalty follows from $0.05/128$. Necessity of a fifth axis for two products at joint rank four remains open.

The flat-spectrum allocation uses deterministic axes. The unequal-scale polygon uses conditional mixing. Its contact statement classifies costs, allowing tied switches. I checked the [bounded-angle factors](../ratio-local/review.md) and tie hypotheses against the reviewed result. In the [small enumeration](check.txt), the whole-plane minima of $E_1+E_2$ occur at second excesses $2/35,36/455,46/455$. The paid menu describes the outer axes. The inner change can depend on the observed inputs without being sent. For [averaged means](../shared-capacity/review.md), equality gives commuting selectors per draw. Their averages can fail to commute. The width hypothesis and the two-mode small-product construction are separate sufficient tests.

## Measurement scope

I compared the [timed driver](../../frontier/run.py), census checks and [earlier replay](../old-replay/review.md). Prefix pruning needs identical suffix choices. The census audit checks strict chord gaps, excluding merely collinear points. The recorded counts agree on 120 eligible projections, all 168 tiled completions and 37 with unsupported optima. The seven new receipts match the seven prior stops and report 784,791 points. Combining old and new work exceeds the original cap on each. Capture, table construction and the seven later case intervals give 24.682, 45.045 and 40.081 seconds respectively.

The [bank comparison](../../../tc-overnight/reports/fusion.md) changes the activation menu. Only 00 and 11 are reachable at the first query/key/value bank. I checked all saved local actions against the permitted pairs, the two fixed payload totals, the receipt hashes and the rounded deterministic extrema 20.96446 and 178.76635. This uses isolated errors on unequal payloads. I did not acquire weights, rebuild large curves, rerun timings or check remote links. The [previous audit](../lookup/review.md) supplies a separate global scan.

This supports specific correlated-rounding and clipping results. General overload, vector and nested-lattice converses under charged descriptions remain open. Can two omitted rows always be handled at a minimizing frame by changing the pivots or the inner gauge?

Run from the repository root with Python 3.11.15.

~~~sh
set -e -o pipefail
q=artifacts/tc-followup/reviews/shared-manuscript
shasum -a 256 -c "$q/inputs.sha256"
(cd "$q" && shasum -a 256 -c SHA256SUMS)
python3.11 -B "$q/check.py" | diff -u "$q/check.txt" -
~~~
