# Independent audit of one-bit scalar product distortion

**Verdict.** The [revised proof](../../shared/theory/one-bit-moments.md) is supported under its stated source, rate and information assumptions. I found no remaining mathematical objection. The revision makes the quantifier order explicit and checks the fair sign within each magnitude and request-sign cell. [Input hashes](inputs.sha256) pin the proof, its replay and the scope references. This is a Codex proof audit and finite computation.

## What the bit buys

Write the losses in the proof's order. For either target, choosing zero costs an extra $2Z-1\ge1/2$ over the correct sign. Choosing the wrong sign costs an extra $4Z$. These pointwise comparisons give both individual floors $d_0$.

The four allocations with $ade\le2$ store at most four ternary words plus the split. When $a=1$, at least one prediction is constant, hence its extra mean cost is at least $\mathbb E(2Z-1)\ge1/2$ by the zero target means. When $a=2$, both private words are constant. A zero word has the same lower bound. With either shared sign missing, the first prediction misses a sign required on half the draws conditional on $(Z,S)$, giving at least $1/4$ extra in expectation. All these bounds exceed $C\le3/16$.

With both shared signs and nonzero private words, the prediction signs have fixed relative parity. The least sum penalty is $4Z$ when this parity disagrees with $S$, zero otherwise. Conditional on $Z$, matching the more likely positive sign gives mean penalty $C$ after averaging. Thus $D_1+D_2\ge2d_0+C$ for any joint randomization. The book with two shared signs and both private words $+1$ realizes the full segment from $(d_0+C,d_0)$ to $(d_0,d_0+C)$ by randomizing on negative requests alone. This includes the collapsed segment at $C=0$. The joint optimum is $\max(d_0,2d_0+C-B)$ for $B\ge d_0$. Smaller budgets are infeasible under either contract.

For separate access, fix all source-independent coins. When $a=1$, $\mathbb E[F\mid S]=0$ eliminates any first-loss gain from a private bit. When $a=2$, conditioning on $X$ gives the signed mean $X(1-2\Pr(S=-1\mid Z))$ of magnitude at least $87/128$. Its unique best ternary prediction is $R$. Averaging the coins preserves the bound. The deterministic shared nearest sign and singleton private words realize $(d_0+C,d_0)$, including when $S=-1$. Nearest lookup here uses each selected book. The joint interpolation uses freedom to depart from nearest lookup.

## What moments miss

For exponents $(a,b,c,d,e)$ on $(X,Y_1,Y_2,F,G)$, the reduced powers are $j=a+d+e$ on $RZ$ and $b+d$ on $S$. Independence kills odd $j$. At even $j$ with an odd sign exponent, the plus-minus difference is
$$
-\frac{1}{16L}\sum_i w_i x_i^{j/2}.
$$
Taking the leading coefficient in interpolation gives $\sum_i w_i x_i^k=0$ for $0\le k\le n-2$ and $\sum_i w_i x_i^{n-1}=1$. All moments through $2n-3\ge s$ therefore agree. The first distinguishing degree is exactly $2n-2$, witnessed by $FG^{2n-3}$. The sign marginal follows from the exponent zero identity. The individual targets have fair signs at each magnitude. The joint singular values are $(Z,1,1,Z,Z,\sqrt{2}Z)$.

The difference in weighted flip cost is $\sum_i w_i z_i/(8L)$. Vanishing would give an interpolant of degree at most $n-2$ to $\sqrt{x}$ on the $n$ distinct positive nodes. Repeated Rolle differentiation contradicts the nonvanishing derivative of order $n-1$, including $n=2$. Each law has $4n$ atoms. Evaluating the costs on an explicit conditional table takes linear arithmetic work, while forming all the products for the weights takes quadratic arithmetic work. These counts do not bound rational bit lengths.

For $s=2$, the normalized weights $(15,-28,13)/56$ give $d_0=88/3584$ and charges $389/3584,391/3584$. Both contracts give minima $477/3584,479/3584$ at the shared floor. The joint curves agree again at all $B\ge479/3584$. The separate curves remain distinct at every feasible budget.

**Boundary.** With $Z=3/4$ and negative mass $1/4$, outside the hypothesis, the conditional mean has magnitude $3/8$. A zero first private word and unchanged shared sign give the separate optimum $9/16$ at $B=1/16$, below the extrapolated $13/16$. The proof makes no sharpness claim about the conditional probability cutoff.

## Independent replay

I constructed [the independent check](check.py) before reading the supplied script. It uses rational arithmetic and integer-scaled loss pairs. For every ordered book, including repeated entries, it groups atoms by the varying sender's observation, adds the available loss segments and retains the efficient convex hull in $(D_2,D_1)$ order. This works because there is at most one varying field. A deterministic rule chooses one endpoint per observation. Mixtures realize the convex hull, and dominated points remain dominated under addition. To avoid allowing a free book change, the check requires that a single fixed book attain the entire efficient hull of the union. In the separate and nearest cases the optimum is one deterministic point.

The [output](check.txt) covers all 270 ordered books for 14 paired laws and four corner laws, with a separate check of the out-of-class example. It compares the five raw coordinates' monomials directly and checks the six squared singular values jointly. The [supplied check](../../shared/theory/check_one_bit_moments.py) also matched [its transcript](../../shared/theory/check_one_bit_moments.txt) exactly. It uses 108 books up to ordering and duplicate removal on eight laws, 72 attaining schedules and 16 moment pairs. These examples test the derivation. The proof provides the universal statements.

From the project root, using Python 3.11.15 for this audit, both comparisons should exit successfully with no differences.

```sh
set -o pipefail
audit=artifacts/tc-overnight/reviews/one-moment
theory=artifacts/tc-overnight/shared/theory
(cd "$audit" && shasum -a 256 -c SHA256SUMS)
shasum -a 256 -c "$audit/inputs.sha256"
export OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3.11 -B "$audit/check.py" | diff -u "$audit/check.txt" -
python3.11 -B "$theory/check_one_bit_moments.py" | diff -u "$theory/check_one_bit_moments.txt" -
```

## Settlement scope

This partially addresses [GaugeFloors revision 0585605a](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md). The sharp result uses scalar product books, no transform or overload field, exact reuse and one transmitted bit. A fixed finite degree of raw moments plus the listed marginal and spectral laws cannot determine the exact optimum uniformly over these dependent sources. Encoder-dependent [conditional moment sets](../../shared/theory/source-moments.md) use different information. The [matrix example](../../shared/theory/moment-budgets.md) addresses a different question about multiple prescribed budgets. These links provide context only. General vector codebooks, clipping, correlated rounding and nested quantization remain outside this audit. A natural follow-up is how the maximum possible gap at the common floor depends on the matched degree.
