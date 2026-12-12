# A five-batch FP32 attention issuer

Take five independent batches of 3,717 exact softmax row draws per head. Within each batch use fixed positive integer weights, 17 or 18, summing to 65,536. Form the coordinatewise median of the five exact batch means, and round each coordinate once to FP32. With four heads the probability that any output error exceeds 5% of its own original weighted RMS is less than \(0.049963\). This buys 18,585 categorical draws per head and needs no estimate of the value scale. [Exact sampler, inputs and cache costs](proof.md)

## A deterministic inequality for the coordinatewise median

**Lemma.** Let \(e_1,\ldots,e_g\) be arbitrary vectors in \(\mathbb R^d\), where \(g=2k-1\). Let \(z\) be their coordinatewise median. Write \(E_k(t_1,\ldots,t_g)=\sum_{|I|=k}\prod_{i\in I}t_i\) for the elementary symmetric polynomial. Then

\[
                 \|z\|_2^{2k}\le E_k(\|e_1\|_2^2,\ldots,\|e_g\|_2^2).
\]

**Proof.** The case \(T:=\|z\|_2^2=0\) follows by nonnegativity. For every coordinate \(j\) with \(z_j>0\), at least \(k\) of the \(e_{ij}\) are at least \(z_j\). For \(z_j<0\), at least \(k\) are at most \(z_j\). Choose any \(k\) such witnesses \(I_j\). Ties are permitted. Put

\[
              p_i=\frac1T\sum_{\{j:\,z_j\ne0,\ i\in I_j\}} z_j^2 .
\]

Then \(0\le p_i\le1\), \(\sum_i p_i=k\), and \(T p_i\le\|e_i\|_2^2\). On that capped simplex \(E_k(p)\ge1\). For \(k=1\) this is the sum constraint. For \(k\ge2\), fix two fractional coordinates, keeping their sum and every other coordinate constant. The only variable term in \(E_k\) is their product times \(E_{k-2}\) of the remaining coordinates, which is nonnegative, with \(E_0=1\). Moving the two to an endpoint of their feasible line interval minimizes their product and makes at least one integral. Repeating leaves at most one fractional coordinate, and the integer sum then forces all of them integral. The endpoint vector has exactly \(k\) ones, giving \(E_k=1\). This proves the inequality on the whole simplex. Monotonicity and homogeneity now give \(T^k\le E_k(Tp)\le E_k(\|e_i\|_2^2)\). \(\square\)

The witnesses may differ between coordinates. For example, with three vectors \((1,1,0),(1,0,1),(0,1,1)\), the median is \((1,1,1)\) and uses a different witness pair in each coordinate. Its left side is \(3^2=9\) and the right side is \(3\cdot2^2=12\). Thus the proof prices the Euclidean error without a union bound over coordinates. Taking \(k\) copies of one vector and \(k-1\) zero vectors attains equality.

## Independent batches and finite precision

Draw every batch independently under the given head's original softmax law. In batch \(i\), use nonnegative fixed weights \(\alpha_{ij}\) with sum one, and let \(a_i=\sum_j\alpha_{ij}^2\). For its exact weighted mean \(Y_i\) and dense attention \(o\),

\[
 \mathbb E(Y_i-o)=0,\qquad
 \mathbb E\|Y_i-o\|_2^2=a_i(M^2-\|o\|_2^2)\le a_i M^2 .
\]

The identities follow by independence within each batch. Since subtracting \(o\) commutes coordinatewise with a median, the lemma applies to \(e_i=Y_i-o\). The \(k\) factors in every term of \(E_k\) use *distinct* independent batches. Hence the exact median \(y\) satisfies

\[
          \mathbb E\|y-o\|_2^{2k}\le M^{2k}E_k(a_1,\ldots,a_g).
\]

This step needs only second moments of the individual draws. The median can be biased.

Every \(\alpha_{ij}\) used below is an integer multiple of \(2^{-16}\). Its weighted BF16 sum lies in \(2^{-149}\mathbb Z^d\). Each median coordinate equals one of the actual batch coordinates, even at a tie. Hence every subnormal coordinate is exactly representable as FP32, including either sign. Every coordinate stays in the finite BF16 box because each individual batch is a convex combination. A median vector need not belong to the joint convex hull. Coordinatewise containment is sufficient. An issuer stores the signed integers on this common grid, selects their median in each coordinate, and uses exact nearest-even rounding. On normal coordinates it has the relative bound \(u=2^{-24}\), including both sides of a power-of-two boundary. [FP32 proof and cancellation handling](proof.md#issuing-the-sample-mean)

Let \(r=(1/20-u)/(1+u)\). Then \(\|y-o\|_2\le rM\) implies \(\|\mathrm{RN}_{32}(y)-o\|_2\le M/20\). For \(M>0\), Markov's inequality applied to the \(2k\)-th power and a union bound on the four heads give

\[
          \Pr\{\text{at least one failed head}\}
          \le 4\, E_k(a_1,\ldots,a_g)/r^{2k}.
\]

For \(M=0\) all values vanish and the issuer emits zero. No head-to-head independence is required.

## Exact choices of weights

For an integer batch size \(1\le m\le Q=65,536\), write \(Q=dm+s\), \(0\le s<m\). Before sampling, assign weight \((d+1)/Q\) to the first \(s\) draws and \(d/Q\) to the others. The exact second-moment factor is

\[
 a(m)=\frac{(m-s)d^2+s(d+1)^2}{Q^2}.
\]

Among weights with this denominator and this batch size, transferring one unit from an entry to another at least two units smaller strictly decreases the sum of squares. Hence the displayed assignment minimizes that sum. For \(m<Q\), some weight has at least two units. Splitting it into two positive entries strictly decreases the sum of squares, so \(a(m+1)<a(m)\). For **equal batch sizes** the four-head bound is \(4\binom{g}{k}(a(m)/r^2)^k\). Exact rational comparisons at adjacent integers therefore determine the smallest equal batch size certified by this inequality. [Executable rational comparisons](check.py)

| Batches \(g\) | Draws per batch | Draws per head | Weights before division by 65,536 | Four-head failure bound, rounded up |
| ---: | ---: | ---: | --- | ---: |
| 1 | 32,768 | 32,768 | all 2 | 0.048829 |
| 3 | 8,192 | 24,576 | all 8 | 0.028611 |
| 5 | 4,096 | 20,480 | all 16 | 0.037254 |
| 3 | 6,211 | 18,633 | 3,426 entries of 11, others 10 | 0.049993 |
| 5 | 3,717 | 18,585 | 2,347 entries of 18, others 17 | 0.049963 |

At equal size 6,210 the three-batch bound exceeds \(0.0500087\). At equal size 3,716 the five-batch bound exceeds \(0.0500017\). These are boundaries of this sufficient inequality. With unequal sizes, one batch of 3,717 and four of 3,716 also pass, at 18,581 draws and a bound below \(0.049994\). The packed comparison uses the simpler 18,585-draw specification. Other estimators, couplings or sharper tail arguments can have different budgets.

Coordinatewise median-of-means estimation is established. Haris uses it with attention samples. Bertolotti, Russo, Schwiegelshohn and Shyam give dimension-free guarantees for multivariate mean estimation. Here the explicit elementary-symmetric estimate, fixed dyadic coefficients and exact FP32 rounding yield the displayed finite four-head constants on the original attention-weighted RMS scale. [Haris, Algorithm 2](https://proceedings.iclr.cc/paper_files/paper/2025/file/7620e67593bb2d2ce2eb2eb079678a3d-Paper-Conference.pdf) · [Bertolotti et al., NeurIPS 2025](https://proceedings.neurips.cc/paper_files/paper/2025/hash/bc5d08497a00b419cfee286c8fe812bb-Abstract-Conference.html)
