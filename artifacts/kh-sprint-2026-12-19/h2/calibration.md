# Were the calibrated Walsh masks the intended real-arithmetic choices?

**Yes on both stored banks under the arithmetic assumptions below.** All 240 prefix comparisons are separated, and the resulting signs match the masks used in every dyadic fit. The [original H2 result](README.md) uses a level-by-level schedule. This checks that schedule. A depth-first sweep need not give the same choices. This is a post-fit audit, with no change to the frozen fitting budget or the held-out verdict.

| Bank | Rows of 128 | Decisions | Smallest larger / smaller score minus one | Crest limit | Group and mask checks |
| --- | ---: | ---: | ---: | ---: | ---: |
| MLP | 80,640 | 120 | 0.00000449120 | 34 | 1,209,600 |
| Attention | 13,824 | 120 | 0.00004147819 | 31 | 110,592 |

There were no crest violations. The attention failure on held-out layer output therefore coexists with verified calibration crest control. The peak and layer criteria measure different quantities.

## Three checks

1. [Independent numerical replay](check_calibration.py) rebuilds each child's signed Walsh values from an explicit parity matrix. For each pair it accumulates the weighted matrix of all cross-products of the children's coshes. Summing its diagonals indexed by XOR with each shift gives every full score up to a common positive divisor. Comparing the means on the two remaining half intervals implements each prefix choice. This uses the stored FP32 rows and a separate normalization. It recovered both masks. [Receipt](calibration.json)
2. The same script checked the stored-input crest inequalities for all 15 MLP and eight attention masks. For each group, rescale the exact FP32 row by a power of two to a peak at most $2^{23}$ and round to integers $q_j$ with errors at most $1/2$. The unnormalized signed peak is at most the peak for $q$ plus 64. The energy is at least $\sum_j(q_j^2-|q_j|)$. All signed partial sums on $q$ have magnitude at most $2^{30}$, so ordinary binary64 products with signs and sums are exact integers, and both squared comparisons fit signed 64-bit integers. The script uses a direct integer comparison in units of $2^{-149}$ for unresolved groups. No such fallback was needed. This check is homogeneous and certifies the stated integer limits.
3. [Bounded-error replay](certify_shifts.py) avoids both library cosh and the running product divisions of the [timed implementation](../../../scripts/replay_hadamard_signs.py). It computes raw signed sums before normalizing, evaluates cosh by polynomial arithmetic, and rebuilds the outside product from disjoint blocks. [All comparison scores](shifts.json) are recorded as exact hexadecimal binary64 values.

## Why the comparison intervals suffice

Assume binary32 inputs widened exactly, round-to-nearest binary64 elementary operations, finite ordinary sums of the indicated terms and no reassociation changing the mathematical expressions. For the crest dot products assume ordinary products and sums, including optional fused multiply-add, without reduced precision. The shift certificate itself uses no matrix-multiplication library. It uses elementwise additions, subtractions, products, divisions and sum reductions. In the estimates below a positive rounded elementary result has absolute log ratio to its exact value less than $2^{-52}$. For a sum of positive numbers, bounds on the log ratios of the inputs pass to the sum by taking their maximum. Along products those bounds add. Summation in any binary order costs at most one rounding per addition on the longest path.

**Input and normalization.** Put $\theta=2\log(256g)$ for $g$ group rows. Reduce the logarithm to a power of two and a factor in $[1,2]$. For either argument $x$, set $t=(x-1)/(x+1)$. The rational sum $2\sum_{j=1,3,\dots,63}t^j/j$ bounds $\log x$ from below, and adding $2t^{65}/(65(1-t^2))$ bounds it from above. The code checks $1<\theta<36$ and absolute error below $2^{-40}$ for the binary64 approximation.

Let $E$ be exact row energy. Squaring binary32 entries in binary64 is exact, so the computed energy has absolute log error below $2^{-45}$ if $E>0$. Zero rows give cosh one. For any fixed path so far, a child coordinate $y$ is a signed sum of at most 64 entries. The implemented additions and subtractions give
$$
|\widehat y-y|\le (e^{64\cdot 2^{-52}}-1)\sum_j|x_j| < 2^{-41}\sqrt E.
$$
Here expand each path of the sum tree and use $\sum |x_j|\le 8\sqrt E$ on the participating entries. The binary32 lattice ensures nonzero partial sums have magnitude at least $2^{-149}$. Rounding an addition on that lattice to binary64 preserves membership in the lattice. All nonzero squares, divisions and Horner products here stay normal. For example $2^{-298}\le E<2^{263}$ on nonzero rows and a nonzero $\widehat y^2/\widehat E$ is above $2^{-563}$. No power of this last small quantity is formed separately.

The replay uses $z=\mathrm{fl}((\widehat y^2/\widehat E)\widehat\theta/64)$, checking $0\le z\le49$. Before the error in $y$, the combined absolute log error of the factor multiplying $\widehat y^2$ is below $2^{-38}$, including the arithmetic. Since $|y|/\sqrt E\le8$ and $\sqrt\theta\le6$,
$$
\left|8\sqrt z-|y|\sqrt{\theta/E}\right|
\le 6\cdot 2^{-41}+6(8+2^{-41})(e^{2^{-39}}-1)<2^{-32}.
$$
This also bounds the absolute log error of the corresponding cosh because the derivative of log cosh has magnitude at most one.

**Polynomial.** For $\cosh\sqrt z$ keep the terms through $z^{28}/56!$. The tail is below $2^{-89}$ by $7^{58}/58!<2^{-90}$ and successive ratios at most $49/(59\cdot60)$. Horner evaluation with positive additions, products and divisions contributes at most $84\cdot2^{-52}$ in absolute log error. All intermediates are bounded, for instance by the corresponding positive series at $z=49$ before rounding. Use $a\mapsto2a^2-1$ three times. For $a\ge1$ its derivative in log coordinates is $4a^2/(2a^2-1)\le4$. The rounded square and final subtraction add less than $4\cdot2^{-52}$ in absolute log error per step since $2a^2/(2a^2-1)\le2$, doubling is exact and the rounded square stays at least one. The three steps contribute, including their propagated input error, less than $2^{-38}$. Together the moment error per child entry is below $2^{-31}$ in absolute log ratio.

**Decisions.** At child width $n$, split the spectra into $c=2,4,\ldots,n$ equal consecutive prefix cells. Conditional averaging over the remaining suffix shifts pairs every suffix with every other one uniformly. Consequently multiplying the two cell sums paired by XOR and summing over prefixes and rows with the outside weight gives the correct comparison up to a common positive factor. Width-one shifts are forced. Each branch total multiplies moments from at most 64 disjoint blocks. A path through the means and products adds fewer than $2^{14}$ rounding steps apart from the final nonnegative reduction of at most $80640\cdot64<2^{23}$ terms. The absolute log error of each score is therefore below
$$
64\cdot2^{-31}+(2^{14}+2^{23})2^{-52}<2^{-23}.
$$
All magnitudes fit binary64. In particular each row product of coshes is at most $\exp(6\sum_j |x_j|/\sqrt E)\le\exp(6\sqrt{128})$ before rounding, by disjointness. Cell sums and the bank sum introduce only the indicated finite multiplicities.

The verifier compares the saved scores as exact rationals and requires larger / smaller $>1+2^{-20}$. Since $\log(1+2^{-20})>2\cdot2^{-23}$, this certifies the order for the ideal scores. Induct on the prefix decisions, then on the merges, with the actual earlier signs. The resulting masks match the frozen ones. The original fit saved final signs rather than the internal floating-point comparisons. This proves the identity of its outputs with the intended real masks on these inputs, without asserting it used identical internal rounding.

## Reproduction

From the repository root, `python3 -B artifacts/kh-sprint-2026-12-19/h2/verify_shifts.py` checks the source and input pins, the temperatures, branch order, margins, reconstruction in both directions between masks and shifts, original fits and crest counts. Adding the two branch scores must also recover the preceding winner up to a common normalization. At a new merge of width $n$ per child, multiply the previous full score by $n^2$ and divide by the preceding child width. At another prefix bit use the previous score unchanged. The worst relative discrepancy over 238 transitions was below $2.74\cdot10^{-16}$. The script tests rejection of trailing nulls and inconsistent rescalings. It cannot establish the origin of the scores without recomputing them. To recompute them use [the original archived bank](README.md#checks-and-reproduction) on Spark with fresh output paths, isolated caches and enough available memory.

```sh
h=artifacts/kh-sprint-2026-12-19/h2
python -B "$h/check_calibration.py" bank "$h/fit.json" > "$out/calibration.json"
python -B "$h/certify_shifts.py" bank "$h/fit.json" > "$out/shifts.json"
```

The standalone single-thread checks on Spark used Python 3.12.3 and NumPy 2.5.1. Whole-process times were 2.51 and 2.64 seconds, with maximum RSS of 255,764 and 668,528 KiB respectively. Both ran after selection and evaluation. Their costs would be additional if required in deployment. Neither test needs the weights or the evaluation tensors.
