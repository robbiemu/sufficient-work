# Native flat transforms at one state

26 December 2026. This independent internal Codex check supports the
[fixed-format result](../../lattices/native.md) and reproduces the
[norm decisions](../../calibration/native.py) at the revisions in
[inputs.sha256](inputs.sha256). It supplies no human or outside-author
review.

## Price and range

Under the [finite-shift assumptions](../../lattices/finite-shifts.md)
a midpoint forces variance at least $1/4$ in step units. The one-state
private law attains this throughout the two boxes. Uncorrelated errors
within each row or column and independence between factors give second
moment floors $pI=(m/4)I$ and $qI=8d^2I$ in the trace expansion.
Use $\sigma^2=pq$, weight center $O\sqrt p M$ and input centers
$X_i/\sqrt p$. Minimizing over $X_i$ by ridge regression, including
the unpriced batch, gives the lower losses at $G=MM^\top$

$$
64\sigma^2+\sigma^2\operatorname{tr}G+
\operatorname{tr}\big[C_i C_i^\top(I+G)^{-1}\big].
$$

In an eigenbasis of the priced output covariance the diagonal of the
inverse is at least the reciprocal of the diagonal by Cauchy–Schwarz.
Diagonal $G$ with entries $z_j=(\tau_j/\sigma-1)_+$ attains the bound
and (27). Its rank is at most 64 and its image lies in the image of $A$,
so both maps in the [ridge construction](../../lattices/shrink.md) exist.
The loss pair varies continuously with the spectral function $G$.
Comparing two priced optima makes the second loss nondecreasing with
price on the first. For $B=D_2(0)$ the support quotient lies between
$D_1(t)$ and $D_1(0)$ as $t$ decreases to zero. For intermediate budgets
choose $D_2(t)=B$ and above the range use $t=1$. Signs may change with
the budget. For $64\sigma\le f$ and mixed energy $E$, concavity of
$x-(\sqrt x-\sigma)_+^2$ on the 64 padded squared singular values
gives $h(t)\le16\sigma\sqrt E\le E/4$. Taking $B=\|C_2\|_F^2/4$
gives the simultaneous quarter claim.

Writing $P=pu$ and $Z=\sum z_j$, the active count $j$ gives
$Z\le\sqrt j F/\sigma-j$. At $\sigma=PF/[8(49+P)]$ with $F>0$
the ratio $F/\sigma\ge16$, so the maximum occurs at 64. Thus
$PZ/64\le49$ there and at every larger step. For $F=0$, $Z=0$.
The inner signed Hadamard equalizes scaled weight column lengths to
$\sqrt{pZ/64}$. Its input sign union costs at most
$2\cdot64^2\exp(-32v)<1/2$, with $v=2429/8000$. The filter norm
is at most $1/2$, so the second part of (28) gives
$\sqrt v c/(2\sqrt p)\le127d$. These signs can be fixed first.

## Cubic bound and transform charge

Each normalized outer coordinate then has sign coefficients of squared
sum one after scaling by $\sqrt m$. For $\phi=(\,\cdot-c_0)_+^3$,
the derivative of the symmetric average at offsets $\pm\sqrt t$
is half the interval average of $6(\,\cdot-c_0)_+$. Pairing points
equidistant from the center proves monotonicity of that average and
continuity at zero. Jensen conditional on all other terms therefore
permits Gaussian replacement of each independent sign. Removing
$\exp(-y^2/2)$ in the upper tail integral leaves $6/c_0^4$, doubled
by symmetry. The stated Taylor truncation and $5/2$ both lower-bound
denominator factors. Horner evaluation with exact fractions confirms
the three union bounds below 0.864, 0.873 and 0.883. Each preceding
hundredth exceeds 0.9 in the rational test. The denominator increases
for $x\ge3$. Fresh verified trials take at most ten in expectation.
The basic exponential test uses $\exp(347/500)>2$. For the cubic rule
the two coefficients are below $0.0145$ and $0.0062$. Since $c\le F$
and $64(257/256)(1.07)(0.0145)<1$, the stated sufficient ratio works
when the requested step is in range.

The [check](check.py) builds each small Paley block using Euler's
criterion, compares it with the implementation and checks factor row
distances equal half the order. The Sylvester factors use parity of
binary dot products. Orthogonality multiplies under tensor products.
At heights 128, 896 and 4864 the stated addition bounds are 896,
28,672 and 393,984 per vector, plus signs and normalization. Charge
64 vectors per outer attempt and 64 at decoding, the public block
setup and storage, original products, price and center work, private
draws and the $64^2m$ decoder multiply-adds. The fixed convention
needs $16+m+4(64m)+8(64^2)$ bits. Choosing a decoder per instance
would require accounting for that choice.

## Sharp boundary and replay

Take $A=I_{128}$ and two disjoint 32-column coordinate blocks scaled
by $128\sqrt2$. At the passing header $d=1$, $F=f=1024=64\sigma$.
At half price all 64 singular values are 128 and $z_j=7$.
The two losses coincide at $262144=F^2/4$. The next larger header
$257/256$ multiplies this supporting value by $257/256$, excluding
simultaneous quarter error. With the first 64 coordinate axes as
the frame and both sign vectors all positive, the first weight entry
has square $32\cdot7\cdot64/128=112>49$. The sign check matters.

| Sufficient test | Development | Comparison | Total |
| --- | ---: | ---: | ---: |
| Basic | 10/14 | 109/154 | 119/168 |
| Cubic | 14/14 | 154/154 | 168/168 |

I inverted the two range inequalities, scanned the exponent and
significand separately in integer units of $2^{-136}$ and compared
all 336 headers, variances, flags and sizes with the implementation.
[Reported](../../calibration/native.txt) partitions and failed indices
agree exactly. Bound summaries agree within $10^{-14}$. Each rule
charged 83,668,608 bits against 311,427,072 raw 16-bit output bits.
Every header was available. No constant floor alone excluded a quarter
target. A failed sufficient test leaves feasibility open.

This post hoc check accepts archived scalar norms and uses no model,
factor, spectral or timing replay. It supports expected losses on the
two supplied batches at fixed passing headers. [GaugeFloors](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md)
still asks about wider couplings, clipping, codebooks and overload.
[C4](../../../../records/c6996cc8-c36b-422c-881b-dab42beecb1e.md)
requires product preservation and [C](../../../../records/6a4393e6-ff85-476e-85d5-4e6aa305c9b8.md)
requires sketch comparisons. A further question is how far the box
conditions can be weakened for this fixed decoder.

From the repository root, with Python 3.11.15 and no seed, run

```sh
shasum -a 256 -c artifacts/tc-followup/reviews/native-proof/inputs.sha256
cd artifacts/tc-followup/reviews/native-proof
shasum -a 256 -c SHA256SUMS
python3.11 -B check.py | diff -u check.txt -
```

[Transcript](check.txt) header digests cover 168 two-byte unsigned
big-endian words in saved position order for each test.
