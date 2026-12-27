# Internal audit of the six fixed-header choices

This internal Codex check reproduced the [census](../../calibration/summary.json) byte for byte. Across 168 projection pairs and six formats, the saved rational endpoints give **794 passes, 214 exclusions and no unresolved cases** at relative loss $1/4$. The [original sufficient screen](../../plans/lattices.md) guarantees 690 passes. The additive constant alone excludes 186. These checks use the [follow-up plan](../../plans/brackets.md) and [pinned inputs](inputs.sha256).

| Width | Weight bits | Sufficient | Constant excludes | Pass | Excluded | Pass and smaller than raw |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 4 | 1 | 113 | 48 | 120 | 48 |
| 64 | 6 | 139 | 0 | 166 | 2 | 166 |
| 64 | 8 | 168 | 0 | 168 | 0 | 168 |
| 256 | 4 | 48 | 73 | 76 | 92 | 0 |
| 256 | 6 | 166 | 0 | 168 | 0 | 0 |
| 256 | 8 | 168 | 0 | 168 | 0 | 0 |

The largest exact interval width rounds to $4.9434489011\cdot10^{-10}$ at position 4, layer 0 `gate_proj`, width 64 at four bits. The closest passing upper and failing lower endpoints are about 0.2465961662 and 0.2547683967, both at width 256 and four bits. Layer 21 `gate_proj` and `up_proj` account for both six-bit exclusions at width 64. Neither fails by the constant alone. Only position 115, layer 16 `o_proj` at 256 and four bits, changes outcome when comparing the numerical equal-price losses with the simultaneous certificate. The larger equal-price ratio is about 0.25258525. The certified upper endpoint is below 0.241848. [Output by split](check.txt)

## Independent checks and limits

[check.py](check.py) reads the 72 compressed receipts without importing experiment code. It checks all hashes connecting the capture, clipping, Gram and interval records, including local source digests, the build receipt, 96 bank pins and 168 baseline sketch pins. It matches the seven shapes and positions in every layer, validates exact Gram diagonals against both task energies and the maximum column norm, checks every stored floating Gram discrepancy, and tests each header and its predecessor against [(14)](../../lattices/width.md). Each decision uses the rational upper endpoint for inclusion and strict lower endpoint for exclusion. The 42 development samples agree on active rank with the saved equal-price proposals and their corresponding losses differ by at most $3.42\cdot10^{-12}$ in relative terms.

The maximum row norm comes from the [product computation](../../calibration/product_gram.py). It cannot be recovered from the small Gram alone. This review checks receipt consistency. It did not recapture the inputs, regenerate products, inspect the worker binary, repeat spectral searches or reprove the saved matrix inequalities for all trials. See the [certificate review](../brackets/review.md) and [strict matrix replay](../../calibration/validated.py). Reproducing the summary alone would leave an error in a saved trial matrix undetected if its endpoints were unchanged.

A scalar cross-check corroborates **697 passes and 202 exclusions** without using the endpoint values. The other 109 decisions need stronger evidence. In [(13)–(16)](../../lattices/width.md), let $E=\min_i\|C_i\|_F^2>0$ and $f(x)=x-(\sqrt{x}-\sigma)_+^2$. Then
$$
\frac{r\sigma^2+f(E)}{E}\le D^*\le
\frac{r\sigma^2+64 f(E/64)}{E}.
$$
At the price selecting the smaller task, concavity and $f(0)=0$ give $\sum f(x_j)\ge f(E)$ for the squared singular values. At any price their sum before applying $f$ is some $T\ge E$. Jensen gives $\sum f(x_j)\le64 f(T/64)$ with zero padding. The resulting upper ratio decreases with $T$. For $k=1,64$, the corresponding endpoint is at most a quarter precisely when $E>k\sigma^2$, $z=E-4(r-k)\sigma^2\ge0$ and $z^2\ge64k E\sigma^2$. This is a retrospective check. The original sufficient counts stand.

## Why the header matters

Take $A=I_{128}$, width 64 and four weight bits. In each 32-column batch put $256e_1$ in the first column and zeros elsewhere. Then $\gamma^2=0.347$ and (14) forces $\sigma\ge0.347\cdot128\cdot256/675>16$. Every header passing (14) fails the quarter target by the constant alone.

At the smaller representable step $d=3/2$, $\sigma=8$. Let $h$ be the flat unit vector with 64 entries $1/8$ and $p=128/12$. Use weight center $\sqrt{31p}\,e_1h^\top$ and input center $8\sqrt{31/p}\,h$ on the first column, zero elsewhere. The weight map is the center itself. The common input map sends $e_1$ to the input center divided by 256 and kills other axes. The maxima $\sqrt{31/6}$ and $\sqrt{31/p}$ fit the two cell limits. The product center is $248e_1$ on each active column. Noise constant, shared penalty, squared bias and input penalty in units of $8^2$ sum to $64+31+1+31$, giving **127/1024** on each task. A rejection at the prescribed header leaves room for a smaller step at the very same field widths.

## Accounting and scope

Choosing the smallest passing payload per pair yields 48 four-bit, 118 six-bit and two eight-bit choices, all at width 64. The reported 122,751,616 bits include 168 step headers. If the decoder knows the shapes and width, a fixed two-bit format tag per map brings this to **122,751,952 bits**. A three-bit tag covering all six formats gives 122,752,120. Both beat the 311,427,072-bit raw BF16 storage reference. These tag costs are sufficient. The payload minimum assumes the choices are already known. No comparison of output fidelity to BF16 follows.

The recorded 2.943 s for screens and samples reuse products from [clipping](../../plans/clipping.md). The additional Gram layers took 27.638 s including 19.816 s for products, 7.686 s for Grams and 0.128 s for reads. Certificate generation layers took 62.373 s including 9.173 s for estimates and 52.274 s for exact checks. The repeated Gram setup stamp is 1.791 s. Capture took 27.349 s and the two clipping setups 1.858 and 1.816 s. Layer totals exclude some setup, receipt writing and later verification. These nested clocks establish no end-to-end speed claim.

The [OP4 criterion](../../../../records/0585605a-3177-413b-bb21-54c7ccb3eab2.md) extends beyond this shared, biased linear encoding of two fixed batches with independent ideal dithers, no wrap and expected squared Frobenius losses. Future inputs, alternate couplings, clipping, finite precision randomness and other codebooks need separate analysis. A next question is how cheaply one can certify smaller steps by directly checking common center ranges.

## Reproduction

Run from the repository root. The independent check uses only Python 3.11. The summary imports NumPy. This run used Python 3.11.15 and NumPy 2.3.5.

~~~sh
set -eu
set -o pipefail
R=artifacts/tc-followup/reviews/bracket-census
C=artifacts/tc-followup/calibration
shasum -a 256 -c "$R/inputs.sha256"
python3.11 -B "$R/check.py" | diff -u "$R/check.txt" -
export PYTHONPATH="$HOME/.cache/uv/archive-v0/DfeU47SZjeN3ibpV"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3.11 -B - "$C" "$R" <<'PY'
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys

c = Path(sys.argv[1])
with TemporaryDirectory(dir=sys.argv[2]) as tmp:
    target = Path(tmp) / "summary.json"
    run([sys.executable, "-B", c / "summary.py", c, target], check=True)
    assert target.read_bytes() == (c / "summary.json").read_bytes()
PY
(cd "$R" && shasum -a 256 -c SHA256SUMS)
~~~
