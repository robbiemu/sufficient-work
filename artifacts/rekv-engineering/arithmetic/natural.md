# Scalar CUDA completion for natural decoder inputs

[The optional completion](natural.py) reuses [the dense proof](proof.md).
It reduces the score depth and checks a norm bound to keep the common
path in FP32. [The CUDA tile kernel](natural.cu) shares raw BF16 K/V
loads across six heads in forced mode. Gated mode uses one head per
block by default so a single failed certificate reads only one head's
tiles. A [limited-grid version](dense_limited.py) of the broad fallback
then completes any head rejected by the norm test. The original
fallback remains available independently.

## Arithmetic

Assume the original visible K/V words satisfy the broad domain in
the dense proof. Write \(\kappa\le2^{20}\) for an upper bound on
\(\max_i\|k_i\|_2\). The default constructor inspects the words once,
sums their squares in FP64, takes the square root of the maximum and
inflates by \(1+2^{-16}\). Nonzero BF16 squares are exact and normal
in FP64, and this inflation exceeds the cost of 128 additions, the
square root and final multiplication. Alternatively, the caller can
supply the maximum of the certified **raw** key row fields from a
valid full seal. This option delegates the K/V checks to that seal.
An append or mutation must preserve these premises for **every**
visible row. Otherwise renew the validation and bound, or run the
original broad fallback which reads and checks the operands afresh.

Take \(u=2^{-24}\), \(\eta=2^{-149}\) and
\(\gamma_j=ju/(1-ju)\). Define
\[
 B=\min\{2^{32},2^{37}/\max(1,\kappa)^2\}.
\]
The FP32 kernel threshold is computed on the host as
\((1-2^{-10})B\) and narrowed to FP32. Assume ordinary binary64
setup arithmetic, including squaring to within \(2^{-20}\) relative
error. The stored threshold is at most \((1-2^{-11})B\), with
\(B\ge1/8\).

Each half-warp widens BF16 by shifting the raw bits into the high
half of an FP32 word. Each lane sums eight terms by RN FMA, followed
by four levels of XOR-shuffle addition. The computed query square
sum \(a\) is compared to the threshold on **each launch**. A nonfinite
query or overflow in this nonnegative sum fails the comparison.
Otherwise
\[
 a\ge(1-\gamma_{12})\|q\|_2^2-2^{10}\eta .
\]
This follows by expanding the summation tree into leafwise factors.
The additive pad covers the underflow charge of every FMA and
addition in the tree, with amplification below two. Acceptance
implies \(\|q\|_2^2\le B\), hence
\(\|q\|_2\kappa/\sqrt{128}\le 2^{15}\).
All score intermediates are finite on this branch.

Using the same dot with K and charging two further factors for the
temperature and scaling gives the absolute error bound
\[
 \gamma_{14}\frac{\sum_c |q_c k_{ic}|}{\sqrt{128}}+2^{10}\eta
 \le \gamma_{14}\,2^{15}+2^{10}\eta < 0.02735 .
\]
The softmax derivative bound in the dense proof therefore charges
at most \(0.02735 M\), where \(M=\max_i\|v_i\|_2\).

Here the emitted scores and pivots are FP32. A shift takes one
FP32 RN subtraction. The dense proof's four-factor exponential
estimate still applies, with precision loss bounded by three FP32
factors including the rounded logarithm and multiplication. Each
tile still has 64 rows and at most 1024 partials enter the merge.
The value sums use 16 FMAs per warp and two levels of addition
across warps. This is within the dense proof's allowance for
ordinary weighted sums. Its denominator, weighted-sum and BF16
return costs total less than \((0.00049+0.00392)M\).
The actual returned error is thus bounded by
\[
 (0.02735+0.00049+0.00392)M < (5/128) M < M/20 .
\]
Zero values give an exact zero vector. The uniform pressure for
the FP32 branch is \(5/128\) even in that case.

The first kernel snapshots one decision per head. The merge preserves
incoming passing words, writes the FP32 branch return or poisons
an unsupported head with NaNs and infinite pressure. With
\(\mathtt{broad=True}\) the broad fallback runs next. Its only
scheduling change is that block \(b\) processes tiles
\(b,b+\mathrm{gridSize},\ldots\) after the original pressure test.
Only block zero writes the decision. The same stream and
fresh-certificate requirements apply throughout.

## Development measurements

The [four-case receipt](natural-development.jsonl.gz) contains raw
samples, order, digests, pressures and per-head directed error
bounds. It uses only the sixth panel, group 0, offsets 0 and 36.
The hard cases are RULER seed 32, layer 0, and the benign cases
are PG-19 book 26239, layer 27. The one-head arm resets pressure for
head 0 on the first RULER case and head 3 on the second, matching the
sequential four-tile failures. PG-19 uses head 0 at both offsets as
a control. Other heads retain a checked broad return.

The table shows ranges over the two offsets of median CUDA-event
microseconds on GB10. All rows time resident CUDA graphs of the
completion alone, excluding construction, K/V validation, append,
packed reads and repair. The one-head graph includes a device copy
of the six pressures. The scalar graphs include both gated broad
launches. Warm measurements immediately replay the same graph before
timing. Scrubbed measurements first write a 64 MiB buffer.
There were six warmups and 24 rotated paired samples per case.

| Cases | Cache | Original, one head | Scalar, one head | Original, six heads | Scalar, six heads |
| --- | --- | ---: | ---: | ---: | ---: |
| RULER | Warm | 109.54–110.19 | 18.86–19.07 | 563.36–563.38 | 35.20–35.42 |
| RULER | Scrubbed | 132.85–135.89 | 123.49–124.98 | 566.67–567.01 | 129.22–130.32 |
| PG-19 | Warm | 43.42–43.66 | 19.02–19.09 | 181.36–182.67 | 35.42–35.44 |
| PG-19 | Scrubbed | 115.44–116.58 | 121.87–123.23 | 186.93–187.86 | 129.94–130.85 |

The default scalar route improved warm completion in all four cases.
Original one-head completion was faster on scrubbed PG-19. All
scalar heads met the FP32 threshold. Across the original and scalar
arms the maximum directed normalized error was below 0.000917.
Warm idle medians were 10.50–10.94 µs for the original, 6.75–6.91
µs for the limited-grid broad fallback and 7.84–8.29 µs for the
default scalar plus broad route. Reducing the scalar grid cap to 128
lowered idle cost to 6.69–6.88 µs and increased one-head time to
24.72–25.09 µs. The receipt also includes two-head sharing.

## Reproduction

Run from the repository root with the sixth panel in the directory
named by the shell variable `sixth`. Use a separate shared-library name
so the Python module remains importable. The [mixed dispatch checks](natural-check.txt)
include the Triton merge PTX digest and the operations of a separate
CUDA PTX export. As in the dense proof, correct compilation of the
stated operations is a premise.

~~~sh
a=artifacts/rekv-engineering/arithmetic
export PYTHONPATH=scripts:artifacts/rekv-engineering/panel
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
nvcc --cudart shared -fmad=false --ftz=false -shared -Xcompiler=-fPIC \
  -Xlinker=-rpath -Xlinker=/usr/local/cuda/lib64 -arch=sm_121 \
  "$a/natural.cu" -o /tmp/libnatural.so
python3 -B "$a/test_natural.py" /tmp/libnatural.so
python3 -B "$a/bench_natural.py" "$sixth" /tmp/libnatural.so
~~~
