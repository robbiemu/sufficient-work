# Finite checks of the new sampling components

These checks isolate two parts of the broader search. They do not implement the
general 128-dimensional geometric index or measure a native decoder workload.

## Skipping a population without constructing a huge rational power

[gaps.py](gaps.py) samples independent Bernoulli subsets by exact geometric gaps.
For inclusion probability `p` and `u` remaining slots, a fresh uniform is compared
with `(1-p)**u`. An empty suffix ends immediately. Otherwise binary search finds
the number of failures before the next success. Every power comparison uses
outward rounded integer products; it never constructs the denominator of the
exact rational power. Uniform bits are retained if a comparison needs refinement.
The exact infinite-bit boundary cases have probability zero. The mathematical
source consists of independent fair bits; `random.Random` supplies reproducible
fixture bytes and does not establish that mathematical source assumption.

The proof of the expected bit cost is in the
[canonical sampler](../canonical/proof.md#sampling-one-tape-progressively).
At working precision `r`, a power with exponent at most `u` has interval width
at most `(3u-2)*2**(-r)`. A union bound over the fixed CDF boundaries gives a
geometric precision tail after `O(log(u+1))` bits. Each gap therefore takes
expected polynomial work in the input bit lengths and `log(u+1)`. Conditional
on the history before each requested gap, this bound is uniform. Summing over
the actual requests charges one gap per hit plus at most one terminal gap.

The [independent decision check](check_gaps.py) compares 112 power enclosures
with exact rational powers and 5,112 inverse-CDF decisions with a direct scan
of the exact finite CDF. It also exercises populations up to `2**200` at
`p=3/n`; no array with one entry per population member is allocated.

| Population | Hits on the fixed fixture tape | Source bytes | Peak working precision |
| --- | ---: | ---: | ---: |
| `2**20` | 5 | 128 | 71 bits |
| `2**60` | 1 | 128 | 191 bits |
| `2**120` | 3 | 256 | 371 bits |
| `2**200` | 1 | 256 | 611 bits |

The source is read forward in 128-byte lines. These are random-source bytes
only; an attention reader must also pay its index, row addresses, keys and
values. The hit counts are particular replay outcomes, not confidence bounds.
[Receipt](gap-check.json)

## Exact finite probability laws for the fixed-threshold issuer

[check_issuer.py](check_issuer.py) enumerates every positive-probability sample
on nine small rational-weight fixtures, totaling 143 masks. It checks the HT
mean and variance identities, denominator and centered-vector second moments,
and the coefficient-loss inequalities on every mask. On the good-event masks
it checks the derived ratio error and the actual issued FP32 error. A separate
neighbor comparison verifies each rounded word. The values include signed
cancellation, the smallest and largest finite BF16 values, a rare nonzero value,
and an input with a positive-probability zero denominator after truncation.

The fixtures intentionally include thresholds larger than the theorem's
prescribed choice. Those cases stress the moment and per-tape arithmetic
identities and can have a high output-failure probability. Their empirical
success rate is not used to validate the theorem's failure budget. The proof
selects its threshold from the paid upper mass before drawing any marks.
[The fixed-threshold certificate](../scope/one-level.md)

Two scalar inequalities are checked entirely with rational arithmetic:

\[
  \Pr(\text{any head fails}) < 8481/262144 < 0.05,
  \qquad
  \|x-o\|/M < 12972731/275250850 < 0.048
\]

on the stated good event for the second inequality. A separate exact tie
example has squared FP32 rounding error divided by `M**2` equal to `2**(-17)`.
It explains why the smallest BF16 values still require care when the result is
rounded to FP32. [Receipt](issuer-check.json) ·
[Independent review and additional cases](../review/issuer/review.md)

## Reproduce

Use assertion-enabled Python from the repository root. The gap check uses the
standard library. The issuer check imports the existing checked FP32 converter
from the adjacent dyadic package, whose imports also require NumPy. The deposit
used CPython 3.12.16 and NumPy 2.3.5.

```sh
python3 -B artifacts/kv-cache-reuse/li-k-search/prototype/check_gaps.py
python3 -B artifacts/kv-cache-reuse/li-k-search/prototype/check_issuer.py
```

Each command regenerates its receipt and compares it to the deposited JSON.
The explicit `--write` option replaces that receipt for an intentional new
revision. The separate reviewer checks are linked from the research-round
overview and retain their own evidence.
