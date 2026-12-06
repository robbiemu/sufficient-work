# On-device K10/V6 tile promotion

[`promotion.py`](promotion.py) prepares the twelve page fields consumed by
the [packed guard](../device/packed-guard-proof.md). The [integer reader
proof](../../rekv-solve/spark/integer/proof.md) covers a passing pressure
check. Here we bound the exact mathematical proxies defined by the stored
headers and bytes. Both operator modes satisfy the same reader contract.

## Publication and rejection

The reader owns contiguous CUDA storage for one group of at most 65,536
rows. The original BF16 keys and values have width 128. Each allocated
tile has four BF16 header vectors, two signed byte planes of shape
`[128,128]`, and four pages. Geometry is field-major with a stride of
`reader.pages = 4 * reader.tiles`. FP32 scales initially contain zeros or
valid bounds for the prior data.

`promote(reader, tile, count=1)` packs consecutive complete tiles and
measures their pages in two kernels. `promote_at(reader, position)` gates
both kernels on a resident, zero-based row index in capacity ending in
127 modulo 128. An invalid or non-boundary position leaves storage
untouched. The caller validates append order, rejects invalid appends,
and keeps the position fixed through both kernels. All rows of a promoted
tile must already be visible to the kernels. Order writes, both kernels,
publication of the sealed prefix, and reads on one stream. Preserve the
raw rows for repair and checked dense completion. No other tile's
payload or geometry changes.

For staggered promotion, fix a delay \(d\in\{0,\ldots,127\}\) per group.
At visible length \(n\) use the sealed prefix of
\(p(n)=\lfloor\max(n-d,0)/128\rfloor\) tiles, including at prefill.
On a valid append of absolute row \(r=n-1\), pass the adjusted index
\(r-d\) to `promote_at`. Check the original index against the cursor and
capacity **before** adjusting it. An invalid append must pass a negative
sentinel. The promotion predicate holds exactly when \(p(n)\) increases.
It seals tile \(p(n)-1\), whose last row \(r-d\) has already arrived.
Up to \(127+d\le254\) visible rows remain raw across at most two tiles.
Until promotion, read even a complete waiting tile from the original
BF16 rows with the raw page bounds. At promotion replace only its four
pages and maximize the scales. These rules retain bounds for every
visible row, including those in the next open tile. The same arithmetic
proof applies for any such delay.

The packer checks every word with the reader's BF16 admission test.
The compact path admits finite operands of magnitude at most \(2^{16}\)
on the \(2^{-55}\) grid. Unsupported words are replaced by zero only
inside the seal calculation. A failed word or header check sets
\(U=+\infty\) by atomic maximum. All subsequent scale updates preserve
this value. For positive mass, the pressure numerator then has an
infinite term. Invalid mass or a value lower bound below the floor
also prevents a pass. The shortcut for \(U=0\) cannot apply. Dense
completion must independently validate the original operands.

## Fitting and page layout

The fit follows the [host seal](../seal/seal.py), with BF16 nearest-even
headers snapped to the \(2^{-34}\) grid. As in the [host
proof](../seal/proof.md), the snapped numbers remain exactly representable
in BF16. The packer checks \(|\mu|\le 2^{16}\) and
\(0\le\sigma\le 2^{17}/h\), where \(h=512\) for keys and 32 for values.
It rounds and clips codes to \([-h,h-1]\). The two signed bytes are
\(\lfloor C_K/4\rfloor\) and \(4C_V+(C_K\bmod 4)\). Measurement
decodes these bytes and reloads the stored headers. Let
\(X'=\mu_X+\sigma_X C_X\) and \(E_X=X-X'\) coordinatewise.

| Fields | Quantity bounded on 32 rows |
|---|---|
| 0 | Maximum key proxy row norm and key intercept norm |
| 1 | Maximum original key row norm |
| 2, 3 | Maximum row norm and operator norm of \(V\) |
| 4, 5 | Same pair for \(E_K\) |
| 6, 7 | Same pair for \(E_V\) |
| 8, 9 | Same pair for \(C_K\) |
| 10, 11 | Same pair for \(E_K\operatorname{diag}(1/w)\), \(w_j=\max(\sigma_{K,j},2^{-34})\) |

## Residuals and scale endpoints

Assume IEEE binary32 nearest-even operations with unit roundoff
\(u=2^{-24}\), the indicated directed subtractions, and ordinary
reductions without reassociation of the surrounding expressions. The
launch disables FP fusion. The product \(p=\sigma c\) is exact in FP32
by the BF16 significand and code limits. For every entry the kernel
computes

\[
 l=\operatorname{RD}(\operatorname{RD}(x-\mu)-p),\qquad
 h=\operatorname{RU}(\operatorname{RU}(x-\mu)-p).
\]

Monotonicity yields \(l\le x-\mu-p\le h\). Let \(B\) be the signed
endpoint of larger absolute value. Then \(|E|\le |B|\) entrywise.
For the scaled pair use \(Y=\operatorname{RN}(B\operatorname{RN}(1/w))\),
so \(|E/w|\le (1-u)^{-2}|Y|\). For proxy row norms, rounding
\(\mu+p\) costs at most one inverse factor \((1-u)^{-1}\).

The unscaled nonzero entries are on the \(2^{-55}\) grid at magnitude
at most \(2^{18}\). Rounding in either direction preserves that grid
and these power-of-two limits. As \(2^{-34}\le w\le 2^8\), the nonzero
scaled entries have magnitude in \([2^{-63},2^{52}]\) by monotonicity
at the exact power-of-two endpoints. Every nonzero square is normal.
Even the sum over 4,096 entries is below \(2^{117}\).

For each matrix, sum the squares across 128 coordinates and take either
the maximum or the sum across 32 rows. Multiply the RN square root by
\(1+2^{-15}\) for an upper bound. Per leaf there are at most 159
roundings for the square and the two reductions. Including the square
root, final multiplication, and the inverse factors above, 170 factors
suffice since \((1+2^{-15})(1-u)^{170}>1\). The reverse inequality
\((1-2^{-15})(1+u)^{170}<1\) gives the lower bound for original value
rows. The upper estimates enclose both the intended row and Frobenius
norms and those of the matrix actually squared. The operator norm is at
most the Frobenius norm and at most \(\sqrt{32}\) times the maximum row
norm. Taking the smaller of the Frobenius bound and eight times the row
bound is therefore valid. The first ten fields are below \(2^{26}\) and
the last two below \(2^{60}\), using 64 times the respective entry limits
with the same margins. The original field cap applies to fields 0
through 9. The two scaled fields enter the score bound only through
minima with the ordinary key residual terms. On admitted inputs the
scaled query radius is below \(2^{25}\), so the extra products stay
below \(2^{85}\) and are finite. The operator bounds are paired with
their row bounds and retain the existing accepted-radius limits.

Every value page atomically maximizes three FP32 scales.

* \(U\) covers both original and proxy row norms. Include
  \((\|\mu_V\|+32\|\sigma_V\|)/128\) using the same upper norm routine
  for both vectors. The remaining addition fits the 170-factor allowance.
  This establishes the affine limit independently of the order of pages.
  The row contributions stay below \(2^{22}\) since
  \(\sqrt{128}\,2^{18}(1+2^{-15})(1+u)^{170}<2^{22}\).
  The header limits give a smaller bound for the affine contribution.
* \(V_*\) is a lower bound on the largest original value row norm.
* The coefficient uses an upper bound on \(V_*/20\). Each page inflates
  its lower endpoint times FP32 \(0.05\) by \(1+2^{-20}\), covering
  conversion and two roundings. The maximum covers the winning lower
  endpoint even if the atomics complete in different orders.

All-zero values retain zero endpoints. For \(U>0\) the reader rejects
compact pressure when \(V_*<2^{-34}\). A later larger row can clear
this floor condition. An infinite \(U\) remains sticky.

## Optional integer Gram powers

With `tight=True` a page also bounds the operator norm by four Gram
steps. The seal stores the smaller valid operator bound. This requires
exact signed INT8 products with INT32 accumulation as in the integer
reader. There is no floating-point matrix multiplication.

At each step let \(X\) be the signed FP32 matrix being measured, with 32
rows and 128 or 32 columns. Let \(s\) be the largest power of two at
most its peak magnitude, or one for the zero matrix. Form
\(Q=\operatorname{rint}(2^{13}X/s)\) and \(A=2^{-13}Q\). The scaling
is exact. At the first step its nonzero results are at least
\(2^{-63+13-52}=2^{-102}\). The later steps have a narrower range.
Thus \(|Q|\le 2^{14}\) and

\[
 \|X/s-A\|_{\rm op}\le\|X/s-A\|_F\le64\,2^{-14}=2^{-8}.
\]

Split \(Q=256H+L\) with \(|H|\le64\) and \(-128\le L\le127\).
Compute \(HH^\mathsf{T}, HL^\mathsf{T}, LL^\mathsf{T}\) in integers.
Define

\[
 J=256HH^\mathsf{T}+HL^\mathsf{T}+LH^\mathsf{T},\qquad
 AA^\mathsf{T}=2^{-18}J+2^{-26}LL^\mathsf{T}.
\]

Each integer partial sum is safe. Entrywise \(|J|\le2^{27}+2^{21}<2^{28}\)
and \(|LL^\mathsf{T}|\le2^{21}\). Conversion of \(LL^\mathsf{T}\) is
exact. Conversion of \(J\) costs less than \(2^{-14}\) after scaling.
The final FP32 addition costs less than \(2^{-14}\) since each exact
Gram entry has magnitude at most 512. The computed matrix \(G\) is
on the \(2^{-26}\) grid with magnitude below \(2^{10}\), closing the
range argument for the next step. Its operator error is bounded by
the Frobenius error, at most \(32\,2^{-13}=2^{-8}\).

Given an upper bound \(b\) on \(\|G\|_{\rm op}\), the preceding
matrix satisfies

\[
 \|X\|_{\rm op}\le s\left(\sqrt{b+2^{-8}}+2^{-8}\right).
\]

Start with the upper Frobenius norm of the fourth Gram and apply this
formula in reverse order. The extra factor \(1+2^{-20}\) at each step
covers two additions, a square root and a multiplication. Power-of-two
rescaling is exact. The final Gram bound starts below \(2^{16}\).
The inner three steps preserve a bound below \(2^{22}\) since
\(s\le2^{10}\), and the last step stays below \(2^{64}\).

### Accounting for the signed residual

Entrywise domination alone is insufficient for a signed operator norm.
For residuals, let \(T\) be the target matrix and \(X\) the signed
matrix used by the Gram routine. Compute the interval width
\(D=\operatorname{RN}(h-l)\), also multiplying by the rounded
reciprocal of \(w\) in the scaled case. Widths before scaling are at
most \(2^{19}\) and nonzero widths are at least \(2^{-55}\).
The distance to the chosen endpoint is at most the interval width.
Scaling that endpoint incurs two additional relative roundings. Thus

\[
 |T-X|\le (1-u)^{-3}D+2^{-22}|X|,\qquad
 \|T-X\|_{\rm op}\le 64(1-u)^{-3}\max D+2^{-22}\|X\|_F .
\]

For exact values and codes take \(D=0\). Add
\(64\max D+2^{-22}F\) to the Gram bound, where \(F\) is the previously
computed upper Frobenius norm. The final \(1+2^{-19}\) inflation covers
the omitted inverse factors and the positive arithmetic since
\((1+2^{-19})(1-u)^6>1\). This makes the optional minimum safe even
when large offsets nearly cancel.

## Numerical checks

Run `python3 serving/check_promotion.py` on CUDA from the engineering
directory. It compares both payload planes and the represented headers
with the NumPy codec, tests row fields against outward FP64 norms and
operator fields against numerical SVD, and checks scale merging, invalid
words, and CUDA graph boundary replay. The SVD check is a diagnostic.
The inequalities above supply the operator guarantee.

## Isolated promotion cost

Run `python3 serving/bench_promotion.py /path/to/sixth-bf16` to emit
JSON Lines with source hashes and per-replay times. The script verifies
the pinned sixth development manifest and capture digests and selects
the first PG-19 and RULER prompts, layers 0 and 27, both KV groups.
Each graph measures one group's two kernel launches with CUDA events
recorded inside the graph. Restoring the starting scales, copying raw
operands, allocation, attention, and graph creation are outside the
interval. `--smoke` checks one case without collecting timings.

The prefill arms seal the first 4,096 rows or the complete tiles in the
recorded prefill. The boundary arm replays the last complete tile under
the device predicate. Its final row is in the PG-19 decode window and
in the RULER prefill. The no-seal control uses the preceding row to
measure the two gated launches. Both modes run with immediate reuse and
after an update to a separate 64 MiB buffer. The samples measure
resident device work for one group. Full decode must also pay for
append, reads, repairs, and any dense completion.
