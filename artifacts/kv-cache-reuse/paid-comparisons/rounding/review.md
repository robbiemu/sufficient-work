# Independent check of the tighter integer-halfspace output bound

**Supports the written numerical result.** I checked the unchanged reader at [acf6d88](https://github.com/robbiemu/sufficient-work/tree/acf6d88ad0b03c28367b5d9efd1720ab37185064), the [second PR review](https://github.com/robbiemu/sufficient-work/pull/18#issuecomment-7657425179) and the final v2 manuscript identified below. The second review proposed direct rounding and $\rho=1/90$. The earlier 3.6% statement remains valid. Changing this proof changes neither issued words nor traffic.

| Reviewed input | SHA-256 |
| --- | --- |
| `certified-attention-from-integer-halfspace-sums-v2.tex` | `6108039bae17665129c6888f8b6a0afb3405c8e24f62249d0dc02229fe59ab8c` |
| v2 PDF | `0e951d44e2abf55d3390f1d49dc815da9ea804342a85f6255a14fc5e17750470` |
| Previous TeX | `72b6b426aef9195c6fc57bbcc066c52328c963a9cff6d3a34694d3ff4bea1eb6` |
| `paid-query/range_tree.py` | `5d60f82913809d1ec5fc48bef20a5af2261cbe0cbf7f86ce1fb3cecb6087e3b3` |
| `paid-query/bucket.py` | `b267c07e55e30530041ac9946f8481302f81ce23b51837bd8dcc72309903a1d5` |
| `paid-query/precision.py` | `0c5a329e794db3a8b7decf02e61b78ba2881dc4099ceef7c1ed5fdd340da4667` |
| `dyadic/terminal.py` | `18bbdf81ab6c3643892d81c7345eaf534eb40adb9972b3b01d525183e5ac594d` |
| Independent `check.py` | `8e306243d8ea8ed1eafa2732c8877df86ded2865817ab45b8b4de1912bac7a64` |

## From a paid reply to the bound

Fix a nonempty frozen prefix and a fixed number of heads in dimension 128. Use real softmax at scale $1/\sqrt{128}$, finite BF16 values, native BF16 or the stated integer-lattice keys and queries, and the trusted, checked publication. `range_tree.Reader.ge` returns counts and immutable signed integer sums at inclusive thresholds. With maximum integer dot $A$ and $h=2^{263}$, the cut $A-(j+1)h+1$ selects deficits strictly below $(j+1)h$. In `bucket.head` and `precision.head` successive differences therefore apply one coefficient to every row of a disjoint bin. Negative component sums and cancellation are allowed. The weights are nonnegative.

For $p=\mathrm{bitlength}(n)+24$, `_slow_coefficient` rounds the reduced argument up and a nonnegative odd Taylor sum down. With $k=\mathrm{bitlength}(2p)$ and $b=p+k+3$, the initial deficit is at most $3\cdot2^{-b}$. Downward squaring bounds the final deficit before flooring by $(4\cdot2^k-1)2^{-b}<2^{-p-1}$. The grid floor costs less than $2^{-p}$. The cutoff also works because $96/(8\sqrt{128})>1$. Since $90^2<8192$, using the right endpoint loses at most $\rho w_i$. Thus $0\le\widetilde w_i\le w_i$ and $w_i-\widetilde w_i\le \rho w_i+2^{1-p}$, including omitted rows.

With $D=\sum w_i\ge1,\ \epsilon=2^{-23},\ c=1-\rho-\epsilon$, split each deficit at $\rho w_i$. The excess $b_i\le w_i$ has sum at most $n2^{1-p}<\epsilon D$. Thus $\widetilde D\ge cD>0$. Weighted Cauchy–Schwarz on the centered vectors $v_i-o$ gives numerator errors at most $\rho DM$ and $\sqrt\epsilon DM$, using $\sum w_i\|v_i-o\|^2\le DM^2$. Therefore $\|y-o\|\le(\rho+\sqrt\epsilon)M/c$. Dominating the nonnegative second moments gives $M_y^2\le M^2/c$, even if $M_y=0<M$.

`_emit` restores the $2^{-133}$ value scale. `fp32_word` compares exact integer midpoints, rounds ties to even, allows subnormals and canonicalizes zero. The convex mean stays in the finite BF16 box. For $E_j=\sum\widetilde w_i v_{ij}^2/\widetilde D$, one has $y_j^2\le E_j$ and $|y_j|\le2^{133}E_j$. Below the normal interval the squared rounding error is at most $2^{-150}|y_j|\le 2^{-17}E_j$. Otherwise $2^{-48}E_j$ suffices. Sum and take roots. For positive $M$,

$$
\frac{\|x-o\|}{M}\le\frac{\rho+\sqrt\epsilon}{c}+\sqrt{2^{-17}/c}<\frac{1439}{100000}.
$$

Indeed $\sqrt\epsilon<35/100000$, $(\rho+35/100000)/c=540803072/46661626375<1159/100000$, and $2^{-17}<c(28/10000)^2$. Zero $M$ forces every value and issued word to be zero. The simultaneous deterministic guarantee uses no RMS oracle and has zero call-wide failure probability.

## What transfers

The old additive guard fails the tighter target even with an exact additive answer. For 2,048 equal scores, take one $a e_1$ with $a=2^{-133}$, all other values zero. The true mean is $2(a/4096)e_1$. The old guard discards it, producing relative error $1/\sqrt{2048}>0.0144$.

With $\eta=a/65536$, clip an additive answer of Euclidean error at most $\eta$ to the BF16 box and test the squared norm exactly. Returning zero at norm at most $2\eta$ costs at most $\sqrt3 M/256$, using $\|o\|\le\min(3\eta,M^2/a)$. Otherwise $M>\sqrt{a\eta}$. Comparing to the nearest word of $o$ gives error at most $2\eta+2^{-17/2}M<(1/128+2^{-17/2})M$. Both meet the target.

[Gupta et al., Definitions 1.1–1.2 and Theorem 1.1](https://proceedings.iclr.cc/paper_files/paper/2026/file/8a01099096c85890b1d1aff3c6b4ea56-Paper-Conference.pdf#page=2) permit real inputs, unscaled dot products and arbitrary additive accuracy. Absorb the scale in the query in that model. [Huang and Chen, Definition 2.1](https://arxiv.org/html/2611.06055v1#S2) require rational inputs and permit dyadic targets with rational outputs. For coordinate magnitudes at most $2^t$, the scale derivative of each output coordinate has absolute value at most $256\cdot2^{3t}$. Rounding the scale down with $162+3t$ fractional bits costs at most $2^{-154}$ per coordinate. Request $2^{-154}$ additional error and allow $O(1+t)$ extra query bits. The total coordinate error is at most $\eta/16$. Keep the original exact-scale RMS. Their [batch theorem](https://arxiv.org/html/2611.06055v1#S1.SS1) retains the input-size term. Their [static planar corollary](https://arxiv.org/html/2611.06055v1#S4.SS6) fixes the tolerance and admissible magnitudes and widths before preprocessing, allowing adaptive queries. None of this imports a better paid read bound.

## Checks and scope

[The exact checker](check.py) independently bounded negative exponentials by reciprocating a positive series, checked 14,171 range replies against direct sums and verified 640 emitted words, including cancellation, zero RMS and a lone nonzero value exactly at the omitted-tail boundary. The published tree, dictionary, wide-integer, geometry and arithmetic fixtures passed. Their archived 3.6% assertions alone would not test the stronger theorem. Both the live reader with 192-bit MPFR intervals and the independent integer observer matched the authenticated PG-19 64K output hashes, 1,024 words total. At offsets 127 and 255, respectively, the reported error/RMS ceilings 0.001255 and 0.001217 held. The raw-leaf reader lost 192,640 and 193,024 bytes to dense.

I rebuilt v2 with two offline `pdflatex -no-shell-escape` passes. Its extracted text matched the supplied nine-page PDF. I inspected the theorem, rounding equations, paid tables, additive conversion and appendix in the final render. The revised provenance links distinguish the original record, correction, assessment and later rounding proposal. The six-row example now specifies exactly the endpoint sample. The space statement correctly excludes range traversal and staging from the bin-reduction bound.

This supports [K](https://github.com/robbiemu/sufficient-work/blob/acf6d88ad0b03c28367b5d9efd1720ab37185064/records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) as a constructive upper bound together with the unchanged paid range proof. With fixed formats and dimensions it charges the directory, metadata, each search, signed sums, raw leaves and rounding in $O(n^{1-1/500000}\mathrm{polylog}(n+1))$ query bit work and aligned 128-byte lines. The native dense comparator reads $512n$ bytes. Space is $O(n\log(n+1))$ bits and append work is expected amortized polylogarithmic for a fixed history. For growing key and query widths the sublinear conclusion needs a suitable precision schedule, such as polylogarithmic widths. A verifier can replay on the same publication at the same asymptotic cost. The bin diagnostics alone omit the signed sums. The result gives no ordinary unopened-mass bound, [Li sampled-hit certificate](https://arxiv.org/html/2610.24991v1#A1.SS9), measured speed advantage or accuracy ranking over the relative-count reader. I did not execute the general 128-dimensional construction, regenerate original captures or run Lean.

## Reproduction

Run from the repository root with assertions, CPython 3.12.10 and NumPy 2.5.5. Set `Y` to that interpreter. The native pair also requires the [paid-query replay inputs and MPFR observer](https://github.com/robbiemu/sufficient-work/blob/acf6d88ad0b03c28367b5d9efd1720ab37185064/artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/reproduce.md#native-replay). I used MPFR 4.2.2 on macOS arm64, compared with 4.2.1 for the archived Linux run.

~~~sh
R=artifacts/kv-cache-reuse/paid-comparisons/rounding
P=artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
export PYTHONPATH="$P${PYTHONPATH:+:$PYTHONPATH}"
"$Y" -B "$R/check.py"
"$Y" -B "$P/check_tree.py"
"$Y" -B "$P/check_dictionary.py"
"$Y" -B "$P/check_precision.py"
"$Y" -B "$P/review/numerics/edges.py" | cmp - "$P/review/numerics/edges.json"
"$Y" -B "$P/review/geometry/geometry.py"
"$Y" -B "$P/review/criterion/check.py" "$P"
"$Y" -B "$P/review/tree/check.py"
"$Y" -B "$P/review/paper/check.py" "$RAW"
"$Y" -B "$P/native_tree.py" "$RAW" "$MPFR"
~~~

The authenticated input SHA-256 was `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495`. The output digests were `8036400d3183ad6f796a891a802bdc31f16a7022d7fe114ce4daec05aea9e069` and `000369ae9abf583e96c51820efb57841a4042f456a879d44c3328b301b4ea3ef`. The independent native checker uses the production coefficient after 3,917 enclosure checks and reconstructs rounding separately.
