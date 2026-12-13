# Issuing the terminal and dense FP32 vectors

An exogenous call has four query heads, positive exponentiated weights, finite original BF16 keys and values of width 128, and a nonempty visible prefix. Fix a head and write \(D=\sum_iw_i\), \(o=\sum_iw_iv_i/D\), and \(M^2=\sum_iw_i\|v_i\|^2/D\). Multiplying all weights by one positive constant preserves \(o\) and \(M\). The terminal and dense entry points in [terminal.py](terminal.py) return little-endian FP32 arrays. The terminal failure bound is \(10004/2^{23}\) per head. Dense completion is deterministic. The estimator uses Li's threshold sampling and the manuscript's centered second moment. [Li, Appendix A.4](https://arxiv.org/html/2610.24991v1#A1.SS4) · [Fixed-BF16 manuscript](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/drafts/shared-mark-retrieval-fixed-bf16-v3.tex)

## A completed terminal always issues

Before the call's marks, fix the retained addresses \(R\), their paid intervals \(0\le a_i\le w_i\le b_i\le(1+\rho)a_i\) with \(\rho=1/1024\), and the purchased \(0<\lambda\le D\). Include a positive retained lower weight. A retained origin of unit true weight suffices. Set \(K=2^{23}\), \(\tau=\lambda/K\), and require \(w_i<\tau\) for each unretained row. For that head, the reader must supply every retained value once and precisely the light rows whose common mark \(U_i\le w_i/\tau\). The marks are independent uniform across rows and may be shared across heads and thresholds. The caller verifies the interval and eligibility premises with its purchased data. A producer that can return a wide retained interval needs an explicit check and a charged alternate path.

The function checks \(1024b_i\le1025a_i\) exactly. It uses coefficients \(a_i\) on \(R\) and \(\tau\) on each supplied light value. The positive anchor gives a nonzero denominator even on an empty light sample. Thus every completed tape under the premises returns the exact rational mean of these coefficients, rounded once.

Let \(I_i=\mathbf1\{U_i\le w_i/\tau\}\), \(\xi_i=\tau I_i-w_i\), and \(Y=\sum_{i\notin R}\xi_i(v_i-o)\). Independence across rows gives zero means and \(\mathbb E\xi_i^2=w_i(\tau-w_i)\). The identity \(\sum_iw_i\|v_i-o\|^2=D(M^2-\|o\|^2)\) gives
\[
 \mathbb E\|Y\|^2\le\tau D M^2,\qquad
 \mathbb E\!\left(\sum_{i\notin R}\xi_i\right)^2\le\tau D .
\]
For \(M>0\), Markov's inequality gives probability at most \((10000+4)\tau/D\le10004/K\) that \(\|Y\|>DM/100\) or \(D+\sum\xi_i<D/2\). Put \(e_i=w_i-a_i\) on \(R\). We have \(0\le e_i\le\rho w_i\), and weighted Cauchy–Schwarz gives \(\|\sum_{i\in R}e_i(v_i-o)\|\le\rho DM\). On the remaining tapes the program's denominator is at least \((1/2-\rho)D\). Its centered numerator is \(Y-\sum_{i\in R}e_i(v_i-o)\). Its pre-rounding mean \(z\) therefore obeys
\[
 \|z-o\|\le \frac{1/100+\rho}{1/2-\rho}M .
\]
When \(M=0\), every value and every emitted coordinate is zero.

## Actual packed words and the call budget

Every finite BF16 value is an integer in units of \(2^{-133}\). The code clears a common denominator of the retained coefficients and exact rational \(\tau\), multiplies these integers and sums without floating-point accumulation. Each coordinate of either branch's ratio lies in the finite BF16 box by convexity. The conversion binary-searches the ordered positive FP32 words, compares the exact rational midpoint, selects the even word rank on a tie, and gives rounded zeros the canonical positive encoding used by the Lean word model. [Lean word conversion](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/lean/KVReads/SharedMarks/ChargedFP32.lean)

Let \(\kappa=2^{-17/2}\). At a normal coordinate of \(o\), FP32 rounding error is at most \(2^{-24}|o_j|\). Below the normal range its magnitude is bounded by \(\min(|o_j|,2^{-150})\). Hence the squared subnormal-case error is at most \(2^{-150}|o_j|\le2^{-17}\sum_i(w_i/D)v_{ij}^2\), using \(|v_{ij}|=0\) or \(|v_{ij}|\ge2^{-133}\). Jensen bounds the normal case by the same quantity. Summing gives \(\|\operatorname{RN}(o)-o\|\le\kappa M\). Nearest-word optimality at \(z\) then gives \(\|\operatorname{RN}(z)-o\|\le\kappa M+2\|z-o\|\).

The terminal words thus have error below \(0.0468M\) outside the fixed-head event. This bound applies to the unconditional complete tape at the preplanned terminal. A mark-dependent early stop, cap, or guard only restricts the event on which this output is used. The four terminal events have total risk at most \(40016/K<0.004771\). For example, twenty earlier head-level tests spending \(1/480\) each, plus these four terminals, have total failure probability below \(0.04644\) per exogenous call. Any other stochastic checks need their own allowance. Guard exits that issue dense accrue zero output risk.

## Deterministic dense completion

The dense entry computes all exact signed integer BF16 dots in \(2^{-266}\) units and selects an actual maximum for each head. After shifting, \(0<w_i\le1\) and \(D\ge1\). Set \(p=\operatorname{bitlength}(n)+24\), \(u=2^{-p}\). The repository's outward logit and exponential routines give intervals \([l_i,h_i]\). The code trims \(h_i\) to one. When the directed comparison proves \(h_i\le(1+\rho)l_i\), it uses \(u\lfloor l_i/u\rfloor\). When \(h_i\le u\), this choice has absolute error at most \(u\). The binary64 threshold for this test is exact or rounds down to zero. A wide interval above this threshold invokes the integer recovery below. [Repository interval routines](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/scripts/kv_cert_intervals.py)

For recovery write the shifted weight as \(e^{-a}\) with \(a=A/(2^{266}\sqrt{128})\), \(A\ge0\). If \(A=0\) return one. If \(A\ge12p2^{266}\), then \(a\ge p\) and returning zero costs at most \(u\) absolute error. Otherwise \(a<2p\). Choose \(S=2^k>2p\) by bit length and \(b=p+k+3\). Integer square root and an exact square comparison give \(t=2^{-b}\lceil 2^b a/S\rceil\in[0,1]\). The odd Taylor partial sum for \(e^{-t}\) at degree \(m=b\mathbin{\mathrm{OR}}1\) is nonnegative and underestimates by at most \(1/(m+1)!\le2^{-b}\). Rounding the polynomial down to \(b\) fractional bits and using \(|e^{-a/S}-e^{-t}|\le2^{-b}\) bounds its deficit by \(3\cdot2^{-b}\). Each of the \(k\) rounded-down squarings has deficit at most twice the previous deficit plus \(2^{-b}\). The final floor to \(p\) bits leaves a lower weight within \(2u\). The real score never needs a representable binary64 exponential.

Every dense coefficient \(\widetilde w_i\) thus obeys \(0\le d_i=w_i-\widetilde w_i\le\rho w_i+2u\), with \(\widetilde w_i\ge0\). The true maximum retains coefficient one. Split the deficit as \(x_i=\min(d_i,\rho w_i)\) and \(y_i=d_i-x_i\). Put \(\epsilon=2^{-23}\). Then \(y_i\le w_i\) and \(\sum y_i\le2nu\le\epsilon D\). The exact accumulated denominator is at least \((1-\rho-\epsilon)D\). For the centered numerator error, the \(x_i\) terms cost at most \(\rho DM\). Cauchy–Schwarz bounds the \(y_i\) terms by \(\sqrt{\sum y_i}\sqrt{\sum y_i\|v_i-o\|^2}\le\sqrt\epsilon DM\). The actual dense words consequently have deterministic relative bound
\[
 \kappa+2\frac{\rho+\sqrt\epsilon}{1-\rho-\epsilon}<0.00541 .
\]
This includes values supported entirely on rows with binary64-underflowing weights. With zero RMS, exact accumulation returns all zero words.

## Receipt and checks

With \(r\) retained values and \(s\) supplied light hits, terminal arithmetic touches \(r+s\) vectors and their supplied coefficients. For the reader's fixed binary64 retained endpoints and an \(O(\log(n+1))\)-bit rational threshold, clearing denominators and accumulating introduces \(O(\log(n+1))\) extra bits beyond format constants. The same holds for rational retained weights sharing one denominator of that width. Each word takes at most 32 rank comparisons and one midpoint test. The terminal work is \(O((1+r+s)\operatorname{polylog}(n+1))\), with no data-dependent dense exit under its stated premises.

Dense acquisition reads the \(n\) original keys once into decoded local storage, then copies each original value row once in blocks shared by all four heads. It computes all four outputs even when a controller needs a subset. Previous sparse acquisitions must remain in the call's receipt. Each slow weight uses \(O(p+\log p)\) terms, with a common polynomial denominator dividing \(2^{bm}m!\), so exact rational arithmetic, shifts and accumulator updates require polynomial bit work in \(p\). Dense work is \(O(n\operatorname{polylog}(n+1))\) at fixed dimensions and formats for every representable nonempty native array. The integer algorithm also admits the usual growing-address interpretation. Multiplying this bound by a separately proved \(O(n^{-3})\) dense-exit probability gives \(O(n^{-2}\operatorname{polylog}(n+1))\) expected dense work. The controller must justify that exit probability and account for index, pivot, discovery, and its own operations.

The fixture includes a sharp rounding example. At \(2^{17}\) equal weights, a single row with coordinates \(2^{-133},-2^{-133}\) among zeros yields true coordinates \(2^{-150},-2^{-150}\). The actual dense words are all canonical zeros and their error is exactly \(\kappa M\). The smaller fixtures check both signs of halfway words, the subnormal-to-normal transition, maximal finite BF16 cancellation, a forced wide exponential enclosure, and all eight masks of a three-light-row second-moment calculation. [Arithmetic fixtures](check_terminal.py) · [Fixture receipt](evidence/arithmetic-checks.json)

On the authenticated 64K PG-19 seal 127 fixture, an independent int64 contraction and directed 192-bit MPFR exponentials enclose the original weights. Quantizing these outward to a common \(2^{-64}\) grid gives integer bounds \(L_i,U_i\). For each emitted \(x\), the checker bounds the absolute coordinate residual by \(\left|\sum_i L_i(v_{ij}-x_j)\right|+\sum_i(U_i-L_i)(\max_i|v_{ij}|+|x_j|)\). It divides the squared norm of these rational uppers by \((\sum L_i)(\sum L_i\|v_i\|^2)\). This bounds \(\|x-o\|^2/M^2\) without using the reader's enclosures or weight approximation. All four bounds are below \(1.4111\cdot10^{-8}\) in relative RMS. This check covers the dense exit at the first interior seal. [Native word and RMS receipt](evidence/native-dense.json) · [Observer](check_native_dense.py) · [Independent score implementation](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/review/grants/weights.c)

## Reproduction

Run from the repository root with assertions enabled. Use the pinned NumPy environment for `issuer_python`, the directory containing `terminal.py` for `issuer_dir`, the directory containing `inputs.py` for `issuer_modules`, and the authenticated directory containing `pg19-65536` for `issuer_raw`.

```sh
rtk proxy timeout -k 5 120 env PYTHONPATH="$issuer_modules" "$issuer_python" -B "$issuer_dir/check_terminal.py" --large-tie
rtk proxy timeout -k 5 120 clang -std=c11 -O2 -Wall -Wextra -Werror -dynamiclib \
  -I/opt/homebrew/opt/mpfr/include -I/opt/homebrew/opt/gmp/include \
  -L/opt/homebrew/opt/mpfr/lib -lmpfr \
  artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/review/grants/weights.c \
  -o "$issuer_dir/weights.dylib"
rtk proxy timeout -k 5 120 env PYTHONPATH="$issuer_modules" "$issuer_python" -B \
  "$issuer_dir/check_native_dense.py" "$issuer_raw" "$issuer_dir/weights.dylib"
```
