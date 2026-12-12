# Ordinary sampling with scalar summaries

The ordinary 18,585-draw certificate draws unmodified softmax rows and takes a coordinatewise median of five weighted batch means. It uses original values only when their rows are selected. Scalar information about the value vectors also improves ordinary sampling. These comparisons keep the same mathematical attention, four-head failure criterion, and actual FP32 output. [Original comparison](../categorical/median.md) · [Corrected concentration and notation](proof.md)

## Writer extrema

The writer can publish a maximum upper norm \(U=\max S_i\), a positive minimum, and a flag for the presence of a zero row. If every row is nonzero, set \(m_0=\max(a,\min S_i/k)\). Then \(M\ge m_0\), the ordinary categorical draw \(V=v_I\) has mean \(o\), centered second moment at most \(M^2\), and \(\|V-o\|\le(U/m_0+1)M\). The summaries are independent of the query and fit in one aligned 128-byte line for the current prefix. Construction sees the original 256-byte value of each row. A zero norm disables this particular min/max bound.

For any positive \(t\), it suffices to choose
\[
 L\ge 2\left[1+(U/m_0+1)t/3\right]\log(160)/t^2.
\]
At \(t=0.0499\), returning the exact rational ordinary mean rounded to FP32 is valid at any integer \(L\) passing this threshold. On the concentration event the mean's norm is at most \((1+t)M\), so rounding uses at most \([2^{-24}(1+t)+\sqrt{128}\,2^{-17}]M\), because \(M\ge a\). At \(t=0.049999\), one can instead round \(L\) upward to a power of two at most 65,536 whenever that option is available. Every subnormal mean component is then on the FP32 grid because it is on \((a/L)\mathbb Z\). Only the normal relative roundoff term remains. Both claims give total error below \(0.05M\). All native writer-only counts in the receipt use the exact norm codes, rational inequalities, and the proved rational upper bound \(5.075174>\log(160)\).

## Score-dependent energy

An energy channel can reduce the numerator range bound \(U/m_0\) to \(U/M_{\rm lo}\). Reuse the [direct issuer's coarsened score cells](direct.md). With \(C_0=\sum c_i\ge1\), the true denominator satisfies \(D\le C_0+\eta\le(1+\eta)C_0\). On every retained row \(w_i\ge c_i/\kappa\). A paid certified lower bound is therefore
\[
 M_{\rm lo}^2=\frac{\sum_i c_i r_i^2}{\kappa(1+\eta)C_0}\le M^2.
\]
Using \(S_i^2/k^2\) in the numerator instead gives another lower bound. The latter is available to the dense-key implementation by streaming the same two-byte codes as the tilted reader. The geometric implementation can store page sums of \(S_i^2\) and buy endpoint codes. The exact-energy variant can store cumulative native squared energies at each 64-slot boundary and buy native values for the unaligned ends of each span, at most 126 per span. Storing individual exact energies trades these raw reads for larger index records. Each query-dependent lower bound pays for its score geometry and scalar reads. At \(M_{\rm lo}\ge a\), the \(t=0.0499\) calculation above is valid with \(M_{\rm lo}\) as denominator. An implementation can use a lower directed square-root approximation or square comparisons when choosing the sufficient integer count.

## A universal 9,216-draw ordinary baseline

An energy channel also supports a universal result when an upper radius divided by RMS is arbitrarily large. On each accepted ordinary softmax draw, compute \(S_i\) from that row and shrink \(v_i\) by a deterministic factor. All inputs to the rule can be paid before drawing.

Let \(U_M\) be a rational with \(M\le U_M\le1.001M\) on active prefixes. To obtain it, use the two separately rebased positive scalar sums of the main proof with channels \(1\) and \(r_i^2\) in place of \(1\) and \(S_i\). Exact energies are nonnegative dyadics with smallest positive value \(a^2\) and maximum below \(2^{264}\). If the sum of stored energies is zero, return zero. If the dot gap divided by \(C\) exceeds \(\lceil\log_2(n+1)\rceil+540\), then \(M^2<a^2/1024\) and the zero error satisfies \(\|o\|/M\le M/a<1/32\). Otherwise the main scalar routine returns a rational energy estimate within relative \(2^{-14}\). Outward rational square-root bisection applied to its upper bound gives the stated \(U_M\). The active gap bound, \(D\le n\) and the native positive energy at the second maximum give \(M^2\ge a^2 2^{-2(\lceil\log_2(n+1)\rceil+540)}/n\). Thus this square root also costs polynomial bit work in the input width and \(\log(n+1)\).

Return zero if \(U_M\le a/21\), since \(\|o\|/M\le M/a\le1/21\). Otherwise \(M>a/(21\cdot1.001)\). Take \(T=32U_M\) and set \(V'=v_i\min(1,T/S_i)\) at a nonzero ordinary categorical draw, with \(V'=0\) at zero. Each retained value has norm at most \(T\). Its difference from the original has norm at most \((r_i-T/k)_+\le k r_i^2/(4T)\). Consequently the bias is at most \(kM/128\), the centered second moment is at most \(M^2\), and the centered norm is at most \(T+M\le33.1M\). The values, multiplier, and sums are rational. A common fixed denominator for \(v_i/S_i\) and the single supplied \(T\) preserve polynomial arithmetic for arbitrary draw counts.

At \(L=9216\) and \(t=0.04\), the union bound on sampling failures is \(8\exp[-9216t^2/(2(1+33.1t/3))]<0.049\). On the successful event the pre-round mean's norm is at most \((1+t)M\). Its total normalized error, including bias and FP32 rounding, is at most
\[
 0.04+k/128+2^{-24}(1.04)+21(1.001)\sqrt{128}\,2^{-17}<0.04970.
\]
The radius shrinkage spends some bias to avoid weighted address selection altogether. Preparation can read additional raw values in the lean exact-energy layout. The 9,216 figure counts sample values, and the geometry and scalar-channel costs remain in the query account.
