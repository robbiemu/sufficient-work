# Independent review of attention certified from projected keys

The adaptive reader gives a deterministic, conditional answer to K. For fixed head dimension 128, original finite BF16 keys and values, and a supplied query in exact $2^{-133}$ units, a paid residual score range of at most $0.02$ permits an actual FP32 answer within $0.049393$ times the **original** attention-weighted value RMS. A failed test retains the original dense guarantee and incurs its source reads. All measured comparisons below use synthetic K/V. The theorem and these measurements leave open the acceptance rate on a decoder and do not issue Li's sampled row IDs or stopping transcript. [K criterion](../../../../../records/6ff60e91-f7a4-4257-ba96-5232ea94e392.md) · [Result](../../projection/README.md) · [Independent receipt](receipt.json)

The repository base was `e0c0c0d72ff12721ba72744eae3bac4cd69611b0`. The original five-file projection manifest hashed to `268756fd44709438b8fffb2d3e8c5b5833653627d8a70165bd93964f08eb790e`. The corrected six-file manifest hashes to `b6c4d111fb6086920afb6f36dddac39d63db65780d21651f0f49be1137d70a95`. I verified every entry and reproduced both author receipts byte for byte. The native reader and writer bytes are identical across revisions. The alternatives dependency has manifest `1c5ab0ce6939708c0de786b94e5265304377c6947735cea030e86feda830a71c`. [Initial manifest](original-SHA256SUMS) · [Final manifest](../../projection/SHA256SUMS) · [Signed-prefix dependency review](../monotone/review.md)

## Transfer to original RMS

Rescale the likelihood tilts $r_i=\exp(t_i-s_i)$ by a common positive factor to lie in $[1,R]$, where $R=e^{2\eta}$. Let $m=\mathbb E_p r$. Then $p'_i/p_i=r_i/m$. Writing $o=\mathbb E_p v$ and $M^2=\mathbb E_p\|v\|^2$, centering at $o$ gives

$$
\|o'-o\|^2\le \frac{\operatorname{Var}_p(r)}{m^2}\,(M^2-\|o\|^2).
$$

Taking the expectation of $(R-r)(r-1)\ge0$ bounds the first factor by $(R-m)(m-1)/m^2$. Its maximum occurs at $m=2R/(R+1)$ with square root $(R-1)/(2\sqrt R)=\sinh\eta$. Also $M'^2\le (R/m)M^2\le e^{2\eta}M^2$. Thus arbitrary supplied words $x$ satisfying the proxy certificate $\|x-o'\|\le cM'$ satisfy $\|x-o\|\le(\sinh\eta+c e^\eta)M$. Both tolerances pass the exact rational comparison against $1/20$ in the check. If $\eta=0$, the two weight distributions coincide. If $M=0$, positive softmax weights force every value to zero, and the proxy guarantee forces $x=0$. [Exact inequalities](check.py)

For the first constant take original probabilities $(R,1)/(R+1)$, proxy probabilities $(1/2,1/2)$, and values $(-1,R)$. Then $o=0$, $M^2=R$ and $o'=(R-1)/2$. At this very witness $M'^2/M^2=(1+R^2)/(2R)>1$, so replacing the proxy radius by $cM$ in the sum can fail. For a value supported only on a row of original probability $a$ with tilt $R$, $M'^2/M^2=R/[1+a(R-1)]$ tends to $R$ as $a$ tends to zero. These are real-logit extremizers. The native two-row, small-residual control exhibits the same strict ordering of the RMS norms. [Author witnesses](../../projection/check_projection.py)

The two separately sharp bounds admit a strict joint refinement for $c,\eta>0$. Retain $z=R/m$ in both inequalities. Their sum gives

$$
\frac{\|x-o\|}{M}\le \max_{1\le z\le R}\left\{\sqrt{\frac{(z-1)(R-z)}{R}}+c\sqrt z\right\}.
$$

The two terms attain their separate maxima only at $(R+1)/2$ and $R$, respectively. Compactness gives a strict improvement. An explicit upper bound comes from setting $z=(R+1)/2+(R-1)y/2$ and using the tangent line to $\sqrt z$ at $(R+1)/2$. Maximizing the resulting sum of a multiple of $\sqrt{1-y^2}$ and a multiple of $y$ gives

$$
c\sqrt{\frac{R+1}{2}}+\sinh\eta\sqrt{1+\frac{c^2R}{2(R+1)}}.
$$

This evaluates to approximately $0.049198555$ at the adaptive constants. The exact joint optimum remains undetermined here.

The different candidate $c\cosh\eta+\sqrt{1+c^2}\sinh\eta$ fails even at $c=39/1000$, $\eta=1/100$. Give the high row original mass $19/40$ and tilt $R=5101/5000=1+0.02+0.02^2/2<e^{0.02}$. Use BF16-representable values $(-1,19/16)$ and the FP32-representable $x=6071/65536$. The new high-row probability is $96919/201919$. Direct rational arithmetic gives

| Quantity | Original | Proxy |
| --- | ---: | ---: |
| Mean | $5/128$ | $161461/3230704$ |
| RMS squared | $2447/2048$ | $61867759/51691264$ |

Squaring gives $|x-o'|\le cM'$ and $(x-o)/M>0.0490116$. The rejected expression is less than $0.049009722$. For the last step the check uses $\sqrt{1+c^2}\le1+c^2/2$, $\cosh h\le1+h^2/[2(1-h^2)]$ and $\sinh h\le h/(1-h^2/6)$ at $h=1/100$. This challenges a universal claim over permissible proxy outputs. The native implementation has its own rule for selecting its output. The frozen author's $R=4$, $x=103/64$ witness also passes exact verification. [Both rational counterexamples](check.py)

## Native gates, finite words and paid inputs

For axis $j$ the writer forms its extrema over the entire prefix before seeing the query. The reader buys the same 640-byte header and extrema for each of its branches. Applying the triangle inequality to each pair of rows gives a residual range bounded by $\sum_{h\ne j}|q_h|(u_h-\ell_h)/\sqrt{128}$. Adding the retained coordinate gives the bound used for the uniform mean. The comparison squares nonnegative exact integer operands with the two lattice scales and the factor of two for the half-range. The independent check places a one-unit BF16 subnormal key difference in a discarded coordinate, constructs the last passing integer query numerator for each cutoff, and verifies that adding one sends the reader to dense. Each failure buys its header and full original source. [Native boundary checks](check.py) · [Reader](../../projection/projection.py)

The complete global residual interval matters. With residual coordinates $(-1,-1,1)$ in roots of sizes two and one, both local ranges are zero. Set $q=32e_2$ and the same signed values. The unchecked pooled mean $-1/3$ incurs original normalized error $4(A-1)/[3(A+2)]$, where $A=\exp(64/\sqrt{128})>e^5>118$. This error exceeds $1.3$. The actual reader pays 640 B plus 1,536 B of source and falls back. At the opposite boundary a large constant shift cancels from every probability. Seven original rows across three roots with a retained axis of 97, signed-zero scalar ties, a 723-bit signed active query coordinate and an unrelated 1,101-bit common-shift coordinate exercise both signs, both scalar layouts and the direct-group and dense paths. They emit both signs of maximum finite BF16 and both signs of the subnormal FP32 word encoding $2^{-133}$. With all values zero, the same nonconstant scores give zero words on all three branches. [Native controls](receipt.json)

For direct scalar sums the directed coefficients have error at most two ticks on a $2^{\operatorname{bitlength}(n)+32}$ grid. The purchased root maxima give $D=\sum_i w_i\ge1$. On reaching a zero coefficient all later weights in that sorted root are at most two ticks, even across scalar ties. Total discarded mass is at most $\epsilon D$, $\epsilon=2^{-31}$. With $s_i$ the lower assigned weights, $(w_i-s_i)^2/w_i\le w_i-s_i$. Centered weighted Cauchy–Schwarz gives proxy output error $\sqrt\epsilon M'/(1-\epsilon)$ before rounding. The candidate's coordinate probabilities are dominated by $p'_i/(1-\epsilon)$. Jensen, $|v_{ih}|\le 2^{133}v_{ih}^2$ for BF16, and nearest-FP32 rounding give another $2^{-17/2}M'/\sqrt{1-\epsilon}$. Convexity keeps every coordinate in the finite BF16 box. The sum lies below $0.0028M'$. Setting $\epsilon=0$ covers the stored mean. Both branches therefore permit the larger residual half-range $3/64$. [Finite coefficient and emission proof](../../../rolling-pilots/length-scaled-regions/dyadic/issuer-proof.md)

The scalar adapter purchases a rank-to-original ID before reading a scalar or reconstructing a missing prefix sum from original values. The packed scalar copy uses chronological addresses. The alternative layout buys the touched original key line. The other 127 proxy key coordinates are public zeros. Every nonzero successive scalar difference in an ascending root points in the same coordinate direction, which justifies the shared sign gate and both descending traversals used by the imported adaptive reader. Its $0.039M'$ proof applies to the represented scalar logits after the original $1/\sqrt{128}$ scaling. These observations justify the fixed-dimensional polylogarithmic successful-query work with polylogarithmic checkpoint spacing and operand widths. The native store uses finite BF16 keys, 32-bit row IDs, 64-bit offsets and $n<2^{32}$. A wider key or general affine factor needs its represented words, source offsets, rounding residuals and construction costs charged separately. The finite table with 65,279 distinct numeric BF16 scalars changes for a different format. [Signed-prefix proof](../../alternatives/prefix.md) · [Native layout](../../projection/projection.py)

## Same-input traffic and global mean

I ran every native reader and an independent invocation of the dense baseline on identical source bytes and the four supplied queries. The reader-facing ports supported only bounded `get(offset, size)` calls. After each output I independently merged overlapping rounded 128-byte spans within each stream, then merged the four journals for the shared call. Object boundaries came from parsing the bytes in each directory, width stream and descriptor. Every per-head output digest, every per-head projected-object bill, every group bill and every resident index size agreed with the published receipt. [Independent byte meter and parser](packing.py) · [All three sizes](receipt.json)

| Method at 65,536 rows | Shared backing read | Resident index |
| --- | ---: | ---: |
| Adaptive, checkpoint every rank | 147,200 B | 17,303,808 B |
| Adaptive, checkpoint every 64 | 291,200 B | 658,688 B |
| Adaptive every 64, scalar read from original key | 313,728 B | 527,616 B |
| Direct signed sums by distinct scalar | 317,056 B | 317,440 B |
| Uniform mean with original fallback | 33,555,584 B | 1,536 B |
| Original exact order with fallback | 33,555,072 B | 526,080 B |
| Dense original | 33,554,432 B | 0 B |

The every-64 copied layout spends 172,544 B on original values, 34,560 B on scalars, 24,832 B on row IDs, 57,344 B on signed checkpoints and 1,920 B on the remaining read objects. Its resident scalar copy is 131,072 B. Omitting it purchases 57,088 B of original key lines. The 65,536-row copied layout's four individual cold reads sum to 338,560 B, compared with 291,200 B when the four queries share lines. At 4,096 and 16,384 rows the direct-group reader wins against the copied every-64 reader, using respectively 174,848 versus 295,296 B and 248,320 versus 424,064 B. All four heads together additionally receive 1,024 native query bytes and emit 2,048 output bytes. Construction, arithmetic scratch, hardware cache behavior and latency use separate accounting. [Receipts](receipt.json)

I independently certified that the unchecked uniform mean fails on all nine non-diffuse head/size pairs without using either the author's dense word or its observer. Decode each original key on its exact common binary grid $1/L$ and let $d_i$ be its integer dot deficit from the genuine maximum. Non-diffuse queries have integer physical coordinates. The elementary enclosure $15/2<\sqrt{128}\log 2<8$ puts the shifted weight between $2^{-\lceil2d_i/(15L)\rceil}$ and $2^{-\lfloor d_i/(8L)\rfloor}$. These endpoints are exact on a $2^{-160}$ grid for all nine cases. For instance $\log 2=2\sum_{k\ge0}3^{-(2k+1)}/(2k+1)$ lies between $56/81$ and $56/81+1/540<0.7$.

For first-coordinate mean word $x_0$ choose the sign of $v_{i0}-x_0$ oriented toward the scored side. In the signed numerator use lower weights for positive terms and upper weights for negative terms. In $\sqrt{(\sum w_i)(\sum w_i\|v_i\|^2)}$ use upper weights throughout. The resulting integer bounds on $|o_0-x_0|/M$ also lower-bound the vector error. The original rank-128 basis and each of 48 published adjacent increase/decrease witnesses across the two orderings and twelve calls checked on the same decoded keys. [Integer verification](packing.py)

| Rows | Moderate | Concentrated | Reverse |
| ---: | ---: | ---: | ---: |
| 4,096 | 0.192591 | 0.172936 | 0.289883 |
| 16,384 | 0.211981 | 0.235543 | 0.273575 |
| 65,536 | 0.217042 | 0.265128 | 0.272350 |

## Append publication and observer corrections

At append $i$ the stable writer seals the suffix of size $i\mathbin{\&}(-i)$. I reconstructed every one of its 259 actual rank permutations, signed-field widths and signed checkpoint byte payloads directly from the incoming BF16 rows. I compared each published directory with the independent descriptors, including 773 previous-root references reused at the same addresses. The exact per-append layout gives the published cold bills, including 657,408 B of source seal reads, 608,640 B of all index writes, and 132,608 B each for input and original retention. The largest individual carry buys 131,072 B. The final live index is 5,504 B. The test arena still holds 101,632 B of retired data, bringing the actual end occupancy to 107,136 B. A row can enter at most one new root of each binary size, giving amortized polylogarithmic append work in the stated fixed dimension and operand-width model. The large static panels explicitly price their complete seal. [Writer reconstruction](packing.py) · [Cold counters](receipt.json)

Two post-output observer failures affected the original revision. Both were independently reproduced by the main thread before correction.

1. For $k_i=\pm e_1/2$, $v_i=\pm e_1$ and $q=e_1$, every new reader issues zero through the uniform-mean branch. The original RMS is one and the error is $\tanh(1/(2\sqrt{128}))\approx0.04416542404$. The inherited observer asserted the proxy tolerance $0.039$ against the original reference. The corrected original observer accepts with an outward enclosure below $0.045$. Explicitly requesting the proxy tolerance still rejects that candidate.
2. For $k_i=v_i=\pm e_1$ and a first query coordinate $2^{950}$ in lattice units, all three methods issue $+1$. The old observer overflowed during the raw-dot-to-binary64 conversion used for its span display. The physical span $2^{818}/\sqrt{128}$ is finite in binary64. With a $2^{1300}$ coordinate the physical span exceeds binary64 as well. The corrected observer scales in Decimal and returns the respective approximations $1.5450106175616176\times10^{245}$ and `3.543479713068E+350`. All error comparisons still use directed weight enclosures and exact integers.

The corrected observer runs after output and never supplies query inputs, branches, maxima, tolerances or stopping evidence to any reader. It retains the finite 92-bit weight grid, which may report inconclusive for a nonzero candidate with unresolved positive value energy. Its separate zero-output branch bounds the original ratio by active mass. All original control fields, three four-head panels and append measurements are identical across the two revisions. The corrected receipt adds the three cases above. [Initial panel driver](original/check_projection.py) · [Corrected observer](../../projection/observer.py) · [Regression checks](check.py)

## Prior scope and reproduction

Gupta et al. give a reduction to the smaller exact rank of the query and key matrices and a one-dimensional attention algorithm. SQuat's equation (1) constrains query-subspace projections of key quantization residuals. KQ-SVD Appendix A propagates a logit-matrix approximation through softmax and the value/output factors. Wang, Brunswic and Sengupta use a per-key score-error bound for exact top-$k$ reranking in Section 4.2, and report in Section 7 that a separate 10%-omitted-mass certificate still read at least 99.7% of the far keys on average in their test. The result reviewed here combines its purchased oscillation gate, proxy certificate and original-RMS return words under its own access model. [Gupta et al., Theorem 1.4 and Section 3.1](https://arxiv.org/html/2505.14840v1) · [SQuat, Section 3.1](https://arxiv.org/html/2503.24358v1#S3.SS1) · [KQ-SVD, Appendix A](https://arxiv.org/html/2512.05916v1#A1) · [Wang et al., Sections 4.2 and 7](https://arxiv.org/html/2612.13325v1)

Run from the repository root with CPython 3.12.16 and NumPy 2.3.5. The historical manifest reuses the current native reader and writer because both files have identical hashes. The check verifies these matches and explicitly replays both original observer failures.

~~~sh
P=artifacts/kv-cache-reuse/li-k-search/projection
R=artifacts/kv-cache-reuse/li-k-search/review/projection
T=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1
(cd "$P/../alternatives" && sha256sum -c SHA256SUMS)
(cd "$P" && sha256sum -c SHA256SUMS)
PYTHONPATH="$P" python3 -B "$R/original/check_projection.py" --output "$T/first.json"
cmp "$T/first.json" "$R/original/receipt.json"
python3 -B "$P/check_projection.py" --output "$T/final.json"
cmp "$T/final.json" "$P/receipt.json"
python3 -B "$R/check.py" > "$T/independent.json"
cmp "$T/independent.json" "$R/receipt.json"
(cd "$R" && sha256sum -c SHA256SUMS)
~~~
