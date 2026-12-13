# An attention output in finite words for growing rational values

Let keys, queries and values have 128 rational coordinates. A coordinate consists of a signed numerator and a positive denominator, with unreduced inputs allowed. Its width is the maximum of one and the bit lengths of the two magnitudes. Write \(b_K,b_V\) for maximum widths in the current nonempty chronological prefix of \(n\) rows and \(b_Q\) for maximum current query width. Fix \(H\ge1\) heads and a query exponent \(63/64<\beta<1\). For each head use the physical dots, softmax output and value RMS
\[
 A_i=q^\top k_i,\quad A_*=\max_i A_i,\quad
 w_i=\exp((A_i-A_*)/\sqrt{128}),\quad D=\sum_i w_i,\quad
 o=D^{-1}\sum_i w_i v_i,\quad M^2=D^{-1}\sum_iw_i\|v_i\|_2^2 .
\]

**Result.** For every published index, a deterministic query issues 128 signed integers per head with a shared scale \(s=2^{-b_V-20}\). Decoding each integer \(k\) as \(ks\) gives
\[
             \|x-o\|_2<0.019M\quad(M>0),\qquad x=0\quad(M=0)
\]
on every head. Each integer fits in \(2b_V+22\) two's-complement bits. Echoing \(b_V\) once specifies the scale of a standalone answer. The current index and retained inputs take \(O_{H,\beta}(n(b_K+b_V+\log(n+1)))\) bits. For every fixed append history, expected total writer bit work and aligned 128-byte backing-line accesses through \(n\) are each \(O_{H,\beta}(n\operatorname{poly}(b_K+b_V+\log(n+1)))\). Each query costs worst-case \(O_{H,\beta}(n^\beta\operatorname{poly}(b_K+b_Q+b_V+\log(n+1)))\) bit work and backing-line accesses. The accuracy and query bounds hold on every construction tape, simultaneously over subsequent rational queries. For an arbitrary fixed real target \(\beta\), use a rational design exponent in \((63/64,\beta]\) in the geometric construction. Polylogarithmic field widths give a sublinear query bound in \(n\).

The count and coefficient guarantees below come from the [relative-count issuer](../shallow-sampling/relative-issuer.md) and its [independent review](../review/shallow-issuer/review.md). That issuer also proves its own native BF16-input, binary32-output theorem. Here both the input value widths and the issued widths can grow. A single value \(2^{-200}e_1\) already has no binary32 answer within \(0.019M\), since zero is its nearest binary32 coordinate and \(o=v_1,\ M=\|v_1\|\).

## Value groups that survive a change of width

Set \(t=10\). Give zero its own label. For a nonzero physical coordinate \(v\), compute
\[
 e=\lfloor\log_2|v|\rfloor,\qquad j=\lfloor 2^{t-e}|v|\rfloor,
 \qquad \bar v=\operatorname{sign}(v)\,j\,2^{e-t}.
\]
Use \((\operatorname{sign}(v),e,j)\) as its label. If \(v=u/d\), start with the difference between the bit lengths of \(|u|\) and \(d\) and lower it by one when the comparison with that power of two fails. A binary shift and integer division give \(j\). This uses polynomial bit work in the input width, also on unreduced encodings and exact powers of two.

With \(a=2^{-b_V}\) every nonzero coordinate has \(a\le |v|<2^{b_V}\). Thus \(-b_V\le e\le b_V-1\) and \(2^t\le j<2^{t+1}\). There are at most \(F=1+4b_V2^t\) labels per coordinate. The representative obeys \(|\bar v|\le |v|\) and \(|v-\bar v|\le 2^{-t}|v|\), including zero. For the original normalized weights \(p_i=w_i/D\), let \(\bar o=\sum_i p_i\bar v_i\) and \(\bar M^2=\sum_i p_i\|\bar v_i\|^2\). Then
\[
 \bar M\le M,\qquad
 \|\bar o-o\|\le \sum_i p_i\|\bar v_i-v_i\|
                 \le 2^{-t}\sum_i p_i\|v_i\|\le 2^{-t}M.
\]
For example, both \(1/3\) and \(2/6\) have the positive label \(e=-2,\ j=1365\), with representative \(1365/4096\) and absolute error \(1/12288\). The label depends only on the physical value. Appending a wider value may change the published maximum width and add a label. Old labels and their dyadic representatives still describe the old rows exactly as before.

## From counts to an unrounded vector

Build the all-row witness and relative-count index and a count-only index for each observed label in each value coordinate in each chronological block. They all use the same fixed sample size \(L\) for \(\eta=1/512\). The witness index recovers the global exact dot maximum \(A_*\) for each head. Use that maximum in every group's cuts. Here is the part of the relative-count proof needed for growing values.

Let \(p=\operatorname{bitlength}(n)+32,\ u=2^{-p},\ \alpha=1/256,\ \lambda_0=2^{-31}\). The coefficient construction supplies rational cuts \(A_i\ge A_*-j/32\), \(1\le j\le512p\), and nonnegative coefficients \(c_j\) on the \(2^{-p}\) grid. Their sum of cut indicators defines \(\widetilde w_i\), with
\[
        0\le e_i=w_i-\widetilde w_i\le w_i,\quad
        e_i\le\alpha w_i+2u,\quad \lambda=2nu/D<\lambda_0.
\]
If \(W_I=\sum_{i\in I}\widetilde w_i\), use the same nonnegative coefficients with the group's relative cut counts to obtain \(|\widehat W_I-W_I|\le\eta W_I\). Write \(\widetilde D=\sum_i\widetilde w_i\) and use the separate all-row estimate \(\widehat D\). It has \(\widehat D\ge (1-\eta)(1-\alpha-\lambda_0)D>0\). Every \(\widehat W_I\), including \(\widehat D\), is an integer divided by \(L2^p\). [Cut coefficients and mass bounds](../shallow-sampling/relative-issuer.md#nonnegative-differences-of-coefficients)

For coordinate \(k\) and label \(z\), write \(I_{kz}\) for its original rows and \(\bar v(z)\) for its representative. Counts in different blocks add. Put
\[
   \widehat N_k=\sum_z\bar v(z)\widehat W_{I_{kz}},\qquad
   \widetilde N=\sum_i \widetilde w_i\bar v_i,\qquad
   y=\widehat N/\widehat D .
\]
The absolute error per coordinate from replacing exact step masses by count estimates is at most \(\eta\sum_i w_i|\bar v_{ik}|\). Squaring, applying Cauchy–Schwarz with the weights \(w_i\) separately in each coordinate, and summing gives \(\|\widehat N-\widetilde N\|\le\eta D\bar M\). Signed cancellation and unrelated errors among coordinate groups are allowed.

For the change of weights, write \(e_i=r_i+h_i\) with \(r_i=\min(e_i,\alpha w_i)\). Then \(0\le h_i\le\min(w_i,2u)\). Use \(\sum_i w_i\|\bar v_i-\bar o\|^2\le D\bar M^2\) and \(\sum_i h_i^2/w_i\le2nu\). The two terms of \(\sum_i e_i(\bar v_i-\bar o)\) have norms bounded by \(\alpha D\bar M\) and \(\sqrt{\lambda}D\bar M\), respectively, by weighted Cauchy–Schwarz. Hence \(\|\widetilde N-\widetilde D\bar o\|\le(\alpha+\sqrt{\lambda})D\bar M\). Finally \(|\widehat D-\widetilde D|\le\eta D\) and \(\|\bar o\|\le\bar M\). Combining these estimates with the value quantization gives
\[
 \|y-o\|\le
 \left(2^{-10}+
       \frac{\alpha+\sqrt{\lambda_0}+2\eta}
       {(1-\eta)(1-\alpha-\lambda_0)}\right)M
       <\frac{9}{1000}M\qquad(M>0).
\]
The last inequality follows even on replacing \(\sqrt{\lambda_0}\) by \(2^{-15}\). At \(M=0\) all original values vanish, and the rational \(y\) is exactly zero.

## Fixed-point words at arbitrarily small RMS

Clamp each rational \(y_k\) to \([-2^{b_V},2^{b_V}]\), obtaining \(z_k\). The original \(o_k\) lies in the interval, so \(\|z-o\|\le\|y-o\|\). The endpoints are multiples of \(s=a2^{-20}\). Let \(P_s\) round coordinatewise to the nearest such grid point in the interval, with exact ties resolved to an even integer.

For a true coordinate, zero is an available grid point and the maximum gap is \(s\). Consequently
\[
  |P_s(o_k)-o_k|^2
       \le \min(|o_k|,s/2)^2\le (s/2)|o_k|.
\]
For every input coordinate \(|v_{ik}|\le v_{ik}^2/a\). It follows that
\[
   \sum_k |o_k|\le\sum_i p_i\sum_k |v_{ik}|\le M^2/a,\qquad
   \|P_s(o)-o\|\le \sqrt{s/(2a)}\,M=2^{-21/2}M .
\]
This also covers a single tiny-mass nonzero row in a prefix of zero values. Coordinatewise nearest-grid optimality gives \(\|P_s(z)-z\|\le\|P_s(o)-z\|\). The output \(x=P_s(z)\) therefore satisfies
\[
 \|x-o\|\le2\|z-o\|+\|P_s(o)-o\|
 < (18/1000+2^{-10})M < (19/1000)M
\]
when \(M>0\). All issued integers are zero at \(M=0\). No RMS estimate or norm test enters the reader. The greatest possible absolute integer is \(2^{2b_V+20}\), including the two clamp endpoints. Exact quotient, remainder and parity tests implement nearest-even, also for negative inputs and both endpoints.

## Accounting across appends and queries

Each block of \(m\) rows places a row in exactly one group per coordinate, plus its all-row index. The total row population across all trees is \(129m\). Sort only observed labels and store a directory per block and coordinate. A count-only tree uses local slots and the original key and row ID for its lifted points. Its memory is proportional to the group's own population. Label exponent fields use \(O(\log(b_V+1))\) bits and their sign and mantissa fields have fixed width. Scanning source fields, forming labels, sorting, allocating trees and writing all directory and pointer fields costs \(m\operatorname{poly}(b_K+b_V+\log(n+1))\) in expectation by the fixed-subset tree bound. With one block per occupied binary digit, each appended row participates in \(O(\log(n+1))\) builds. Store the source fields at their own widths, block-local directories and the current maxima in the prefix header. A width increase does not trigger a rewrite of previously published blocks outside the usual binary carries. Source keys and values, sample keys, row identifiers, directories, addresses, temporaries, rereads at carries and covering aligned lines are charged. [Binary writer and backing model](../shallow-sampling/geometry.md#returning-spans-and-a-true-witness)

For one block and one coordinate, let \(m_z>0\) be the observed group sizes. Since \(\sum_zm_z=m\), Hölder's inequality gives \(\sum_z m_z^\beta\le F^{1-\beta}m^\beta\). Scanning nonempty directory entries is covered because each \(m_z^\beta\ge1\). The binary blocks have \(\sum_{\rm blocks}m^\beta=O_\beta(n^\beta)\). Multiply by the 128 coordinates, fixed heads, \(512p\) cuts and the polynomial bit cost of each predicate or access. The factor \(F^{1-\beta}\) is polynomial in \(b_V+1\).

Every representative is an integer multiple of \(1/Q_V\) for \(Q_V=2^{b_V+t}\). Its scaled signed integer is \(\operatorname{sign}(v)j2^{e+b_V}\) at a nonzero label, with magnitude below \(2^{2b_V+t}\). Accumulate all signed numerators over the common denominator \(L2^p Q_V\). Their absolute partial sums per coordinate are bounded by \((1+\eta)n\,2^{b_V}\) in unscaled units, since the groups partition the rows and every coefficient is nonnegative. The all-row denominator has positive numerator at most \((1+\eta)nL2^p\). The resulting rational ratio, comparisons, clamp, fixed-point numerator, output header and emitted bits all have polynomial bit cost in the stated widths. This calculation uses the current \(Q_V\) at query time even for older blocks. It avoids taking a common multiple of the original rational value denominators.

## What an additive attention result already gives

Gupta, Huang, Saha, Xu and Ye's ICLR 2026 Theorem 1.1 gives fixed-dimensional batch attention with entrywise additive error \(\epsilon\) in \(\widetilde O(n^{2-1/d}\operatorname{polylog}(B/\epsilon))\) time for entries bounded by \(B\). Its Lemma 3.5 and the key-and-value preprocessing in Lemma A.4 provide the corresponding static query component with geometric exponent \(1-1/d\). Our inference uses the paper's stated arithmetic model. One can absorb \(1/\sqrt{128}\) in the query there. With \(B\) large enough to cover all the input entries and \(\epsilon=s/4\), \(\log(B/\epsilon)=O(b_K+b_Q+b_V+1)\) by choosing \(B=2^{\max(b_K,b_Q,b_V)}\). [Gupta et al., Theorem 1.1, Lemma 3.5 and Lemma A.4](https://proceedings.iclr.cc/paper_files/paper/2026/file/8a01099096c85890b1d1aff3c6b4ea56-Paper-Conference.pdf)

Indeed, suppose a supplied approximation \(z\), after clamping, has \(|z_k-o_k|\le s/4\) for every \(k\) and permits exact output rounding. Write \(x=P_s(z)\). If \(x_k=0\), \(|o_k|\le 3s/4\). If \(x_k\ne0\), \(|z_k|\ge s/2\), whence \(|o_k|\ge s/4\), while \(|x_k-o_k|\le3s/4\). In either case \(|x_k-o_k|^2\le(9s/4)|o_k|\). Summing gives \(\|x-o\|\le (3/2)\sqrt{s/a}\,M=3\cdot2^{-11}M\), including \(M=0\). The tolerance thus transfers to original-weighted RMS for growing finite-width rationals too. The earlier [additive-to-RMS comparison](../review/categorical/additive-rms.md) treated BF16 and binary32.

The fixed-dimensional qualitative output guarantee has this prior route. The present proof combines query exponents arbitrarily close above \(63/64\) with a paid append-only writer, rational bit and backing-line bounds and a specified signed-integer output. Grouping by a truncated binary significand is ordinary quantization. These comparisons establish the scope of the construction and leave priority for its particular composition open.

## Reproduction and scope

The checker uses exact rational arithmetic for labels, cut incidence, count estimates, rounding and word packing. For the physical reference it encloses \(\sqrt{128}\) by integer square root and takes both neighboring representable decimals around each correctly rounded exponential endpoint. Its compressed multiplicities specify distinct original rows with the indicated identical key and value. Some fixtures use exact counts, others use deliberately different estimates inside the relative-count guarantee to stress the numerator and independent denominator. The latter fixtures test the error proof's assumptions. The full 129-dimensional partition compiler and its hardware performance remain unimplemented here. [Checker](check.py) · [Python exponential accuracy](https://docs.python.org/3/library/decimal.html#decimal.Decimal.exp)

The zero guard \(\|y\|\le a/1024\) considered during development is unnecessary. Three flat fixtures immediately below, on and above that cutoff issue the consecutive integers 1023, 1024 and 1025. Another fixture puts a single value \(2^{-200}\) among \(2^{100}-1\) zeros and issues zero at positive RMS. In a unit-length prefix the same coordinate is issued exactly. The coprime fixture groups 24 denominators into six labels and replaces their 385-bit least common multiple in the truth oracle by a 28-bit power of two for the representative arithmetic. [Expected output](receipt.json) · [Frozen inputs](inputs.sha256) · [Packet hashes](SHA256SUMS)

~~~sh
python3 -B artifacts/kv-cache-reuse/li-k-search/rational-values/check.py | diff -u artifacts/kv-cache-reuse/li-k-search/rational-values/receipt.json -
sha256sum -c artifacts/kv-cache-reuse/li-k-search/rational-values/inputs.sha256
sha256sum -c artifacts/kv-cache-reuse/li-k-search/rational-values/SHA256SUMS
~~~
