# Attention when key and query precision grows

Fix a dimension of 128 and a fixed number of heads. A key and a query have real coordinates \(2^{-133}K_{ij}\) and \(2^{-133}Q_j\), where \(K_{ij},Q_j\) are arbitrary signed integers. Values \(v_i\) are original finite BF16 vectors. Write \(V_i=2^{133}v_i\) for their exact integer coordinates. A nonempty prefix contains \(n\) rows. A head's dense reference uses real softmax on
\[
       s_i=\frac{A_i}{2^{266}\sqrt{128}},\qquad A_i=Q^\top K_i .
\]
Let \(w_i=\exp(s_i-\max_j s_j)\), \(D=\sum_iw_i\), \(o=\sum_i w_i v_i/D\) and \(M^2=\sum_i w_i\|v_i\|_2^2/D\).

For an integer \(a\), write \(\ell(a)=\operatorname{bitlength}(|a|)\), with \(\ell(0)=0\). This counts magnitude bits. A sign costs at most one further bit. Let \(b_K\) be the maximum of \(\ell(K_{ij})\) over the current prefix and \(b_Q\) the maximum of \(\ell(Q_j)\) over the current queries. Put \(b=\max(1,b_K,b_Q)\).

**Growing-precision corollary.** An append-only checked index returns actual nearest-even FP32 vectors \(x\) with \(\|x-o\|_2\le0.036 M\) for every head simultaneously, including zero RMS. Its worst-case query work in the random-access bit-cost model and its number of aligned 128 B backing-line accesses are
\[
         O\!\left(n^{1-1/500000}\operatorname{poly}\bigl(b+\log(n+1)\bigr)\right).
\]
The index uses \(O(n(b_K+\log(n+1)))\) bits, in addition to the retained original source. The raw BF16 baseline used 512 B per row for a native key and value together. Here the values still occupy \(256n\) B and the variable-width original keys can be encoded in \(O(\sum_{i,j}(1+\ell(K_{ij})))=O(128n(1+b_K))\) bits. An offset table for that source fits in \(O(n(\log(n+1)+\log(b_K+1)))\) bits. A dense scan pays for the actual encoded source. Construction through \(n\) appends takes expected \(O(n\operatorname{poly}(b_K+\log(n+1)))\) bit work for a fixed input history. The append bound is amortized over that prefix. The query and its error guarantee are deterministic for every published tree. Dimension and the number of heads are fixed throughout.

In particular, fix \(C,c\) and permit \(b\le C(1+\log(n+1))^c\). The same construction gives worst-case \(O(n^{1-1/500000}\operatorname{polylog}(n+1))=o(n)\) queries and expected amortized polylogarithmic appends, with constants uniform over the allowed precision schedule. For example the integer keys \((i,0,\ldots,0)\), \(1\le i\le n\), have \(n\) distinct values and need only \(\ell(n)\) magnitude bits. A dictionary that scans every populated key visits all \(n\) entries on that family. The important restriction on the lattice in this corollary is its fixed *unit* \(2^{-133}\). The allowed magnitudes and number of digits grow.

## Paying for a search interval

On append the writer computes the largest coordinate bit length of the incoming key, takes its maximum with the previous \(b_K\), and publishes the new \((n,b_K)\) and matching forest directory as one prefix snapshot. It charges the incoming key read and both header accesses. This needs \(O(1+\log(n+1)+\log(b_K+1))\) header bits with a self-delimiting integer encoding, rounded up to whole backing lines. The reader buys that header and keeps the same forest throughout the call. For a single head use its own query magnitude width \(b_Q\) and put
\[
        R=2^{7+b_K+b_Q}.
\]
Since \(|K_{ij}|<2^{b_K}\) and \(|Q_j|<2^{b_Q}\), all 128-term integer dots satisfy \(-R<A_i<R\), including all-zero inputs. Let \(G(Q,T)\) return the count and signed sum of \(V_i\) for \(A_i\ge T\). Binary search keeps a feasible lower endpoint \(-R\) and infeasible upper endpoint \(R\), updating them with these paid counts. After exactly \(8+b_K+b_Q\) probes they differ by one and the lower endpoint is \(A=\max_i A_i\). Native finite BF16 has at most 261 magnitude bits in these units, recovering the original upper bound of 530 probes. Only the published key bound and the supplied query are needed. [Reference header and output reduction](precision.py)

The checked halfspace tree uses integer keys only through exact plane evaluations, fixed-dimensional intersections and comparisons. Cramer's rule bounds each coordinate of a stored vertex by a ratio of determinants whose numerator and denominator have \(O_{128}(1+b_K)\) bits. At query time the integer threshold, its adjustment for locally constant key coordinates, and the normalized query point have \(O(b+\log(n+1))\)-bit components, including all bin cuts below. The fixed-size systems for a containing simplex have the same bit-length order with a dimension-dependent constant, by clearing denominators and bounding their determinants. Each exact operation therefore has polynomial bit cost in \(b+\log(n+1)\). Counts and signed BF16 value sums use \(O(1+\log(n+1))\) bits, and offsets in a store of \(O(n(b_K+\log(n+1)))\) bits need \(O(1+\log(n+1)+\log(b_K+1))\) bits. Charging every line of each field allows coordinates and offsets to span lines. [Construction, sample checks and recurrence](proof.md#a-paid-halfspace-query)

The fanout bound and the uncertain population bound in that proof are independent of the coefficients. Each range call visits \(O(n^{1-1/500000})\) nodes across the geometric-size forest, with a polynomial in \(b+\log(n+1)\) per-node bit cost. Each retained row participates in at most \(1+\lfloor\log_2 n\rfloor\) forest construction levels, each with logarithmic tree depth. The builder pays to read the source during rebuilds, including wide keys already present. Its expected bound uses fresh construction bits and the same deterministic publication check. It may evaluate work through any prefix using its largest *key* width so far. A late, wide append can require reading its full input and rebuilding a large tree. Earlier appends need no advance width commitment, and a wide query alone increases only that query's work. For unrestricted widths, the dependence is polynomial in the bit length itself.

## Bins, weights and the emitted words

Use \(p=\ell(n)+24,\ u=2^{-p},\ h=2^{263}\) and \(J=96p\). For each \(j=0,\ldots,J-1\) buy \(G(Q,A-(j+1)h+1)\). Subtracting the previous answer gives exactly the bin \(jh\le A-A_i<(j+1)h\), including the lower boundary. Stop if all \(n\) rows have entered. Every member receives the same nonnegative integer coefficient \(c_j\) with
\[
     0\le e^{-(j+1)\delta} - 2^{-p}c_j\le2u,\qquad
     \delta=h/(2^{266}\sqrt{128})=1/(8\sqrt{128}).
\]
The certified coefficient routine works with the bin endpoint deficit, whose size is at most \(Jh\). All returned counts and sums accumulate with exact integer arithmetic. The head makes at most \(8+b_K+b_Q+96p\) range calls. Retaining the exact maximum, occupied bins, counts and coefficients in a receipt takes \(O(b+\log^2(n+1))\) bits. [Directed coefficient and nearest-even converter](../dyadic/issuer-proof.md)

Specifically, the approximate row weight is \(\widetilde w_i=2^{-p}c_j\) in a retained bin and zero in the omitted tail. A retained row loses at most \((1-e^{-\delta})w_i+2u\). An omitted row has \(w_i\le e^{-J\delta}<u\). Thus every row obeys \(0\le w_i-\widetilde w_i\le w_i/64+2u\). Put \(\rho=1/64\), \(\epsilon=2^{-23}\). Since \(D\ge1\) and \(2nu\le\epsilon D\), centering the weighted error at \(o\) and applying Cauchy–Schwarz gives the exact rational approximate mean \(y\) error at most \((\rho+\sqrt\epsilon)M/(1-\rho-\epsilon)\). Its coordinate denominator in real units is \(2^{133}\sum_j c_j\,\mathrm{count}_j\), and the numerator is the corresponding sum of coefficient times signed \(V_i\)-sums. The denominator is positive.

Only the values enter the final rounding argument. Their nonzero magnitudes are at least \(2^{-133}\), and their convex hull lies within the finite FP32 range. For \(E_j=\sum_i w_i v_{ij}^2/D\), one has \(|o_j|\le2^{133}E_j\) and \(o_j^2\le E_j\). Near zero the squared distance to the nearest FP32 word is at most \(2^{-150}|o_j|\le2^{-17}E_j\). In the normal range the relative rounding bound \(2^{-24}\) is stronger. Rounding the rational \(y\) exactly to nearest with ties to even gives
\[
  \|x-o\|_2\le
       \left(2^{-17/2}+\frac{2(\rho+\sqrt\epsilon)}{1-\rho-\epsilon}\right) M
       <0.036M\quad(M>0).
\]
If \(M=0\), every original value is zero and \(x=0\). Both the deterministic error and all-head quantifier therefore survive growing key and query magnitudes. [Full FP32 proof](proof.md#actual-fp32-certificate)

## A two-row counterexample to the fixed search bracket

In integer units let \(Q=(2^{300},1)\), \(K_1=(2^{300},0)\) and \(K_2=(2^{300},-2^{276})\), with the other 126 coordinates zero. In real units let \(v_1=(1,0,\ldots)\), \(v_2=(-1,0,\ldots)\). The dots are \(2^{600}\) and \(2^{600}-2^{276}\), both above \(2^{529}\). Searching only the native BF16 bracket would return \(2^{529}-1\), put both rows in bin zero and emit zero. The second true shifted weight satisfies \(t=\exp(-2^{276}/(2^{266}\sqrt{128}))<1/4\). The true first coordinate \((1-t)/(1+t)>3/5\) and \(M=1\), so the clipped search violates the promised tolerance. The published \(b_K=301\) and live \(b_Q=301\) instead give 610 maximum probes. The second row is past the tail cutoff and the output is exactly FP32 \(+1\).

The finite check buys a separate line-aligned header and passes every threshold through the packed range reader's exact one-coordinate trees. It compares every cumulative reply with a direct row enumeration, every emitted word with its adjacent FP32 words, and the dense RMS inequality with directed rational enclosures. Positive and negative common offsets use 352-bit keys and a 338-bit query. Rows at \(h-1,h,h+1,Jh-1,Jh,Jh+1\) test inclusivity and the tail under both offsets. Another query uses 705 magnitude bits on stored one-bit keys and emits a nonzero FP32 subnormal. A separate append sequence raises the published key width from zero to 321 to 705 bits. These small trees test the output reduction and publication at growing precision. The general work bound comes from the tree recurrence. [Check](check_precision.py) · [Frozen receipt](evidence/precision.json)

Run from the repository root with Python and NumPy.

~~~sh
python3 -B artifacts/kv-cache-reuse/rolling-pilots/length-scaled-regions/paid-query/check_precision.py
~~~

