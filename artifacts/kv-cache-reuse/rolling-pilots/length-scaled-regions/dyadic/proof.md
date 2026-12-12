# A paid dyadic reader with a conditional growth bound

For each fixed exogenous call, the four emitted FP32 vectors satisfy
\[
  \Pr\{\exists h:\ \|x_h-o_h\|_2 > M_h/20\}\le 1/20,\qquad
  o_h=\frac{\sum_i w_{hi}v_i}{D_h},\quad
  M_h^2=\frac{\sum_i w_{hi}\|v_i\|_2^2}{D_h},\quad D_h=\sum_i w_{hi}.
\]
The weights use the original BF16 dot products, scaled by \(1/\sqrt{128}\) and shifted by a single paid reference per head. Run one call at a time. The inherited gate installs its risk constants in a module global. Use separate processes for concurrent calls. The probability space supplies independent fair bits. One mark per row is shared across all four heads and levels. Integer seeds produce reproducible finite checks. A collection of checkpoint replays carries no simultaneous 95% guarantee.

The same reader has \(O(\sqrt n\,\mathrm{polylog}(n+1))\) expected **query** work, including dense exits, on the growing families specified below. The index is already published. Constructing it is a separate linear operation at fixed dimension. The growth premise uses totals computed before drawing the first mark. A byte saving on an individual call implies no such growth result. Conversely the constants in the theorem can be very large. [Li's candidate-generation question](https://arxiv.org/html/2610.24991v1#A1.SS9) · [Raised starting threshold](https://arxiv.org/html/2610.24991v1#A6.SS3) · [Earlier fixed-format construction](../../../../../drafts/shared-mark-retrieval-fixed-bf16-v3.tex)

## Published data and actual accesses

Use `layout(n)` in [dyadic_index.py](dyadic_index.py). Write \(z=\max(0,n-64)\). With \(b\) the bit length of \(z\), let
\[
 W=2^{\max(2,\lfloor(b-1)/2\rfloor-4)},\quad
 P=\max(128,W),\qquad m=P\lfloor z/P\rfloor .
\]
The sealed region at address \(r\) covers rows \([rW,(r+1)W)\). The reader buys row zero and \([m,n)\) as the exact retained set \(A\). For \(m=0\) it takes dense completion. The remaining regions exclude row zero. Each carries its original width and a known eligible count \(d_r=W-\mathbf1_{r=0}\). Each is a node of the chronological dyadic forest. There is a single disjoint frontier. Its shifts at width doublings happen at publication.

The writer's inputs are finite native 128-coordinate BF16 keys and values, a fixed packed bank, and a fixed list of scheduled phases. It never sees live attention queries, stops or marks. The phase record is selected using the position. There are at most twelve supported phases, in fixed direct-address order. Each phase has four stored templates \(a_h\), four nonnegative slopes \(\pi_{hg}\) per head and a positive diagonal \(g\). The shared projection matrix \(B\) has signed 16-bit numerators and denominator 4096. The offline fit selects useful constants. Soundness holds for any valid stored constants.

The writer computes \(d_i=B k_i\) exactly. At the start of the first page it copies the projected second row into the excluded sink's slot. This only duplicates an eligible point. The two 16-bit page rails, in units of \(1/64\), cover every eligible coordinate. Write \(c\) for their midpoint and \(z_i=d_i-c\). A node stores eight upward-rounded FP16 numbers per phase. Its first four use the partition of the transformed coordinates into four consecutive groups of 32. For one phase put
\[
 r_{ij}=\|g_j\odot z_{ij}\|_2,\quad R_{rj}\ge\max_{i\in r} r_{ij},\qquad
 S_{rh}\ge\max_{i\in r}\left(a_h^\top z_i+\sum_j\pi_{hj}r_{ij}\right).
\]
The second four \(S\)'s are signed. Adding the tilt to the projection **inside** the maximum preserves the association with the row's residuals. At unchanged page size, two neighboring records merge by taking their componentwise maximum. At a page-size change the writer rebuilds the old projected pages and pays the old raw K read. Partial pages stay in the exact suffix. The norm line bounds all sealed value norms. The descriptor carries \(\max_{i<m}\|k_i\|_\infty\).

[Access and Bounds](bounds.py) buy the descriptor, the shared bank and one phase, every rail, the radius stream and the selected phase's node records, and the norm line. These are contiguous aligned streams of known size. The sorted `LineBuffer` asserts monotone addresses, removes adjacent duplicates and loads only previously absent native two-line rows or one-line groups of four packed row strings. The retained set, each gap batch in region order, subsets of the sorted proposal list, and dense gathers all have this order. Its ordered gather never constructs an \(n\)-entry query bitmap. No packed row is decoded before a proposal. Because \(4\mid W\), a region with no proposals shares no packed line with an addressed region. Row zero is always bought separately.

## Live support calculation

For \(y=q_h/\sqrt{128}\) the solver proposes finite dyadic \(\beta\). It prices its residual by
\[
 E_h\ge\|y-B^\top\beta\|_1\ \max_{i<m}\|k_i\|_\infty .
\]
The solve's conditioning affects tightness only. Take any nonnegative reified \(\lambda_h\), and upper-bound \(u_{hj}=\|(\beta-\lambda_h a_h)_j/g_j\|_2\). For every eligible key in that region,
\[
 \begin{aligned}
 y^\top k_i
 &\le \beta^\top c+E_h+\lambda_h a_h^\top z_i+\sum_j u_{hj}r_{ij}\\
 &\le \beta^\top c+E_h+\lambda_h S_{rh}
       +\sum_j (u_{hj}-\lambda_h\pi_{hj})_+ R_{rj}.
 \end{aligned}
\]
The first inequality is Hölder in the original coordinates and Cauchy–Schwarz within each group. For the second, insert and subtract \(\lambda_h\sum_j\pi_{hj}r_{ij}\). Negative remaining coefficients can be discarded because every \(r_{ij}\) is nonnegative. The page box supplies both a lower bound and another upper bound by adding or subtracting \(|\beta|^\top\) times its vector of half-widths and \(E_h\). The reader intersects the two uppers, subtracts the enclosing endpoints of the paid origin with the appropriate signs, exponentiates outwards and reduces to 32 significant bits outwards. Call the resulting weight endpoints \(l_{hr},b_{hr}\).

For a two-group example, take residual rows \((5,0)\) and \((0,5)\), with unit diagonal, \(a=(1,0)\), \(\beta=(1,1)\), \(\lambda=1\) and \(\pi=(0,1)\). Other coordinates can be zero. Duplicate these rows to fill a node and use their negatives in another node of the same page to center its rails at zero. The template projections are \(5,0\), and the second-group norms are \(0,5\). Separate maxima give \(5+5=10\). The tilted maximum is \(\max(5+0,0+5)=5\), and both remaining coefficients vanish. Changing \(\pi\) to zero recovers the looser bound. Either choice remains valid.

### Row strings

The writer subdivides each page coordinate into \(2^{s_j}\) equal intervals. All row strings have 256 bits at the first depth and 256 further bits at the second depth. The allocation is shared and each second code extends the first. The writer unpacks the actual bits and checks membership at both depths. Put \(p_i\) for the cell midpoint and \(a\) for its half-width vector. It also stores an outward maximum \(r\) per page and depth on \(\|(d_i-p_i)/a\|_2\), assigning zero at a fixed coordinate. For \(w=|\beta|\odot a\) any \(\eta>0\) gives
\[
 \max_{0\le t\le1,\,\|t\|\le r} w^\top t
 \le \eta r^2/2 + \sum_j
 \begin{cases}
   w_j-\eta/2 & w_j\ge\eta,\\
   w_j^2/(2\eta)&w_j<\eta .
 \end{cases}
\]
This follows by maximizing \(w_j t_j-\eta t_j^2/2\) on \([0,1]\). Bisection selects a multiplier, then the code evaluates this inequality outwards and intersects with the ordinary box result. The radius, midpoint projection and \(E_h\) enclose the original score at either depth. An addressed row is removed only when this cap excludes every active head. After both tests the reader buys the exact original key if any head remains possible.

### Arithmetic obligations

[The interval library](../../../../../scripts/kv_cert_intervals.py) assumes ordinary IEEE binary64 arithmetic with gradual underflow. In the projection, `lattice` first verifies that integer rescaling is exact and fits. If any nonzero grid coefficient times the largest basis numerator times 128 could reach \(2^{53}\), publication rejects the input. The common exponent is at least \(-31-12=-43\), scores fit the rails and both centers and projected coordinates have magnitude below 512. Hence every projected partial sum is exact and the centered differences are exact. Cell edges and midpoints are also exact dyadics with at most seven subdivision bits beyond the rail precision and one midpoint bit. The writer rechecks actual membership independently of the tentative quotient. Every normalized residual uses an upward absolute difference and division. Zero spans are verified directly.

For the other row contractions `dot_bounds` assumes ordinary double products with arbitrary binary64 summation order or FMA and dimension at most 128. With \(u=2^{-53}\), the usual product/sum expansion has relative **absolute-sum** coefficient \(\gamma_{256}=256u/(1-256u)\). Products that underflow incur at most \(2^{-1074}\) absolute error each. The companion sum of magnitudes has the same error form. Thus multiplying its computed value by \(2^{-41}\), adding \(2^{-900}\) and rounding upwards encloses the first error even after bounding the exact magnitude from the second. Endpoints are widened once more. The code rejects nonfinite intermediates. The fit, multiplier, bisection choices and nominal early output need no accuracy assumption beyond finite checked uses. FP16 publication converts then increments a word if necessary and explicitly verifies the resulting real upper bound. Range failures leave the native backing available.

## The paid grid and the four emitted vectors

[The actual controller](issue.py) buys the exact BF16 integer dots and V for \(A\) first. For each head it takes the largest of these dots as its origin. No global pivot or score-order oracle is used. Exact shifted logits can be positive. Let \(a_i,c_i\) be the lower and upper weights on \(A\) and \(D_A^-\) the reified positive lower sum. With head subscripts omitted, form the exact dyadic totals
\[
 L=D_A^-+\sum_r d_r l_r,\qquad U=\sum_{i\in A}c_i+\sum_r d_r b_r,\qquad
 \Lambda=\max(D_A^-, L/2).
\]
Thus \(0< L/2\le\Lambda\le L\le D\le U\). We raise the retained-mass start when the purchased regional lower bounds warrant it. The five convenience divisors are \(512,896,1280,1792,2560\), with exact thresholds \(\tau_j=\Lambda/d_j'\) for divisor \(d_j'\). This preserves the [prior practical thresholds](../native-grants/README.md) when \(\Lambda=D_A^-\). This variant uses no speculative two-sided heavy-count certificate.

Before marks, test simultaneously for every head
\[
  \Lambda/2^{23}>\max_r b_r,\qquad
  1024 c_i\le1025 a_i\quad(i\in A).
\]
Append the divisor \(K=2^{23}\) exactly when these tests pass. The all-light precheck alone disables heavy decisions at every level where it holds. Above \(2^{25}\) rows omit the five optional checks to respect the interval library's reduction limit. If there is no valid level, take dense. Large calls keep exact rational thresholds and comparisons without converting them to binary64.

At a reached level use the largest directed upper \(b_{hr}/\tau_{hj}\) over active heads, clipped at one. At large lengths form this ratio exactly. At smaller lengths divide by a positive predecessor of the nominal rounded threshold and round upwards. [Gap generation and precision accounting](receipt-proof.md) show that buying a band reveals exactly the fresh addresses under its outward tick on the common tape. The probability of entry on increasing a previous cutoff \(a\) to \(p>a\) is \((p-a)/(1-a)\) among survivors. A decrease cannot revoke an old purchase. Every old proposal is eligible for reconsideration when thresholds fall.

The tests for exact membership are \(w_i\ge\tau U_i\) and for heaviness \(w_i\ge\tau\). A real hit must be under the purchased tick and cannot be discarded by either row cap. Its exact dot is among those fetched. On overlapping floating comparisons, `exact_event` refines the same latent mark and encloses \(\exp(-|\text{shift}|)\) in two dyadic ticks. For a positive shift it cross-multiplies by the reciprocal weight. At zero shift it compares rationals directly. Any unresolved comparison goes dense. Hence on a completed run all reached masks and first entries agree with the full real tape. A binary64 view of a mark by itself cannot decide a boundary.

For each head at level \(j\) the deterministic retained and heavy set \(H_j\) contributes its exact weights in the mathematical estimator. Every sampled light value contributes \(\tau_j\). In the early check, let \(C\) denote the true weighted center on \(H_j\), \(A'\) the sampled total and \(N'\) the sampled numerator. For the actual computed FP32 vector \(x\),
\[
 D\|x-o\| \ \le\
 \|N'-A'x\|+
 \left\|\sum_{i\notin H_j}(\tau_j I_i-w_i)(v_i-C)\right\|
 + |A'-D|\|x-C\|.
\]
The first and last norms on the right are enclosed on paid operands. For the middle term and the original denominator and energy use the [directed sampled-output proof](../../directed-sampled-output/proof.md) and its [gate](../../directed-sampled-output/gate.py). Its hypotheses hold at each preassigned head and level. The paid sealed norm bounds all random values. The first-entry product uses a lower endpoint for both the entry threshold and the correctly rounded mark, and is at most the true weight. The heavy set is deterministic at a fixed level. The gate checks both endpoints of the \(D\) interval against a positive lower bound on **original** energy. Convexity of the left side as a function of the substituted denominator and concavity of the right-hand square root extend the test through the interval. An unavailable arithmetic check cannot issue.

Use `allocated_logs(J, True)` with \(J\) the number of preassigned levels. The nested count, energy, variance and vector checks spend at most \(1/(80J)\) per fixed head and level. The actual early output is rounded before its residual is tested. For an armed terminal the [second-moment and rounding argument](issuer-proof.md) proves that it always emits and exceeds \(0.0468 M\) with probability at most \(10004/2^{23}<1/480\) per head. Its values and retained endpoints are exactly the paid matrices in `Run.step`. Terminal issuance needs no empirical lower energy and handles \(M=0\).

A union bound over the potential head-level events, before imposing any stopping decisions, costs at most \(4J/(80J)=1/20\). The terminal replaces one of these levels when present. Premature or selective use of dense changes no other head's budget. The dense path replaces the entire output by a deterministic, correctly rounded approximation with error at most \(0.00541M\). It purchases all remaining raw K and V and keeps its sunk index and row lines. Neither completing a tape after the call nor observing an empirical error can affect an issued vector.

## Expected discovery, including every dense exit

Consider an append-only family with a fixed number of phases, fixed dimension 128 and four heads. For all sufficiently large \(n\) require the following conditions on the inputs and purchased publication.

1. The native cache is finite-valued, the requested phase is published, all writer and live regional range checks succeed, and every true logit relative to the paid origin lies in \([-100,100]\). The retained intervals pass the explicit relative-width test. These are pre-mark restrictions. The row-code arithmetic is finite on the stated packed ranges.
2. Each purchased ratio \(U_h/L_h\) is at most a constant \(C\) independent of \(n\). Equivalently one may require these bounds from some length onwards. All heads pay for \(L_h,U_h\) on every call. A small conditional average observed after stopping would be insufficient.
3. The source provides independent fair bits on request. Ordinary finite arithmetic follows the stated outward model. Use the standard growing-address model for the asymptotic claim, with \(O(\log(n+1))\)-bit indices, adequate local storage, ordinary integer arithmetic and no external outages. The executable uses NumPy arrays, fixed-width machine indices and finite diagnostic hashes. Its finite receipts do not simulate unbounded address spaces. No device-bandwidth, allocation-failure or service-speed assumption is implicit in the work estimate.

Every node has \(d_r\ge W-1\) eligible rows, including the one containing the sink. Therefore
\[
 b_{hr}\le\frac{U_h}{W-1}\le\frac{C L_h}{W-1}
 <\frac{L_h}{2K}\le\frac{\Lambda_h}{K}
 \qquad\text{as soon as }W-1>2KC .
\]
Since \(W=\Theta(\sqrt n)\), this holds eventually. This proves the terminal is armed and every unretained weight is light. For \(n>2^{25}\) this is the only level. In particular, a fixed probability of a statistical early failure can never force a scan at large lengths in this regime.

The model is nonempty. For a simple example take keys with alternating first coordinate \(\pm 1/8\), other coordinates zero, and queries supported on the first coordinate with coefficients in \(\{1,2,3,4\}\). Take unequal bounded BF16 values. The frozen transformation and either sign pass the lattice test. Even page widths give the same two-point page, apart from the excluded sink, whose remaining first page still contains both signs. Fix the same solver and frozen bank as in the [range fixture](check_reader.py). The first column of the basis has maximum absolute value \(0.20361328125\). Centers are zero and rail half-widths at most \(1/32\) on every even page. The four returned \(\beta\)'s have 1-norm below 5, \(E<4\cdot10^{-6}\) and the absolute origin is below 0.045. Hence even with the stated widenings, shifted box endpoints are within \([-0.21,0.21]\). Intersecting with the tilted supports only tightens the upper bound. All resulting weight bounds lie in \([0.8,1.25]\), so \(U/L<2\), uniformly across valid summation orders. The retained weights meet the relative test. The frozen phases have \(|a|<2\), \(0.12<g<0.51\) and \(\pi<1.36\), well within the FP16 support range on these points. Directly, \(L\ge0.8n\) and \(b\le1.25\) suffice for arming by \(n>2^{25}\) here. This example does not require exactly uniform attention.

For \(b=\lceil\log_2(n+1)\rceil\), \(P_b=\max(64,2b)\) and \(\tau_{h,*}=\Lambda_h/K\), let
\[
 p_r=\min(1,\max_h b_{hr}/\tau_{h,*}),\qquad
 \bar p_r=2^{-P_b}\lceil 2^{P_b}p_r\rceil .
\]
The exact big-length branch uses these ticks. Let \(X\) count all final proposals on the **unconditional** completed conceptual tape, whether or not reached. Independence across addresses gives a Poisson-binomial variable with
\[
  \mu=\mathbb E X=\sum_r d_r\bar p_r
  \le n2^{-P_b}+\sum_h\frac{\sum_r d_rb_{hr}}{\tau_{h,*}}
  \le 1+2K\sum_h U_h/L_h\le 1+8KC.
\]
Also \(\mathbb E X^2\le\mu+\mu^2\). Even a partial band stopped by a precision guard can only have installed true upper-envelope arrivals. The proof needs no outer proposal cap or artificial count-based fallback.

### Exit ledger

* Empty pools, missing phases, disabled projections, unsupported score ranges, failed retained tests and absent grids are impossible eventually by the stated assumptions and the preceding arming argument. All heavy classifications are predetermined light. The finite-grid arithmetic branch has been bypassed. A completed terminal cannot reject.
* With the call-wide horizon, the [codec guard](receipt-proof.md) costs probability \(O(n^{-5})\) including all terminal gaps, endpoint rounding and adaptive history. Earlier ambiguity never supplies a fresh independent retry.
* For the external event guard set \(B=256+8b\), within the codec's conditional prefix limit. Its mark interval has width at most \(2^{-B}\). Its exponential interval has width at most \(2^{1-B}\) by [the integer recovery routine](issuer-proof.md). For negative shifts divide the error by \(\tau\). For positive shifts invert the enclosure of \(e^{-s}\). Since \(e^{-s}\ge e^{-100}\), its computed lower endpoint is at least \(e^{-100}/2\) for this \(B\), and inversion multiplies the width by at most \(4e^{200}\). Also \(\tau\ge 1/K\) on the exact-only branch, because a retained maximum has exact weight one and the large branch sums its lower endpoints exactly. Thus an unresolved comparison puts the **original** uniform mark within \(O(2^{-B})\) of a fixed true threshold, uniformly in the call. Union over all four heads and all \(n\) possible addresses, without conditioning on proposal or survival, gives \(O(n^{-7})\). This includes exact ties of probability zero. The small practical branch is a finite prefix of the growth statement.
* The ideal source has zero outage probability. The implementation charges a bad or failed bit delivery as a dense exit. Under a separate outage model a probability \(p_n\) adds up to \(O(n p_n\,\mathrm{polylog}(n+1))\) expected work. A constant probability of full completion can erase sublinearity.

### Receipt correspondence

| Paid operation | Implementation and finite evidence | Growth charge |
| --- | --- | --- |
| Index, rail search, phase and norm | `Access.metadata`, `K_terms_B` and `norm_B` | \(O(n/W+n/P+1)=O(\sqrt n)\) words |
| Reference and mass floor | `Run.dots(retained)`, exact maximum, `plan`, `origin_rows` and `grid` | \(O(P+64+n/W)\) bounded-width terms and exact dyadic totals |
| Proposal addresses and source bits | `Run.propose` and `GapTape.receipt`, including failed entropy, all survivor gaps and AVL operations | \(O((n/W+X)\,\mathrm{polylog}(n+1))\) |
| Row refinement, exact events, V and arithmetic | `Run.refine`, `classify`, `step`, `operations` and `traffic` | \(O((P+X+1)\,\mathrm{polylog}(n+1))\) for fixed levels, plus at most \(O(X^2)\) local bookkeeping comparisons |
| Optional ordinary-mass report | `Run.k3`, including revisited exact dots and unopened counts | \(O((P+n/W+X)\,\mathrm{polylog}(n+1))\) |
| Dense recovery | `Run.__init__`, `sunk`, `dense_dot_rows` and `dense` | \(O(n\,\mathrm{polylog}(n+1))\) per exit |

The counts include the whole exact suffix, both row strings, raw keys on false proposals, every repeated local test, and arithmetic on a common denominator. For large \(n\), the signed score differences have fixed bit width, the event precision is \(O(b)\), and integer Taylor terms, powers and exact numerator accumulators use polynomially many bits in \(b\). There are at most a constant number of sparse sorted merges over \(O(P+X)\) IDs. The sets used for proposed IDs and first entries touch at most \(X\) elements, so even quadratic behavior has bounded expectation. The dense branch has no extra unbounded marked rejection loop. Thus the total expected cost of dense exits is \(O(n^{-4}\mathrm{polylog}(n+1))\), while the rest is \(O(\sqrt n\,\mathrm{polylog}(n+1))=o(n)\).

The disjoint pre-prefix skips, exact sample, and norm certificate do not bound ordinary missed mass by 2.5%. `Run.k3` computes the upper weight of all remaining raw keys by removing the purchased row counts from the disjoint node bounds. It divides this by itself plus a lower bound on bought mass. An additional K3-only scan is costed separately whenever this cap fails. Multiplying a coarse bound by all unread counts can be very loose even on a correctly issued call. [K3 criterion](../../../../../investigation/4a3f1fea-5093-48ff-9bec-50b9d2affce3.md) · [K4a criterion](../../../../../investigation/7461a2a8-ef42-45f8-835d-0510f1ce557c.md)

[Controller fixtures](check_reader.py) · [Fixture receipts](evidence/reader-checks.json) · [Arithmetic fixtures](check_terminal.py) · [Exact gap fixtures](check_gaps.py)
