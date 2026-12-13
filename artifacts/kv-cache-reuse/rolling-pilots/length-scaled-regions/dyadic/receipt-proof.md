# Progressive shared marks on disjoint index regions

This component accepts purchased regional score envelopes. Its proposals contain every address that can pass at least one of four heads and exposes the same continuous mark to every head and reached level. The region table, gap arithmetic, conditional mark bits and retained addresses are query-local. The caller owns all backing-index, original K/V, certificate and dense work. The finite-bit algorithm implements the conditional law in the merged manuscript. [Fixed-BF16 manuscript, shared-mark law and charged arithmetic](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/drafts/shared-mark-retrieval-fixed-bf16-v3.tex) · [Charged receipt correspondence](https://github.com/robbiemu/sufficient-work/blob/43ba6a4221b72b403f44703509f686729da84f02/lean/KVReads/SharedMarks/ChargedFixedBF16.md)

## Paid entry points

Use `GapTape(seed, horizon=n)`, where `n` is a whole-call address bound chosen before drawing bits. Supply the full visible length when the pool excludes a deterministic suffix. Regions are fixed pairwise-disjoint half-open intervals. They can be registered in any visiting order. Passing `start=1` omits deterministic row zero. Each call to `advance(start, stop, cutoff)` returns a sorted list of newly exposed row IDs. The call finishes the local generation for this region before the driver receives the list. Its receipt charges the entire list even if the driver reaches a proposal cap while consuming it.

Let \(\ell=\lceil\log_2(n+1)\rceil\) for \(n\ge1\) and \(P=\max(64,2\ell)\) at the default resolution. A finite nonnegative rate is clipped to one and rounded **up** to a multiple of \(2^{-P}\). Positive infinity gives a unit envelope. A binary floating input denotes its exact dyadic value. The score caller must first supply a directed upper rate for the mathematical score. Each region preserves its largest purchased tick. A repeated or decreasing request returns an empty list. A requested rate of zero buys no proposals and a rise to one deterministically emits all remaining addresses.

`mark(row)` returns the provably nearest ties-to-even binary64 view of an exposed mark. `interval(row,bits)` returns closed rational endpoints on that same mark using at least the requested number of bits of its **conditional** uniform. Existing longer prefixes are reused. An equality-sensitive comparison can first use a conservative neighbor enclosure of `mark(row)`, then refine the interval and its directed weight threshold on overlap. For example, the exact mark 1/2 + 2⁻⁶⁰ rounds to binary64 1/2 and misses a true cutoff of 1/2. The fixture exercises this case. The binary64 view can legitimately be zero or one after rounding. Calling `mark` or `interval` on an unopened row raises an error.

The reader chooses its stream once. An integer seed selects Python's deterministic Mersenne Twister replay. `seed=None` uses `SystemRandom.getrandbits`. A `bit_source` callable or object with `getrandbits(k)` can supply independent fair bits. All exact distributional and expected-cost claims below concern independent fair bits. The seeded replay checks implementation decisions for a fixed input and operation order. The exact masks from two policies can be compared on the terminal vector of one run. Reusing a seed across different request schedules may assign different marks to the same address.

## Conditional law, rank lift and coupling

Within one region having \(m\) rows, suppose all marks at most \(s\) have been exposed. Given the past paid view, the remaining marks are independent uniforms on \((s,1]\). For a raised cutoff \(t\), they enter independently with hazard
\[
p=\frac{t-s}{1-s},\qquad q=\frac{1-t}{1-s}.
\]
For \(u\) unseen rows, inverse sampling with an independent uniform \(W\) returns \(u\) for \(W\le q^u\) and otherwise returns the unique \(g<u\) with \(q^{g+1}<W\le q^g\). These outcomes have probabilities \(q^u\) and \(q^g(1-q)\). Their products over successive gaps give the direct Bernoulli probability of any ordered pattern. On every new address, the reader installs \(U=s+(t-s)V\) with a fresh uniform \(V\). Each survivor remains uniform on \((t,1]\). This proves the invariant by induction, including predictable adaptive raises and early stops.

The old address list stays sorted and fixed throughout a band. With cursor at the next possible physical address, skipped complement count \(g\) initially gives candidate `cursor+g`. Every prior address at or below the candidate moves it forward by one and consumes that old position. This loop ends at the correct next complement address. Moving the cursor past that address preserves the invariant. The algorithm traverses only installed old positions during this lift. It merges the fresh sorted list with the old list exactly once at the end. Across \(J\) passes each installed ID contributes \(O(J)\) lift or merge visits.

One iid bit source can be consumed adaptively. Conceptually label a fresh bit stream for each gap and each first-entry handle. The next bit requested from any label is independent of the entire collection of prefixes already exposed. Sequential source draws have the same finite transcript law. The software retains every local mark prefix and appends only previously unused bits. A purchased 64-bit entropy block can leave a private reservoir for later requests.

`complete(m)` freezes the paid view and returns a dense checker sequence on rows zero through \(m-1\). It preserves every installed prefix, fills each untouched regional row independently above the last attained tick, and draws on the whole unit interval outside registered regions. Its separate `interval(row,bits)` resolves any binary64 boundary in an external full-scan check. `np.asarray(tape.complete(m))` yields a binary64 vector. Checker purchases and its local dense array are separated in `complete(m).receipt()`. They leave `tape.receipt()` unchanged. A reader that triggered the precision guard inside a partly completed band goes directly to dense and makes no sparse claim for that band.

For example, at initial tick \(1/4\) and later tick \(1/2\), a survivor enters on the second band with probability \(1/3\). Its unconditional second-entry probability is \((3/4)(1/3)=1/4\). An independent fixture forces every one of \(3^5=243\) first-band, second-band and residual assignments on five rows and checks each proper complement lift and exact pattern probability.

## Finite gap inversion and rounding

The survival routine stores floor and ceiling integer ticks at precision \(b\). Directed fixed-point multiplication of two intervals in \([0,1]\) increases the sum of their widths by at most \(2\cdot2^{-b}\). The starting rational \(q\) has width at most \(2^{-b}\), with integer operands of at most \(P+1\) bits on this grid. Induction on products gives width at most \((3r-2)2^{-b}\) for \(q^r,\ r\ge1\). Repeated squaring builds at most \(O(\ell)\) binary powers at a precision. The binary search uses at most \(\lceil\log_2(u+1)\rceil\) survival comparisons before any precision retries. Each power uses \(O(\ell)\) fixed-point products.

The uniform prefix gives the closed interval \([k,k+1]2^{-b}\). A survival test accepts \(W\le q^r\) if its upper uniform endpoint is at most the lower power endpoint. It rejects if the lower uniform endpoint is strictly above the upper power endpoint. Overlap extends the **same** prefix in at most 32-bit increments. An ambiguous comparison at precision \(b\) puts \(W\) within \((3u+1)2^{-b}\) of one of at most \(u+1\) fixed cutpoints, conditional on all earlier paid history. A union bound gives probability at most \(8(u+1)^2 2^{-b}\). The implementation starts at \(b_0=\max(64, 2\lceil\log_2(u+1)\rceil+5)\), unless a test supplies a smaller cap. Thus the expected additional bits above \(b_0\) are bounded by a constant. A \(b\)-bit stage has cost polynomial in \(P+b+\ell\) with schoolbook integer arithmetic. The geometric precision tail bounds its expected cost by a polynomial in \(\ell\) for fixed resolution and \(P=O(\ell+1)\).

Rounding a conditional mark computes both exact dyadic endpoints and rounds each to binary64 using integer nearest-even comparisons. Binade spacing is \(2^{e-52}\) in the normal range and \(2^{-1074}\) in the subnormal range. Agreement of the two endpoint words certifies the returned word for every possible continuation of the prefix. There are fewer than \(2^{62}\) binary64 rounding midpoints in \([0,1]\). After transforming a fixed band back to \(V\)-space, each midpoint can touch at most two closed prefix cells of size \(2^{-b}\). Therefore the chance of continued rounding ambiguity at \(b\) conditional bits is at most \(2^{63-b}\), uniformly in the purchased band before its conditional mark is drawn. Charge each new handle once for all its possible rounding work, even when a controller requests rounding only after an earlier observation of that handle.

Pure zero and pure one streams have zero probability in the fair-bit model. The integer rounding implementation also handles these cases explicitly when the two endpoints round together. A constructed stream that tracks a gap boundary or a binary64 midpoint forever reaches a finite precision guard. The implementation raises `PrecisionLimit` and exposes its partial local bill. Equality never silently changes a mask. Caps lowered for fixtures have their own finite-run behavior.

## Precision exits and receipt

With `horizon=n` the default guard is
\[
B=\max(1152,P+32)+8\max(1,\ell).
\]
At most \(n+JR+1\) gap requests can be made across \(R\) disjoint nonempty regions and \(J\) visits per region, including the unfinished request. Each new row is installed once. By a conditional union bound for each fresh gap and each fresh handle, the probability of any **codec** precision exit in inversion or binary64 rounding is at most
\[
\left[8(n+1)^2(n+JR+1)+n2^{63}\right]2^{-B}=O(n^{-5})
\]
for fixed \(J\) and \(R\le n\). This estimate includes the first small region of a growing call. Omitting the horizon makes the default guard depend on the largest registered address so far. A fixed guard on an early small region cannot supply this whole-call dense-tail bound.

For external exact hit tests, a nonempty band has width \(\Delta\ge2^{-P}\). Computing a directed true cut to absolute width \(2^{-P-b}\) suffices for width \(2^{-b}\) in local \(V\)-coordinates. If the two directed enclosures still overlap, \(V\) is within \(2^{1-b}\) of its fixed true cut. This has conditional probability at most \(4\cdot2^{-b}\). With four heads and a fixed external grid, charge all \(HJ\) possible tests of every installed mark. Preplanned true cuts independent of the current marks make this union applicable after an adaptive stop. A controller that tests up to \(B\), or to within 31 bits of it, obtains a further \(O(nHJ\,2^{31-B})\) dense-exit probability. This argument also requires polynomial-cost directed score refinement at precision \(P+b\). The codec counts each requested mark bit and interval operation. A caller that simply requests more than \(B\) can deliberately trigger dense on every call and needs a different estimate.

The local receipt reports physical source bits in 64-bit multiples. With a functioning source,
\[
\text{random_bits}=\text{gap_bits}+\text{mark_bits}+\text{unused_reservoir_bits}.
\]
It also reports gap counts, gap comparisons and retries, directed divisions and integer products, maximum grid/gap/mark/input widths, addressed AVL node visits/rotations/allocations, complement IDs passed and merged IDs written. The two AVL maps give deterministic \(O(\log(n+1))\) addressed comparisons per lookup or insertion in any region order. Their live nodes number \(R+X_{\rm installed}\). A comparison, pointer operation or local index move costs polynomially many bit operations in its address width, and a product on \(b\)-bit operands has a schoolbook \(O((b+1)^2)\) allowance. These counts describe logical operations in Python, with local object and allocator traffic absorbed by the bit model. They are separate from measured cache-backing lines and device time. A failed external entropy source raises `EntropyError`, freezes paid discovery and records the failed request. The ideal functioning source has zero such events. Operational outages with probability \(p_n\) would add \(O(n\,p_n\,\mathrm{polylog}(n+1))\) expected dense work.

## Growth interface for the enclosing reader

Take a mark-independent purchased partition with \(R=O(\sqrt n)\) regions of sizes \(m_r\), fixed \(H,J\), and directed \(B_{hr}\ge w_{hi}\) on each region. Let \(\tau_{h,*}\) be a preplanned terminal threshold with all reached rates dominated by
\[
c_r=\min\!\left(1,\max_h B_{hr}/\tau_{h,*}\right).
\]
A mark-independent bound \(\tau_{h,*}\ge L_h/K\), purchased upper totals \(\sum_r m_rB_{hr}\le C L_h\), and fixed \(C,K\) imply
\[
\mu=\sum_r m_r\left\lceil 2^P c_r\right\rceil 2^{-P}
\le \sum_h \frac{\sum_r m_rB_{hr}}{\tau_{h,*}}+n2^{-P}
\le HCK+1.
\]
One can replace \(HCK+1\) with any deterministic correctly purchased upper bound \(\bar\mu\). The full-tape final proposal count \(X\) is Poisson-binomial across addresses. The code installs at most \(X\), even for adaptive early termination. Merely observing a small total after looking at marks does not give this domination.

Since \(\mathbb E 2^X=\prod_i(1+c_i^{\rm up})\le e^\mu\le2^{2\bar\mu}\), an outer cap \(A=\lceil2\bar\mu\rceil+3\ell\) has overrun probability at most \(2^{-3\ell}\). A band eagerly generated before the outer controller sees its proposal cap already appears in the local receipt. Its costs are included by charging every reached band and installed handle. Each band needs at most one terminal gap and one gap per fresh address. The total expected gap requests are at most \(JR+\mu\). Conditional expected work per request is polylogarithmic. Merge and lift work is \(O(JX)\), and addressed AVL work is \(O((JR+HJX)\log(n+1))\) before multiplying by comparison and refinement costs. Thus the expected paid **codec** work is \(O((JR+\bar\mu)\,\mathrm{polylog}(n+1))\), including fair bits. Under the stated regime this is sublinear. Each guarded or over-cap dense completion costing at most \(n\,\mathrm{polylog}(n+1)\) contributes only \(O(n^{-2}\mathrm{polylog}(n+1))\) in expectation.

This estimate has a concrete terminal dependency. A completed controller needs a terminal certificate that always issues in its stated regime, or a separate vanishing tail for its terminal rejection. For the merged centered-second-moment rule, a mark-independent schedule with \(\tau_{h,*}\le \beta L_h/[4(1+\alpha^{-2})]\), with \(L_h\le D_h\), supplies the terminal estimator-risk premise. Heavy weights use their deterministic exact contribution and have zero sampling variance. The actual emitted FP32 enclosure, heavy classification, endpoint construction, reference or pivot search, index access and payload refinement must each be covered by the enclosing reader and its own receipt. Any other unconditional dense switch likewise needs its own tail or a finite small-\(n\) bound. Ordinary unopened K3 mass uses the original weights and belongs in a separate measurement.

## Reproduce the finite fixtures

Run `python -B "$PACK/check_gaps.py"` with assertions and Python 3.12.10. Set `PACK` as in the [replay instructions](README.md). The fixture uses directed rational powers, all ordered first/second/residual assignments, direct rational hit thresholds, an independent exact-Fraction binary64 oracle, adversarial endpoint streams and reverse/forward/shuffled AVL insertion. It checks 768 matched four-head regional decisions across adaptive histories and proves physical-bit conservation before and after checker completion. A \(2^{40}+257\)-row call emitted seven addresses with eight gap requests, 312 survival comparisons and 704 physical bits. [Fixture entry point](check_gaps.py) · [Executable module](gaps.py) · [Fixture output](evidence/checks.json)
