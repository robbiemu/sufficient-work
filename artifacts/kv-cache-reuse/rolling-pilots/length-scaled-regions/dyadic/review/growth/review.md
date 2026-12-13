# Independent review of dyadic discovery and issuance

**Supports the corrected claim** for one exogenous four-head call under the stated arithmetic, fresh independent fair bits, default precision guards and serial use of the gate. The conclusion covers the actual FP32 vectors and the expected paid query work on the specified growing family. Publication is a separate cost. The seeded replays test decisions on particular tapes.

I reviewed the three proofs and issuing modules against base `43ba6a4221b72b403f44703509f686729da84f02`. [SHA256SUMS](SHA256SUMS) pins the reviewed files. The corrected `proof.md` hashes to `24ed3e0150082552b0301db314c209c23e99c3d89ba64ab04669a742d8232244`. The 24 receipts have concatenated-digest SHA-256 `09e59c54bfd14258768c043eced4278f7f23869c2bf0b9ac133a47936de6807f` in [ledger order](ledger.py).

## Corrections checked

The earlier scalar illustration (`27b9c6055337`) gave a point projection 5 and norm 0. A positive diagonal forces that point to be zero. The replacement two-group example works. With \(g=1\), \(a=(1,0)\), \(\beta=(1,1)\) and \(\lambda=1\), the residual norms of the query are \(u=(0,1)\). Choosing \(\pi=u\) leaves zero exact correction and gives joint support 5, while \(\pi=0\) gives \(5+5=10\). I checked `publish` and `residual_norms` with the stated \(\beta\), identity basis, 2 then 4 bits per coordinate, width 4 at 192 rows, alternating \(5e_0,5e_{32}\) at indices 4–7 and their negatives at 8–11, all other keys zero. Rails center exactly at zero. The numbers 5 and 10 describe the exact geometry. The outward FP16 supports round up to 5.00390625 and the directed correction can be slightly positive even when it vanishes mathematically.

The initial `issue.py` (`c3d83ce90915`) raised `OverflowError` on a valid finite example. Use 4,160 rows, four identical queries beginning \((8000,20)\), all values one, all keys zero except row zero and the last 64 keys beginning \((-1,-1)\). Individual exponentiated weights fit, but 4,095 regional lower weights raise the first threshold above binary64 range. In `550723fb5dfc`, `check_reader.overflow` routes to dense, spends 1,133,696 K bytes and 1,064,960 V bytes, uses zero random bits and emits all ones.

The earlier `np.unique` could hash the whole retained suffix. The corrected `LineBuffer.take` (`5e68820f8d7c`) removes adjacent duplicates on monotone IDs. All controller gathers have that order, including dense completion. Forty tracked gathers checked duplicate, empty and previously cached requests. No line was loaded twice.

## Independent argument

The projected lattice check makes each projected partial sum exact. The stored rail and FP16 checks cover the serialized cells and signed supports. Subtracting the nonnegative multiple of each tilt inside the group residual leaves only positive coefficients to pay against radii. The dual cell bound holds for any chosen positive multiplier. Binary64 product and reduction slack exceeds the \(256\)-roundoff bound, with an absolute allowance for underflow. These checks give outward live weight bounds independent of solve quality.

For a rise from \(s\) to \(t\), survivor ranks enter independently with probability \((t-s)/(1-s)\). The product of successive geometric-gap probabilities equals each Bernoulli pattern's mass. Conditional uniform marks within that band and the common carried prefixes therefore reproduce the full tape almost surely. Every hit survives both filters. Overlap uses the same handle and a directed exponential comparison, or exits dense.

At a fixed early level I checked the two count tails, energy lower bound, centered variance upper bound and vector Bennett event in the inherited gate. They spend fractions \(1/12,1/12,1/6,1/6,1/2\) of \(1/(80J)\). The first-entry lower products and an interval for the numerator residual of the actual FP32 words use paid inputs. The two denominator endpoints suffice by convexity of the residual allowance against a concave square root. A union over the preplanned levels and heads permits the observed stops.

For the all-light terminal, centering at the true output gives numerator second moment at most \(\tau DM^2\) and mass variance at most \(\tau D\). Thresholds \(DM/100,D/2\) cost at most \(10004/2^{23}\) per head. Retained lower coefficients lose at most \(\rho DM\) in centered norm and \(\rho D\) in mass, \(\rho=1/1024\). The retained maximum makes the denominator positive on every completed tape. BF16's smallest nonzero magnitude and FP32's half-subnormal gap give \(\kappa^2=2^{-17}\) for rounding the true mean. Nearest rounding of the computed rational adds at most twice its pre-rounding error. This gives terminal error below \(0.046755M\) on the good event and six-level call risk below \(0.046437\). Five early levels alone cost at most \(0.05\). Taylor approximation and rounded squaring lose less than two grid ticks in dense recovery. Splitting relative and absolute losses gives deterministic dense error below \(0.005409M\). Zero energy returns zero.

For large \(n\), \(W,P=\Theta(\sqrt n)\). Each upper weight obeys \(b_{hr}\le CL_h/(W-1)<\Lambda_h/2^{23}\) eventually. Thus only the terminal remains, with no statistical rejection. For its unconditional proposal count \(X\), upward ticks cost at most one extra expected address and \(\mu=E X\le 1+8\cdot2^{23} C\), \(E X^2\le\mu+\mu^2\). The index, reference search on row zero and the exact suffix, precomputed page bounds and ordinary mass report cost \(O(\sqrt n+X)\) terms. At most \(O(n/W+X)\) gap requests, AVL searches, random prefixes, row refinements, repeated dots, sorted merges and exact accumulation each cost polylogarithmic work per item. Proposal-only sets can cost \(O(X^2)\) comparisons. With \(b=\lceil\log_2(n+1)\rceil\), precision limits are \(O(b)\). At the codec limit \(B\ge1152+8b\), each fresh gap or conditional handle has ambiguity probability at most \((8(n+1)^2+2^{63})2^{-B}\) given the exposed history. Even a union over \(O(n)\) requests gives \(O(n^{-5})\). At \(256+8b\) bits, bounded true shifts and \(\tau\ge2^{-23}\) place any unresolved hit within \(O(2^{-256-8b})\) of a fixed threshold on its original uniform. Union over four heads and all addresses costs \(O(n^{-7})\). A dense exit costs \(O(n\operatorname{polylog} n)\), so dense recovery adds \(O(n^{-4}\operatorname{polylog} n)\) in expectation. Total expected query work in the growing-address model is \(O(\sqrt n\operatorname{polylog} n)=o(n)\). External outages and an extra K3-only completion lie outside this query theorem.

## Checks and scope

[The bank check](example.py) finds maximum first-column magnitude 0.20361328125, maximum \(\|\beta\|_1=4.087007522583008\) and rationally bounded \(E<3.708412\cdot10^{-6}\). The 12 phase records meet the stated ranges. Alternating signs give centered rails of half-width at most \(1/32\). Even with outward slack the shifted boxes lie in \([-0.21,0.21]\), giving \(U/L<2\) and arming above \(2^{25}\) rows.

[A fixture with unequal retained weights](mixed.py) exercises the exact-only branch at 192 rows by lowering its length switch. It checks 51, 22, 12 and 5 hits among 59 proposals against completed mark intervals and high-precision weights. Exact rational neighbor comparisons matched every emitted FP32 word.

The 24 receipts contain 285 early checks and 96 stopped heads, no terminal calls and no K3 passes. I checked levels, risk, output hashes, rechecks, dot and value requests, line totals and entropy conservation. The largest issued bound was 0.049915893 and the largest reported observation was 0.008476766, rounded upward. The paired raw-capture replay is separate. Gap and arithmetic fixtures matched byte-for-byte. Only the reader fixture's two observer `max_error` values differed from the saved JSON, by less than \(9\cdot10^{-19}\). All words, stops and charges matched.

This gives a conditional route to zero missed sample hits in [Li's sense](https://arxiv.org/html/2610.24991v1#A1.SS9). The ordinary-mass K3 criterion, the six-head K4a comparison, serving speed and any new Lean correspondence remain outside this review.

## Reproduction

From the repository root, set `PACK` to the dyadic directory, `REVIEW` to this review directory and `PYTHON` to the pinned assertion-enabled Python 3.12.10 with NumPy 2.5.5.

```sh
rtk proxy timeout -k 5 90 env PYTHONPATH="$PACK" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACK/check_reader.py"
rtk proxy timeout -k 5 90 env PYTHONPATH="$PACK" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACK/check_terminal.py" --large-tie
rtk proxy timeout -k 5 90 env PYTHONPATH="$PACK" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$PACK/check_gaps.py"
rtk proxy timeout -k 5 90 env PYTHONPATH="$PACK" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$REVIEW/example.py" "$PACK"
rtk proxy timeout -k 5 90 env PYTHONPATH="$PACK" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$REVIEW/mixed.py"
rtk proxy timeout -k 5 90 env PYTHONPATH="$PACK" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 "$PYTHON" -B "$REVIEW/ledger.py" "$PACK"
```
