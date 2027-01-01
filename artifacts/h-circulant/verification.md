# Circulant checks and review boundaries

Base `f01269e9b1b8ebae9712ad309817db0974443ef3` in an isolated worktree on srvmini3. The new files are identified by SHA-256 in the result and review records linked from the [checkpoint](../../docs/hadamard-circulant.md). The base alone does not contain the additions. There is no revision of the HS or H2 criterion here.

**Source boundary.** We read the statement on the rendered first page of [Eriksson v1](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/ARR-2026-75WS8EBMVT80ZAJD-v1.pdf#page=1), [pinned here](../h-followup/verification.md). Assume the stated Theorem 1, including the bound on the **whole circle**. We did not verify its proof or its Lean archive. The conditional consequence for [Problem 1.4](https://math.bme.hu/~matolcsi/45onflatorthogonalmatrices.pdf#page=2) is explained in [phase.md](phase.md). There is no priority claim. The supplied-word results have their own, sampled hypotheses.

**Review method.** The requested subagent model was `gpt-6.3-astra`. Orientation used Medium, implementation and numerical experiments High, and proof work and fresh independent audits Max. The model catalog listed these combinations and the launch requests specified them. The agent status view supplies no separate attestation of the serving model. The checks below are AI reviews in separate contexts. They convey no human endorsement. The project's editorial decisions remain separate.

## Replay

Select a Python environment with NumPy before running the commands from the repository root. The numerical run used Python 3.12.16 and NumPy 2.5.4 on Darwin arm64. The integer checks also ran under Python 3.15.2. We repeated all eleven checks on the same host with the repository workflow’s pinned NumPy 2.5.5 in a separate temporary directory. All eleven passed and the captured standard outputs were byte-identical to those with 2.5.4. This repeated the replays, without retiming calibration or running a remote workflow. A change in rounding can fail a digest even when an aggregate score changes little.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B artifacts/h-circulant/phase.py
python3 -B artifacts/h-circulant/joint_check.py
python3 -B artifacts/h-circulant/recover.py
python3 -B artifacts/h-circulant/panels.py
python3 -B artifacts/h-circulant/bench.py --check
python3 -B artifacts/h-circulant/transfer.py
python3 -B artifacts/h-circulant/edge_proof.py
python3 -B artifacts/h-circulant/edges.py --check
python3 -B artifacts/h-circulant/projection.py --check
python3 -B artifacts/h-circulant/oracle.py
python3 -B artifacts/h-circulant/products.py
~~~

All eleven commands passed. The benchmark checks recompute decisions from the saved plans, inputs and seeds. They check phase sums and recorded scores. Replay cannot authenticate the original wall times or prove the order of events from the stored hashes. Use the fresh measurement commands in the individual reports with unused destinations to time another machine. No model weights, fresh inference or service changes are needed.

## Lean scope

With the project's pinned Lean 4.36.0 and Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`, run from `lean/`.

~~~sh
lake --wfail build WalshSigns.Research.Circulant WalshSigns.Research.CirculantLayer
lake env lean -DwarningAsError=true CheckCirculantAxioms.lean
~~~

| Written step | Lean declaration in `WalshSigns.Circulant` |
| --- | --- |
| Standard cyclic character, Fourier inversion and unit-modulus orthogonality | [`standard`, `kernel_spectrum` and `gram`](../../lean/WalshSigns/Research/CirculantFourier.lean) |
| Paired phases with a free unit-circle equation | [`endpoints_gram`](../../lean/WalshSigns/Research/Circulant.lean#L23) |
| Phase, chord radius and signed square root from the input column | [`lift_gram`](../../lean/WalshSigns/Research/Circulant.lean#L59) |
| Real-mode and lateral errors, combined with orthogonality | [`lift_bound` and `endpoint_certificate`](../../lean/WalshSigns/Research/Circulant.lean#L199) |
| The peak 33 and zero weighted code sum for three pairwise orthogonal signed columns | [`hadamard_edge_zero`](../../lean/WalshSigns/Research/CirculantLayer.lean) |

Take the input to Lean to be the sign column **divided by** $\sqrt d$. For $0\le e<1$ the combined theorem assumes the two-sided radial bound, odd endpoint signs with square one off the real modes, and a bound $B$ on the lateral inverse sum. Substituting $B=4K\sqrt e/((1+e)\sqrt d)$ and multiplying by $\sqrt d$ gives [phase equation (2)](phase.md#put-two-endpoints-on-each-fourier-circle). At $e=1$ use the separate lemmas with explicit nonvanishing. The written proof supplies discrepancy, chirp rounding, rational postprocessing and the arithmetic bound. Lean does not certify the source theorem, the walks or their runtime.

The three modules built with warnings as errors. The [audit](../../lean/CheckCirculantAxioms.lean) checked 59 declarations loaded from those modules and printed the dependencies of the eight named results. Only `propext`, `Classical.choice` and `Quot.sound` occurred.

* **Accuracy.** The Fourier statements match the normalized finite formulas. The edge theorem absorbs mask and label signs into orthogonal raw columns and uses the same nearest-even clipped INT4 code as the [project replay](../../lean/WalshSigns/ExactReplay/Quantization.lean).
* **Correctness.** The focused build and axiom checks passed. The edge theorem covers the integer dot before multiplication by the dequantization factor. Its proof uses kernel reduction on finite cases. The polar entry enclosure uses separate integer arithmetic.
* **Elegance.** Separating the character identities from the lift avoids duplicating the inversion argument. For the edge theorem the doubled code is linear in the last two signs on the five allowed coefficients. A single orthogonality calculation handles every row count.

## Where the peak results were tested

* **[Phase construction](phase.md) and [balancing](balance.md).** Separate reviews covered the source statement, Gram gap, even-length padding, chord constants, chirp error, exact squared Cayley transform, polar derivative, restricted Gram powers, leakage and boundary walk. Checks included 46 small endpoint choices with rational inversion and 3,072 signed block-query cases. The latter test matters because the energy term needs negative weights. The final phase revision only promoted a bold phrase to a heading after review and that change was rechecked.
* **[Finite Fourier examples](examples.md).** A separate 54-digit DFT enumeration through odd width 23 checked the numerical minima. A width-19 tie gave different representatives of the same value. The revised account leaves their ordering numerical. At 128 the tested polar factor kept every sign and the endpoint heuristic missed 18. The heuristic skips the asymptotic balancing walk.
* **[Selector](selector.md) and [permutation](permutation.md).** The review rederived the rational product inequality and direction approximation, tested unequal splits through size 257, and checked telescoping of the clipped means. The $1/1024$ hypothesis is on the squared entry deviation $|dT_{pj}^2-1|$. For a general circulant, the unconditional estimate uses the row variance.
* **[Joint proof](joint.md).** Two fresh checks separately examined the quadratic majorant and implementability. The diagonal correction makes $\nabla^2 f$ zero on the diagonal. After taking the independent-sign expectation, the two slack coefficients are $-98847$ and $-8$. The sign of the objective matters only at a merge reversal. For the packed calculation, the coefficients on $v_j^2$ and $(Rv)_l^2$ are $-h_j-\alpha g_j^2/2+(18\alpha-\beta)\nu$ and $\Delta^2u_l/2+18\alpha\Delta^4u_l^2$. Row-specific real exponential weights enter after decoding. The grid factors are rounded before multiplying them to form the map. The revised wording and row count were rechecked.
* **[Local gradient replay](joint_check.py).** At width five, 15 potentials and 75 gradient entries agree with direct quartic differences. A separate check used all 32 sign vectors and 11 block vectors per map and row, 1,290 comparisons. The Gram choice is plus and the boundary choice minus. Replacing signed weights by positive ones can preserve these labels. The revised test pins the two exact score gaps as well, and catches that change. This is a synthetic local calculation with no claim of running the full walk.
* **[One frozen transform](uniform.md).** Two new reviewers checked the stopped random walk, retries, clipping, common-offset rounding, the stacked gradient and quadratic operator bounds and the change from the one-step average to a one-sided estimate. Exact checks at width six included 144 gradient entries, 42 stacked identities, and the decoupling identity over all 64 sign vectors and 64 partitions. Another check used 192 directions at width five and all $11^4$ four-coordinate profiles on a tenths grid. The union bound is over the grid and step count, independently of a future bank. The explicit abort tests cover entry control. The simultaneous guarantee still has an undetectable failure probability.
* **[Adverse phases](fixed.md), [unweighted endpoints](endpoints.md) and [the skew extension](skew.md).** Independent checks covered the planted windows, the binomial coverage bound, the prime construction, real-mode and doubling collisions, the sufficient scale and the direction available on each Fourier circle. Numerical consistency checks included a width-1031 example and 1,440 Fourier and 1,108 fractional checks for the extension. These constructions require choosing bad endpoints. They do not refute a procedure that selects good ones.
* **[Lists of masks](obstruction.md).** Review checked the two matchings, constants, concentration, the order-16 padded-shift example and complementary recursion through 512. The list can anticipate the flat input but must precede the table in the main result. The separate pre-bank argument has different quantifiers.

The reference for arithmetic cost is [shared signs, edition 3](../../drafts/shared-signs-from-a-table-or-circuit-v3.tex) at SHA-256 `f4f875ef92cde53ddbb83a55f3c384e49a82c5221ec14fafd92e760e50100829`. Its arithmetic model permits very large integer registers. A count of such operations says little about running time in seconds.

## Where the output results were tested

The two W1A4 banks and the W4A4 projections have separate plans. All use a group of 128, the activation step $9/70$ of absmax and nearest-even rounding. Each comparison charges transform preparation, mask fitting or candidate generation, scoring and a fresh verification. The cost comparison starts with numerical inputs supplied. Each search includes plain and uses matched random prefixes. The repeated seeds vary the search, without creating new independent banks.

* **[Triples](bench.md) and [orthogonal transfer](transfer.md).** The review checked all 44,696 local choices per original transform, 2,115 calibration scores, 225 measured winners and 49 distinct evaluation pairs. An independent timing run preserved the comparison with eight extra draws. Separate checks covered XOR carry counts through $n=11$, rounding margins, rank and the best local signs for the finite replacements. The revised statement explicitly requires independent hidden signs for the asymptotic list comparison. Of 5,500 rows, 4,158 and 5,206 respectively remain severe under best local orientations for the polar and heuristic endpoint replacements.
* **[Polar edges](edge-proof.md).** An independent Fourier enclosure used half-angle roots and integer intervals on a $2^{-104}$ grid. Its discrepancy from the integer certificate was below $7.01/2^{64}$, inside the $388/2^{64}$ allowance. All 160,020 local candidates agreed on the 407 accepted triples. Fourteen pairs admit two coefficients, so first success matters. The calibration forest has size 123 and the 284 test edges have rank 114. A separate reviewer checked the extension to all real normalized sign Hadamards. The minimum gap to a half step for the four patterns is $7/198$. Extending the coefficient range to $k=26$ breaks cancellation.
* **[Edge timing](edges.md).** Independent reconstruction with an SVD polar factor and separate dequantization reproduced 1,125 candidate scores, all 195 winners and 49 distinct evaluated pairs. All 75 Walsh searches tied. The 75 polar searches had unique minima. In a fresh run the fit took median 0.277 ms against 0.643 and 0.607 ms for polar and Walsh with eight additional draws. This supports the supplied-bank comparison. The cost of designing this input class is outside those times. Common generation took 61.85 ms in the recorded run.
* **[Cross-book projections](projection.md).** Independent reconstruction from the pinned BF16 inputs reproduced all 3,321 ordered candidate scores within tolerance, the same 405 winners and 151 distinct evaluated choices. The screen uses eight fixed queries from Alice. It does not replay a complete causal attention call. There is no duplicated selected key across splits within a layer.
* **[All shifts](oracle.md).** The independent replay reproduced 1,161 layer, transform and mask choices and the per-key decisions. There were 46 half steps. The digest includes per-key winners within each transform. The pooled comparison checks the counts and worst layer-zero position separately. The worst key is at Sherlock position 9601.
* **[Products of shifts](products.md).** Independent BF16 decoding, bit rotations, recursively built Walsh, SVD polar and dual, and integer code products produced the same digest. There were 197 half steps in the sign sums. The smallest scaled distance to either gate was about $1.96\cdot10^{-9}$. The 21st largest layer-zero panel minimum was $0.02391159427$. With the closest scalar, even two coordinates on the winning line at position 9601 cost $0.39600645$, over the total allowance $0.38727161$. The panels were selected retrospectively and yield lower bounds on the full samples. The oracle comparisons supply no timing claim.

**Perturbation boundary.** Additional integer and 82-digit checks reproduced the 254-edge subset at activation radius $2^{-10}$. On $(78,123,18)$ adding $e_0/1024$ changes just row 37's code from $-3$ to $-2$ for the indicated agreeing signs. The weighted dot rises from 28 to 29 and the relative squared error reaches $0.01021594$. The [added regression](edge_proof.py) uses the new reference $1025/1024$. The measured timing and fit concern the original unperturbed inputs.

## Supplied-table checks

[The cyclic recovery](recover.md) and the [one-sided permutation theorem](permuted-core.md) were reviewed separately. Both preserve the mask guarantee by charging every heavy column for each input. Entrywise powers of the resulting sign circuits are either the same circuits or the all-ones map, so the common-direction cost still applies. These are promises about accessible structure, with all preparation charged. No test for an arbitrary table is claimed.

* [Cyclic differences](recover.py). Independent checks verified the majority estimates, the parity twist, odd closure and the $3E$ word bound. An exact scalar reconstruction matched the bitset calculations. At core size 4,998 the selected word has 626 errors, exceeding $E=416$. At 8,192 the first word has 4,095 errors and the chosen one has one. At 16,383 the bordered Hadamard case uses 176,575,975 logical probes for recovery, leaving at most four wrong positions per proxy row. The test checks the branch at the scan cutoff, all 1,020 clean words at lengths 2–9 and the three larger cases. It counts logical reads. Python's whole-row rotations also incur quadratic bit work. It does not run the mask walk. The heavy-column rule still reaches every column in the displayed Hadamard example.
* [Column signatures](panels.py). The split formula agreed with direct counts. Independent checks included all 40,320 permutations at order eight, eight noisy order-128 instances and a switched order-2,048 example. Four wrong signatures can displace four additional partners. The order-32 example keeps the two competing ordered triples fixed. Independent enumeration gave 16 ambiguous additional rows with separate fourth-row histograms, and four with joint histograms. This is a local obstruction to interpreting three rows, with no lower bound for general adaptive probes.

The [extended panel check](permuted-core.md#eight-rows-determine-the-observed-labels-at-order-32) compares all pairs of triples standardized by translations and nonzero square multipliers on the 31-by-31 core. Independent breadth-first enumeration standardized all 26,970 ordered triples and compared full column signatures. Of 581 equal-histogram pairs, 357, 138 and 86 allow two, three and four more matched rows respectively. The maximum is exactly four. The resulting eight-row identifiability statement concerns these observed row labels. The extension search is a finite computation and has no claimed near-linear bound.
