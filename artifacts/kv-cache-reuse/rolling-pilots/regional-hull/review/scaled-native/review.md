# Independent review of the changed-grid native reader

All six PG-19 receipts reproduced byte for byte, including the 24 emitted FP32 head outputs, query purchases and audit decisions. An independent dense observer bounded every original-weight output error by 0.738095% of its head's original attention-weighted value RMS. It also verified every omitted row's proposal cap, every sampled address and the complete audit at each checkpoint. The changed reader spent more than the matched split reader on K and on V in all six calls. [Independent observer](audit_scaled.py) · [Directed replay](independent.json)

| PG-19 and offset | Largest dense directed error | Largest directed retained plus omitted distance | Largest issued upper bound | Joint bytes / split |
| --- | ---: | ---: | ---: | ---: |
| 16K, 0 | 0.738095% | 2.770051% | 3.420580% | 2.261× |
| 16K, 383 | 0.228077% | 0.675371% | 2.015511% | 2.568× |
| 32K, 0 | 0.177548% | 0.595001% | 3.074414% | 2.060× |
| 32K, 383 | 0.416637% | 1.129016% | 3.893879% | 1.865× |
| 64K, 0 | 0.724093% | 3.099192% | 3.992251% | 1.674× |
| 64K, 383 | 0.366256% | 1.085430% | 4.649902% | 1.361× |

Percentages are rounded up. Each byte ratio includes the common 128-byte norm record in both arms. The first two error columns use an uncharged, post-decision scan. The 4,096 predetermined core value rows alone cost 1,048,576 bytes per call. Split spent 86,016–201,728 bytes on all values. The changed reader also opened 68.7%–100% of the fine codes, in addition to purchasing all coarse frontier records. Its cap-refinement count and its number of frontiers without a fine-code read measure different things. These timings and p95 workload quantities remain unmeasured.

## Output, mark and address checks

The published phase-specific rank uses external RULER query directions and the sealed target native keys. The query purchases the selected ascending IDs, their exact K and V rows, the exact suffix, the pivot proof and the range header. On all six standard seeded tapes, the shared high-threshold mark sets were empty. The observer independently rebuilt each emitted word from the core and suffix and checked all four canonical exact-dot pivots per call. An intentionally selected 16K cold seed, 121, produced two head-0 hits, including an outside-core hit at 2,720. The pre-audit rule switched that head to the retained word. Its receipt also reproduced byte for byte. This establishes both behaviors on actual capture data. The hyperparameter and guard screens used these same six PG-19 offsets during development.

With an exact global pivot, every normalized weight \(w_{ih}\le1\). Geometric gaps give an independent Bernoulli address field at rate \(1/\tau\) under iid bits. Following a gap, use one conditional \(U'_i\) shared by all heads and include the row in head \(h\) exactly when \(U'_i\le w_{ih}\). The resulting thresholds are those of row uniforms \(U_i\le w_{ih}/\tau\). The observer checked that each consumed prefix cell lay between the two **exact rational** geometric survival cutpoints, including terminal censoring. It compared all 2,077 actual conditional mark prefix cells against independent directed original weights.

Let \(A\) be core plus suffix, \(D=\sum w_i\), \(E=\sum w_i\|v_i\|^2\), and \(d\) the purchased lower bound on \(\sqrt{DE}\). For the actual FP32 word \(y\), outward signed sums enclose the retained residual \(r=\|\sum_{i\in A}w_i(v_i-y)\|/d\). For each \(i\notin A\), the regional score, global value norm and actual output norm give a nonnegative cap \(b_i\ge w_i\|v_i-y\|/d\). Outward ceiling on the integer lattice preserves the inequality. Buying the original sampled K and V yields an upper observation \(X_i\in[0,1]\) for the ratio of that row's term to \(b_i\). Clipping at one preserves this upper bound. Under probabilities \(b_i/B\), where \(B=\sum b_i\), the total normalized error is bounded by \(r+B\mathbb E[X]\). Zero-cap rows have zero contribution.

The observer recomputed all 202,880 omitted row caps against directed original weights and distances in all four heads. The largest observed upper-row-term to purchased-cap ratio was 0.107264. It formed a flat integer CDF from the regional representation, checked both endpoints of every positive row cell, and reconstructed all 11,264 address draws from raw integer rejection sampling. Duplicates remain repeated observations when original rows are cached. The union of actual purchased value rows and the independently tracked key requests gave the published operand counts. The output check used signed blocks over the full dense cache and independent positive lower sums for \(D,E\).

For example, a six-row region with core holes at 1, 2 and 5 and uniform integer cap four contains exactly twelve mass units. Units 0–3 select row 0, 4–7 select row 3, and 8–11 select row 4. This is the same law sampled by the ranked-hole lookup without buying a six-row prefix.

## Conditional coverage at adaptive checkpoints

Condition on the query, cache, first-stage marks, emitted word and final row caps. With fresh independent audit bits and sampling with replacement, let \(\mu=\mathbb E[X]\). The nonnegative process \(\prod_{j\le t}(1+p-X_j)\) is a supermartingale under \(\mu\ge p\). Its probability of ever crossing 80 is at most \(1/80\). Retaining 70 leading product bits rounds down. A reported grid point below \(\mu\) would imply a true crossing at \(\mu\), because every factor is increasing in \(p\). This gives simultaneous coverage over the inversion grid and checkpoints \(T/4,T,4T\). A union bound gives a total false-issue probability at most \(4/80\) per four-head call, even with common sampled addresses. A multi-call guarantee requires an allocation across calls. The two additively related deterministic seeds supply finite replay tapes. The probabilistic theorem assumes independent audit bits conditional on the selected word.

At each of the nine observed checkpoints, the observer checked all four reported grid points against the exact, untruncated integer product at that point and the immediately preceding one. All 72 comparisons agreed. The dense post-decision inequalities establish the frozen native words directly, independent of any assumed pseudorandom-generator law.

## Growing family and boundaries

The periodic-key fixture and its two dense fallbacks reproduced. An ordinary BF16 key with a \(2^{-24}\) coordinate lies in the stated coordinate box and fails the writer's \(2^{-23}\) integer lattice. A subtler failure occurs for the periodic fixture itself when extending its original fixed packing beyond the implemented size range. The first \(2^{21}\) rows in coordinate zero have sum \(9/8\), including the modified sink. The FP16 center \(9\cdot2^{-24}\) is exact and off the coarse-center lattice. The first width capable of exposing this witness is enabled at \(m=2^{40}\). These facts limit what can be inferred from the finite periodic replays. [Representation checks](check_centers.py) · [Boundary observations](centers.json)

The corrected zero-mean fixture uses \(+2,-1,-1\) in the first eight coordinates of rows 0, 1 and 2, with all remaining keys zero. Each aligned coarse region has exact center zero. The sink's unscaled head dot is \(2.25\), against \(0\) or \(-1.125\) elsewhere. It enters every phase core, and the exact pivot search opens only its branch. Take \(v_i=e_{16}\) except at powers of two, where \(v_i=-e_{16}\). The weighted RMS is one. The global lower root is at least \(0.49m\), the total cap is below 4.1 eventually and the sparse path requires no audit-driven fine refinements. The snapshot core has \(\Theta(\sqrt m)\) rows and contains \(O(\log m)\) sign exceptions. Its word tends to \(e_{16}\). The pre-audit switch limits the word's distance from \(e_{16}\) to \(0.0025+o(1)\) on every mark outcome, and the retained residual divided by the purchased lower root is \(O(m^{-1/2})\).

Every ordinary audit draw has \(X<0.003\) eventually. Shared proposals have mass \(\Theta(1/m)\) per row, so the exceptional-draw probability is \(O(\log m/m)\). Testing \(p=1/128\), a checkpoint with at most 0.05% exceptions has lower average log growth \(0.9995\log(1+1/128-0.003)+0.0005\log(1/128)+\log(1-2^{-69})>0.00237\). The first checkpoint contains \(\Theta(\sqrt m)\) draws. The probability that its exceptional count prevents this argument is \(e^{-c\sqrt m}\) eventually. Its linear dense fallback then contributes \(o(1)\) expected transfers. The remaining purchases are \(O(\sqrt m)\) expected fixed-width row or record transfers. The unbounded model needs growing addresses and counters plus accumulation precision sufficient for the displayed strict bounds. A literal fixed-width Python execution is finite. This theorem covers the declared four-head geometry and sparse exceptional values. The native development panel supplies finite evidence. It does not establish a decoder-workload growth law, fixed-grid recovery, unconditional ordinary missed-mass control, or deployment p95.

The zero-mean fixture reproduced at 8,192, 16,384 and 65,536 sealed rows. Each query opened one 128-row fine page for the pivot. With the same keys and balanced opposing signs, the absolute-distance guard exhausted its audit and paid a full dense reread in addition to sunk traffic. The all-zero value fixture paid dense completion and certified an exactly zero word. All checks use the original dense target.

## Rank maintenance

The snapshot ranker rescans the sealed keys, at cost \(256m\) bytes at every seal if unfused. Rebuilding through a stream at fixed 128-row spacing makes that input traffic quadratic. The separate append-only rank-run reader matched the six native core sets and original FP32 outputs exactly. It bought an additional 118,144–146,048 rank-run bytes plus 16,384 bytes to stage each list. Each appended row participates in at most one merge per dyadic level, for \(O(m\log m)\) total merge traffic and immutable retained run history.

The ranking policies can diverge on other inputs. Take 8,192 rows with the first half zero, the second half \(e_0\), and all phase/head templates \(2^{-60}e_0\). The snapshot's normalized exponentials round to a common score and its stable sort returns IDs 0–4,095. The run streams sort the distinct raw scores and return 4,096–8,191. Either policy seals its own candidate set before the residual audit. [Rank boundary](check_rank_tie.py) · [Observed disjoint cores](rank-tie.json)

## Reproduction

Run from the repository root, with Python 3.12.10, NumPy 2.5.5, assertions enabled and the three BLAS/OpenMP thread counts set to one. Set PILOT to the changed-grid source packet, REVIEW to this review directory, RAW to the original SmolLM3 capture root, CFG to the matching model config, OUT to an existing scratch directory, and HULL and GROWTH to the hull and growth subdirectories of the regional-hull packet. The exact new reader SHA-256 is `2fb698cc23bc6e6c69589277e145ff7fca68ffa8b8a134c21b721c26ca32fd6d`. Run

~~~sh
rtk proxy "$PY" -B "$REVIEW/audit_scaled.py" "$PILOT" "$REPO" "$RAW" "$CFG" "$HULL" "$GROWTH" "$OUT"
rtk proxy "$PY" -B "$REVIEW/check_centers.py" "$REPO" "$CFG" "$HULL" "$GROWTH" "$OUT/centers.json"
rtk proxy "$PY" -B "$REVIEW/check_rank_tie.py" "$PILOT" "$OUT/rank-tie.json"
~~~

The expected observer receipt SHA-256 is `e8a77a812b886cc6e8d897a33803a830bcccf3adf432940cb45e4226ae1fd78e`. The same run emits the byte-identical standard receipt `36120b1e318e17fb294d91064de1f810d73aeadc6e6faaf46dde866e186d8a53`. The periodic, zero-mean, deliberately nonempty and rank-run fixture receipts are identified in the accompanying pins. [Input and result hashes](pins.json)
