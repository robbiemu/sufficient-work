# Directed FP32 issuance on the two paid PG-19 endpoints

The frozen queries are SmolLM3-3B, PG-19, context 65,536, layer 17, group 0, offsets 0 and 383. The directed numerical test first accepts at levels 39/39/31/38 and 32/36/32/43. The table reports upper bounds on the error divided by the full attention-weighted RMS on the confidence event. The probability interpretation assumes independent ideal marks.

| Offset | Heads 0, 1, 2, 3, upper percentage at issuance | Distinct K bytes | Selected plus window BF16 V bytes | Norm bytes |
| --- | --- | ---: | ---: | ---: |
| 0 | 4.691682, 4.877094, 4.622255, 4.847415 | 3,993,088 | 148,224 | 128 |
| 383 | 4.576399, 4.383901, 4.875595, 4.601136 | 3,837,440 | 97,536 | 128 |

Percentages in the table round upward. On the immediately preceding levels, the maxima over the two denominator endpoints were 5.352%, 5.538%, 5.478%, 5.584% and 5.334%, 5.125%, 5.615%, 5.222%, respectively, to the nearest 0.001 percentage point. The receipt records every earlier test.

## Operands and probability contract

Fix the stored finite BF16 query, keys and original values. For a head set \(w_i=\exp((q\cdot k_i-\max_j q\cdot k_j)/\sqrt d)\). Set \(D=\sum w_i,\ N=\sum w_iv_i,\ Q=\sum w_i\|v_i\|^2\) over the entire pool and exact suffix. Set \(y=N/D,\ M=\sqrt{Q/D}\). The score shift multiplies all original weights by the same positive constant.

For each level \(j=0,\dots,160\) use the real \(\theta=2^{-j/4}\). Give each pool row an independent uniform mark. A light row enters if \(U_i\le w_i/\theta\). Use coefficient \(a_i=\theta\) for a light hit, \(w_i\) for every heavy or suffix row, and zero otherwise. Define \(A=\sum a_i,\ N_a=\sum a_iv_i\). The fixed mathematical center \(c=N_H/D_H\) is the exact weighted mean on the suffix and all heavy rows. The paid implementation encloses this center.

The budget anchor is the first level with \(D_H\ge 20\theta\). A directed comparison proves which side holds at every visit until the anchor, giving 15/14/9/13 and 10/11/11/16. The schedule spends \(\eta_j=\tfrac1{20}(1/1610+(9/320)\mathbf1_{\{j_0\le j<j_0+32\}})\). The base terms sum to 0.005 and the bonus terms to at most 0.045. The anchor and schedule are fixed functions of the original input.

Use the proof in `artifacts/kv-bridge/proof.md` for two count tails, the lower energy tail, the upper centered-variance tail and the vector Bennett tail. Their respective budgets are \(\eta_j/12,\eta_j/12,\eta_j/6,\eta_j/6,\eta_j/2\). For each sampled light row first seen at \(e\), use the lower endpoint of \(\theta_eU_i\) as \(l_i\). The calculation supplies \(d_-\le D\le d_+,\ q_-\le Q\), and

    ‖Σ (a_i − w_i)(v_i − c)‖ ≤ b

on the intersection of the confidence events. These are full ordinary mass and energy. The output words \(x\) and the stopping level may depend on the samples. Each head has probability at most 0.05 of issuing words for which \(\|x-y\|>M/20\) under the ideal mark model. Failed arithmetic checks or exhaustion give no issuance. The probability is unconditional over the marks with the input fixed. Four shared-mark heads at this allocation give a 0.20 upper bound on any invalid issuance by union.

## From the event to the output words

The emitted words are the FP32 rounding of the paid binary64 ratio estimator, using its original reduction and nominal grid. The directed checker treats those 128 words as exact values. It computes an outward \(R_x\) by summing component intervals for \(a_i(v_i-x)\), taking each component's largest possible absolute value and enclosing the Euclidean norm. This includes score/weight intervals, signed reduction, a difference between nominal and algebraic thresholds and FP32 output rounding. At the eight successful levels \(R_x\) ranges from \(1.96188\cdot10^{-8}\) to \(2.16701\cdot10^{-7}\) in unnormalized numerator units.

The exact identity is

    N − D x = (N_a − A x) − Σ(a_i − w_i)(v_i − c) + (A − D)(x − c).

For both \(d=d_-,d_+\), accept only if the computed upper endpoint for \(R_x+b+\max(|A_--d|,|A_+-d|)\|x-c\|\) has square at most \(d q_-/400\). The comparison uses exact rationals for the scalar squared endpoints. The right-hand square root minus the left-hand expression is concave in \(d\), so these two checks suffice throughout the interval. This applies the sampled-candidate identity in the reviewed composition note to paid original values and the actual FP32 vector.

For example, take a unit-weight suffix with value 1, one light row of weight 1/4 and value −1, and threshold 1/2. When the light row enters, \(A=3/2,\ N_a=1/2\). Rounding the sampled mean 1/3 to FP32 gives \(11184811/33554432\). Its numerator residual has magnitude \(2^{-26}\), even with exactly represented original inputs. The confidence test pays this amount in addition to its sampling and denominator terms.

## Finite confidence calculations

The directed grid endpoints satisfy \(\theta_{\rm lo}^4\le 2^{-j}\le\theta_{\rm hi}^4\) by exact rational comparison. The published BF16 interval helpers enclose the weights, original row energies, center coordinates, sums, distances and norms. The upper norm radius \(R\) used to normalize the variance is one definite positive binary64 number determined by the original heavy and window rows and the append-maintained \(V\). The same \(R\) appears in the coefficient normalization and the increment/variance bounds. The first-entry lower weights and upper squared distances give an observable upper argument for the centered-variance inversion. The energy calculation uses a lower observed original energy. Monotonicity of the two Poisson endpoints in the observation permits these substitutions.

For a Poisson observation \(s>0\), the float solver proposes an exterior endpoint \(\mu\). The gate enforces the correct side of \(s\) and proves \(s\log(s/\mu)+\mu-s\ge L_{\rm up}\) using exact rational arithmetic around a directed logarithm. It moves the endpoint further outward if verification fails. At \(s=0\) the lower endpoint is zero and the upper endpoint is \(L_{\rm up}\). Every required logarithm uses directed Decimal input division and a predecessor/successor around the correctly rounded Decimal logarithm. Conversion of an upper logarithmic budget back to a binary64 word rounds up.

Let \(S\) be the upper variance bound and \(B\) the upper increment bound. For a proposed \(b\) the gate proves

    (S/B²) ((1+Bb/S) log(1+Bb/S) − Bb/S) ≥ log(4/η_j)

using a downward logarithm on the left, an upward logarithm on the right and exact rational products. Increasing \(S\) or \(B\) decreases the exponent because it equals \(b^2\int_0^1(1-t)/(S+Bbt)\,dt\). Upper confidence bounds on both parameters therefore suffice. The proof intersects the deterministic vector event at its true variance with the scalar confidence events to justify using the same sample.

## Read path and tape audit

The query reads the full three-bit K prefix, selected fourth-bit lines, addressed lossless rank lines and the exact suffix. The pivot check excludes each unopened row using its paid upper score and compares purchased candidates via exact BF16 integer dots. A scheduled node's cap bounds all descendant weights and its minimum mark lower-bounds all descendant marks. The upward cap/mark quotient is compared against lower threshold endpoints. The scorer bounds exact integer dot differences to the winning pivot, then verifies the earliest possible and latest certain entries and heavy cuts agree at every executed level. V reads consist of the union of actual hits and the suffix. The writer builds the norm cap as the cache grows. Any failed domain, classification or arithmetic assertion interrupts the prototype without issuing a result. The reproducing command requires assertions enabled.

Full keys and values plus a separately completed floating BLAKE2b tape enter the audit after fixing the result. Directed dense score intervals confirm every hit and heavy set at all 151 and 147 head-level checks. The minimum mark agrees with the complete tape for all 32,561 and 26,381 materialized nodes. The original nominal reference and the new reader agree on transcripts and exact rank/fine line IDs. A separate execution of the original paid estimator compares all 1,024 actual FP32 words bit for bit. The empirical FP32 dense errors were at most 0.928% and 0.694% on these two tapes. The query accepts a minimum-mark oracle on a dyadic partition. Its roots cover the entire pool, and its children are the two actual halves of the parent. Each supplied binary64 word represents the closed interval from its predecessor to its successor, intersected with [0,1]. The node scheduler divides its weight cap by the lower mark, the entry test divides its weight endpoints by the opposite mark endpoints, and the first-entry lower weight uses the lower mark. A zero mark word aborts without issuing. Correct rounding of every true ideal minimum suffices for the oracle contract, and accepted membership tests apply to every compatible real mark. The discrete adapter uses the supplied BLAKE2b floating field; its exposed words contain its own actual minima. Distributional coverage for that generator remains open. The probability proof assumes independent ideal uniform row marks and a minimum-mark oracle meeting the interval contract.

The traffic table counts cold distinct operand reads against a warm serialized index. The receipt reports selected resident score, certificate and event arrays. Python temporaries, scratch transfers, preprocessing, value/index construction and device latency are outside these read totals. The receipt includes actual word hex, directed scalar bounds, all failed and successful levels and physical read charges. [Paid receipt](receipt.json) · [Independent MPFR audit](review/review.md)

The exact endpoint test can also work without first inverting the Bennett formula. Round each endpoint's remaining allowance for the Bennett radius down, take their minimum, and accept if the directed exponent at that allowance reaches the event's required exponent. The monotone exponent then ensures both original endpoint inequalities. This reused the other frozen scalar fields, matched all 298 accept or reject decisions, and reduced median time for this isolated Python component from 35.11 ms to 24.07 ms. [Component code](check_budget.py) · [19 paired checks](check-budget.json)

## Reproduction

Use the authenticated input archive `539513c095e67b09f93d491e54ae78cad258966fd43eecc6d3a289ef64753495` from PR #16 at `2e303809e9fbe9b1aa55c6bdba654558aacabc8d`. Run from the repository root. Set `PROG` to the sibling `progressive-prefix` packet, `ISSUER` to this directory, `ARCHIVE` to the authenticated layer-17 NPZ, `OUT` to a writable scratch directory and `PYTHON` to assertion-enabled Python 3.12.10 with NumPy 2.5.5.

```sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
rtk proxy "$PYTHON" -B "$ISSUER/replay.py" "$PROG/progressive_rows.py" "$PROG/row_reader.py" "$ARCHIVE" "$PROG/progressive-rows.json" "$OUT/replay-again.json"
rtk proxy cmp "$OUT/replay-again.json" "$ISSUER/receipt.json"
rtk proxy "$PYTHON" -B "$ISSUER/compare_words.py" "$PROG/progressive_rows.py" "$PROG/row_reader.py" "$ARCHIVE" "$ISSUER/receipt.json" "$OUT/words-again.json"
rtk proxy cmp "$OUT/words-again.json" "$ISSUER/words.json"
rtk proxy env PYTHONPATH="$PROG:$PWD/artifacts/kv-cache-reuse/rolling-generalization" "$PYTHON" -B "$ISSUER/check_budget.py" "$ISSUER/gate.py" "$ISSUER/receipt.json" "$OUT/check-budget.json"
```
