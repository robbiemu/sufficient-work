# Causal tilt pilot for the two 64K interior seals

The strict-pre-seal native anchor lowers the directed global envelope for the offset 127 head-zero witness. The positive certificate still exceeds the earned allowance at the fixed draw budget for both calibrations. The low-range dense oracle locates the gap in the global envelope.

| Calibration | Directed C with existing anchor | Directed C with causal anchor | Exact-weight cap at 2,048 draws | Earned allowance | Minimum draws with zero observations |
| --- | ---: | ---: | ---: | ---: | ---: |
| Mixed | 2,768.999456 | 1,874.099795 | 5.679747 | 0.416532 | 26,955 |
| RULER | 6,753.839986 | 2,608.926868 | 7.819724 | 0.416589 | 37,520 |

## Inputs and chronology

The existing mixed and RULER-only aligned banks fix the 7,768 exact cold ranks and the 57,256-row cold complement. At offset 127, the causal publisher may read the 64 native head-zero query words at absolute positions 65088–65151 after they have occurred and before publishing the append bank at seal 65152. The live query is at 65215. The publisher rephases each observed BF16 query to the public slot 65215 with the existing rotation convention, averages, divides by √128 and freezes the resulting binary32 anchor. The original per-calibration basis and center remain fixed. At offset 255 the corresponding forecast slot is 65343, the seal is 65280 and the last 64 available native query rows end at 65279. The captured native queries begin after cold publication at 65024.

The directed witness fixes the unit and half-scale causal controls at publication. The previously published external anchor supplies a third control. Each control uses 2,048 with-replacement CDF rank draws and its own fixed reproducible seed. The recipe adopts the existing lattice, directed dyadic numerator and `root_C` implementation. The served quantity estimates shifted mass from exact BF16 sampled-key observations with the existing failure allocation 1/400. The range-oracle observer enumerates the remaining original words and computes directed maxima as a separate diagnostic.

An issuer choosing one proposal by its smallest directed C from prepublished deterministic headers can retain the original allocation for a fixed exogenous query. This choice is conditional on fixed keys and independent of each proposal's sampled observations and the Li marks. Choosing the smallest observed endpoint from several independently bought samples needs a failure allocation across the tested proposals. A fixed mixture with component weights \(w_j\) and certified constants \(C_j\) has the bound \((\sum_j w_j/C_j)^{-1}\) by summing the individual lower bounds on the component densities.

## Prices and oracle controls

The exact-weight estimator reads one original 256 B BF16 key per unique sampled address. The wire projection adds three 128 B-aligned streams for 16-bit IDs, 32-bit multiplicities and 64-bit numerators. The 8-bit coordinate projection uses 128 coordinate bytes per sampled address, aligned ID/count streams and 512 B for the grids. It excludes the exact weights and relies on the existing coordinate-cell observation bound. The harness computes the exact-weight endpoint and projects these wire prices without serializing the wire or executing a full-group Li call.

The zero-observation floor is \(C(1-400^{-1/N})\). At the first horizon that could meet the earned allowance, the seeded causal prefixes contain 9,896 mixed or 11,697 RULER distinct addresses. Their exact-weight sample payloads cost 2,672,128 B and 3,158,400 B. The coordinate payload projections are 1,326,720 B and 1,568,000 B. The raw retained keys, rank/append metadata, unchanged two Fourier heads and causal head-zero header together cost 2,522,112 B. The matched split key and value traffic is 3,808,384 B, leaving 1,286,272 B for all remaining work. Even the cheaper coordinate projections exceed that remainder by 40,448 B and 281,728 B before head three and value reads. This comparison holds at the specified reference allowance and the tested sampling stream prefixes.

Append publication adds a pass of 14,657,536 B over the historical complement keys and 16,384 B of native past-query operands for the head-zero witness. A shared permanent transform and candidate descriptors have separate 128 B rounding. The one-proposal query header used above prices those at 66,816 B. A selectable bank also pays each additional proposal descriptor read and publishes its own sample payload. These are wire projections for the new arm, excluding the independent historical backing already published by the baseline.

Halving the transform scale at the same fixed causal anchor gives the exact-enumeration ranges 6.756011 and 6.081681. Granting these ranges yields exact-weight caps 0.345360 and 0.242894 with the original 2,048 draws. The paid global ranges at this scale are approximately \(1.136\times10^8\) and \(9.095\times10^8\). The exact oracle needs the full complement read and supplies no serving certificate.

## Wider numerical screen

`screen.py` grants all candidate headers free. It compares raw and slot-aligned past native queries and means with independent RULER anchors under seven scales of the existing matrix. The best nominal mixed head-zero C at 127 is 1,835.44 with the causal 64-query mean. The same nominal control gives 2,551.14 for RULER. These broader selections use floating diagnostics rather than directed issuance.

`support.py` grants orthogonal rotations, up to 1,024 partition boxes, axis intervals and bounds on the residual radius. It evaluates the minimum of a box-distance lower bound plus the residual-ball distance lower bound over all boxes. The fitted basis choices use cold keys, pre-seal native directions and independent calibration directions. The reported minimum is exploratory across tested choices and budgets. Even granting the best support result free, the nominal range for mixed 127 head zero stays at 1,794.00 and for RULER at 2,158.94. The mixed head-three result stays at 178.52. The evaluated 1,024-bucket, 128-axis box format uses at least 512 KiB with two binary16 endpoints per axis and no residual fields. A paid directed support reader was outside this screen.

## Reproduction

Use the interpreter and aligned banks from the [positive reader](../positive/METHOD.md#reproduction). Set PACK to the archive containing the sibling positive packet. Copy the three pilot scripts to an empty writable PILOT directory, since they write their receipts next to the scripts. `inputs.py` from the frozen positive run verifies the pinned archives, checkpoint and mask operands, and the witness checks its old global range against the aligned paid receipt.

```sh
export PYTHONPATH="$PACK/positive"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PY" -B -u "$PILOT/witness.py"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PY" -B -u "$PILOT/screen.py"
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PY" -B -u "$PILOT/support.py" --cal all
rtk proxy env VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 "$PY" -B -u "$PILOT/support.py" --cal ruler
```

The producer manifest before the import-path relocation has SHA-256 23a62c36fcd33007e9ebc00a0238b9af537243ad659a397f1b30d4f26b398e3f. [Frozen witness](witness.json) · [Numerical screen](screen.json) · [Support screen](support-all.json)
