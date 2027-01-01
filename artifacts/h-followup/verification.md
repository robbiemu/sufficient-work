# Verification of the Hadamard follow-up

Base revision `f01269e9b1b8ebae9712ad309817db0974443ef3`. The result records pin the added files. Tests ran on 28 December 2026. No training, inference, timing reruns or service changes were needed.

## Source pins

| Source | SHA-256 |
| --- | --- |
| [Eriksson's Golay paper, v1 PDF](https://airr.science/papers/ARR-2026-75WS8EBMVT80ZAJD/ARR-2026-75WS8EBMVT80ZAJD-v1.pdf) | `ade213e1b2263533156af9dd24c20d3212fa49043108b3668ec054a3131896e5` |
| [Colvin's Lean source, commit 45662a78](https://github.com/John-Colvin/By-The-Numbers/blob/45662a785a84dc382df5416b4065f58910cde12f/Results/42-HadamardCores.lean) | `21205eacb85a6346bc7a8042b813b9067f57a8bf8ede955d24cd4b648f4b52ad` |
| [Local Lean comparison](../../lean/WalshSigns/Research/CoreDistance.lean) | `7586ccbabd787bb219ede9836461166165ce83add5e948fc49af117f7bf2912f` |
| [Original Qwen4 manifest](../h1-qwen4/checksums.sha256) | `974c2499c6edfc798ed9c51df6ed5221ff24fb23f422fa338cad4d58076be1b2` |

The Golay paper was inspected for the transfer argument. We did not verify its ultraflatness theorem or its Lean archive. The [partial counting](count.md) corollaries explicitly assume their cited analytic estimates.

## Lean

Lean 4.36.0, Mathlib `fc4f59e577feb1a4956671bc04ac18aaaf8cd842`. Started with a clean local project build directory and cached dependencies. All nine dependency revisions matched [the manifest](../../lean/lake-manifest.json). Lake reported URL spelling differences for cached Git remotes. No manifest or toolchain changes were needed.

From `lean/`, with the external file saved at the path in `COLVIN`, reproduce with

```sh
shasum -a 256 "$COLVIN"
lake --wfail build Mathlib.Analysis.Matrix.PosDef Mathlib.Algebra.Order.Star.Real
lake env lean -j1 -DwarningAsError=true "$COLVIN"
lake --wfail build WalshSigns.Research.CoreDistance
```

The imported project modules must be available for the external file. On a new machine fetch the pinned Mathlib cache first using `lake exe cache get`. The external source and project theorem contain their own `#print axioms` commands. A separate import also checked the local signature and axioms.

All checks passed. Only `propext`, `Classical.choice` and `Quot.sound` appeared for `SignMatrices.result`, `SignMatrices.powers`, `SignMatrices.border_bound`, `SignDistance.result`, `HadamardExcess.result` and `WalshSigns.CoreDistance.localized_distance`.

The local theorem proves [inequality (1)](cores.md#a-localized-comparison), with `H` in the role of the candidate $M$, `rowEdits` counting unequal entries and `edits` summing over the indicated rows. It needs $K^\top K=dI$ and agreement off the three marked rows. It does not need sign entries on the marked rows of $K$. The identification of the specific construction with its hypotheses, the six equality cases, the strengthened $d/6$ theorem, the covering argument and the switch bounds are written proofs. There is no claim of an end-to-end Lean proof linking the two source files.

## Replays

Run from the repository root with Python 3.15.2 and its standard library.

```sh
python3 -B artifacts/h-followup/golay_check.py
python3 -B artifacts/h-followup/switch_check.py
python3 -B artifacts/h-followup/core_check.py
python3 -B artifacts/h-followup/count_check.py
python3 -B artifacts/h-followup/prefix_check.py
python3 -B artifacts/h-followup/parent_oracle.py
python3 -B artifacts/kh-sprint-2026-12-19/h1/cube_check.py
python3 -B artifacts/kh-sprint-2026-12-19/h1/cube_switch.py
python3 -B artifacts/kh-sprint-2026-12-19/h1/check_majority.py
python3 -B artifacts/h1-qwen4/verify.py
python3 -B artifacts/h1-qwen4/full_product_check.py
python3 -B artifacts/h1-qwen4/full_product_check.py --shift
```

All commands exited successfully. The archived two-table prediction passes and the all-table comparison fails as expected. [Output results](output.md) describe the distinct hindsight comparison.

## Independent checks and limits

The available model list included GPT-6.3 Astra. All subagent requests explicitly selected that model. The accepted settings were Medium for orientation and triage, High for implementation and experiments, and Max for difficult proofs and separate reviews. The agent list reports status without an independent runtime model identifier. The reviews came from fresh contexts in the same model family.

Fresh review contexts received the statements, file hashes, inputs and commands. The preliminary files moved from `artifacts/h-airr/` to this folder. After review we clarified the assumptions, references and limits and reran the checks. The script contents and theorem statements are unchanged.

* **Golay.** An independent Walsh butterfly replay gave the same histograms at 16 and 32. The proof audit checked the parity rounding, Stirling error, distinct columns, uncovered fraction and disjoint menu embeddings. The menu fixes both pairings and ratios before seeing the inputs.
* **Switches.** The audit checked fixed $g$, the need for a one-sided correlation bound, and the nonzero witness labels. It tested 1,334 anchored permutation tuples for $(g,N)=(2,1),(2,2),(2,4),(4,4)$, including basis recovery and circuit values.
* **Cores.** Separate reviews checked the universal estimate and the designated example. The first checked the Schur signs, the small determinant, both degree bounds and the endpoint $q=8$. The second reconstructed the matrix independently, checked the order-65 determinant modulo $2^{257}-1$ with a size bound, and classified the marked rows at $q=8,16$. The Lean comparison passed accuracy, correctness and readability checks. The proof follows the dot-product estimate, orthogonal expansion and sum over marked rows in order.
* **Other partial tables.** The count audit checked the mod-three obstruction, the grouped injection and the stated ranges. It flagged that the conditional estimates give a lower bound on the failure fraction that may vanish. The panel audit checked 5,056 small kernel, target and multiplier cases at bit widths two through four. Neither provides a lower bound on unrestricted HS.
* **Layer error.** A fresh replay enumerated ordered winner pairs at all eleven cuts and used dynamic programming over all budgets. All 72 ratios, thresholds and severe counts agreed. The reviewer checked the archived winners, charges and disjoint window identifiers. The oracle is a held-out comparison, with no timed adaptive selector.
