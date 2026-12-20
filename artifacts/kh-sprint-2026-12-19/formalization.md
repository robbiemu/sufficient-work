# From the H1 scan to a checked shared mask

[Third edition](../../drafts/shared-signs-from-a-table-or-circuit-v3.pdf) · [New blind review](../../records/c7f03a22-5ca7-434b-a25c-574c456eafae.md) · [Source digests](formalization/edition-3.sha256)

[Second edition](../../drafts/shared-signs-from-a-table-or-circuit-v2.pdf) · [Proof guide](../../lean/WalshSigns/Scan/README.md) · [Result](../../records/1bf3c7a8-fc85-4273-9b8c-4fd926918005.md) · [Blind review](../../records/f5ac818b-1940-4906-adf8-17d76708489a.md) · [Build and replay output](formalization/verification.txt)

**The full-scan milestone is proved.** For every supplied normalized Hadamard and $m\ge d$, the scan achieves the requested deterministic $\widetilde O(md)$ selection time, including preprocessing. The peak statement extends to any sign table scaled by $1/\sqrt d$. When $m$ is small the general bound is $\widetilde O(d^2+md)$. At $m=1$ the algorithm reads all $d^2$ entries. [H1](../../records/6dac2fa9-bbf1-4653-a1f9-b65ad102e9da.md) and [H](../../investigation/15d93018-1e73-431d-bac2-851c9bfe3fc3.md) stay open.

## Why the regime matters

In [Sao et al., Section 7](https://arxiv.org/html/2609.05641v1#S7) the bank contains the rows of the first balanced factor and the columns of the second. For an $M\times K$ by $K\times N$ product the scan is absorbed by the bank as soon as $M+N\ge K$. The [formal product application](../../lean/WalshSigns/Scan/Product.lean) includes the copy into the joint bank. Its second theorem uses orthonormal columns to preserve the dot products. The selection time excludes balancing, applying the rotation and multiplying the factors.

* A square product of order 64 gives 128 vectors of width 64. The [published rectangular sweep](https://arxiv.org/html/2609.05641v1#S9) gives $11K/4$ vectors of width $K$ at every tested inner dimension. Low-rank products with $K\le\min(M,N)$ satisfy the condition automatically.
* In the [Qwen calibration](h2/README.md), $48$ parents, $12$ positions, two layers and $70$ or $12$ groups give 80,640 MLP or 13,824 attention rows at width 128. These dimensions illustrate the regime. The experiments used other algorithms. They give no timing evidence for the scan.

## Two ways to check the scope

**Orientation.** For the sign rows $(1,1)$ and $(-1,1)$, squaring the two row sums should give $(4,0)$. The coprime moduli 64 and 81 have selectors 3969 and 1216. The transpose gives $(2753,5185)$ and $7938^2$ has precisely those residues. Using the forward product gives $2432^2$ with residues $(0,4)$. The [kernel fixture](../../lean/WalshSigns/Scan/Packing/Replay.lean) checks both. Replacing the executable transpose output with the forward value in a copy of the log also made the independent checker fail.

**A mask close to the threshold.** At width eight take the Sylvester table and $x=(5,5,5,5,5,5,5,12)$. Even the largest possible normalized, unscaled sum $47/\sqrt{319}$ is below $\lambda=\sqrt{2\log32}$. With denominator 930 the rounded entries are seven copies of 260 and one of 624. For a signed row of the table the checker’s upper bound is $(2444+8)/930>\lambda$. For every other mask each row has at least one mismatch in either orientation, losing at least $2\cdot260$ from that maximum. Thus exactly 16 of the 256 feasible masks fail the rounded check. The [exact enumeration](formalization/certificate_boundary.py) encloses $\lambda^2$ by a rational series. The [certificate](../../lean/WalshSigns/Scan/Certificate/Check.lean) proves acceptance at the stronger walk margin and soundness on the original bank.

## Verification

The source snapshot is the SHA-256 manifest `adbf634e98cdac20c1167496308c009e1d0515477b6137f275fecf45fcc67180`. It identifies [126 inputs](../../lean/SCAN-SHA256SUMS), including 119 local Lean files, the toolchain, project and dependency pins, reference, proof guide, TeX and PDF. The earlier written result and the first edition remain available at their original digests.

From the repository root, the following checks use only saved data, hashes and the standard library of **Python 3.11 or later**.

```bash
set -eo pipefail
shasum -a 256 -c artifacts/kh-sprint-2026-12-19/formalization/edition-3.sha256 lean/SCAN-SHA256SUMS
python3 -B artifacts/kh-sprint-2026-12-19/h1/scope_check.py
python3 -B artifacts/kh-sprint-2026-12-19/formalization/certificate_boundary.py
awk '/^== integer ==/{run=1} run && /\t/' artifacts/kh-sprint-2026-12-19/formalization/verification.txt \
  | python3 -B lean/WalshSigns/Scan/Replay/reference.py --check
```

For a new Lean verification use the [clean build commands](../../lean/WalshSigns/Scan/README.md#reproduction) on a build host. The final pass used Lean 4.36.0 on Spark, a fresh project directory, cached dependencies, and warnings as errors. All nine dependency HEADs matched the pins. The log covers 117 project modules and the two audit entry points. The scan audit checked 2,320 scan and 138 research declarations, plus 51 named axiom reports. The capped-direction audit covered 104 declarations and seven named reports within this development. Neither audit found anything outside `propext`, `Classical.choice` and `Quot.sound`. All seven packing examples and 23 integer replay lines passed.

Lean proves the selector and bounds the charges on the passes it invokes. Counting the elementary operations inside each allowance remains a written argument. The arithmetic model permits very long exact registers. The literal schedule in Section 2 has about $9.09\times10^{81}$ outer steps even at $m=d=1$. For the square example $m=128,d=64$, the [third edition](../../drafts/shared-signs-from-a-table-or-circuit-v3.pdf#page=4) gives $2.18\times10^{99}$ scheduled outer steps before inner work. The executable fixtures test finite components. No elapsed-time or finite-precision result is claimed for the walk.

The build host also served production inference. Builds were serialized in private scratch after memory and load checks. During development a looping polynomial proof reached about 9 GiB resident memory. Only that experimental job was stopped. A direct algebraic proof replaced the problematic tactic. Subsequent checks used an additional 2 GiB anonymous-memory guard. The clean build peaked at 623,300 KiB of tracked anonymous memory with over 27 GiB of available memory throughout. The private build directory was removed after checking identity, ownership and use. Inference was active before and after cleanup. No service was reconfigured. A future run needs a fresh headroom check and isolated scratch on Spark. Defer if the host is busy.

## Assignments and independence

The [first sprint](assignments.md) and [continuation](continuation.md#coordination) identify the research coordinators. The desktop thread ran at fixed Persistent effort on GPT-6.3 Astra. It integrated the formalization, supplied setup, access, evaluation and work bounds, proved the joint-bank application and checked all runs. For the following eleven assignments the reported model and effort were read back from the app. All used GPT-6.3 Astra, at Max except for the High replay implementation. Up to three ran at once.

| Assignment | Contribution |
| --- | --- |
| `scan_rough` | Constructed rough signs, block requests and padding transport, including the trace and the setup charge. |
| `scan_outer` | Proved the clipped walk, parameter bounds, search costs, meter and final certificate with a strict margin. |
| `scan_packing` | Built the integer operations, product-tree passes, axis encodings, packed powers, data widths and six initial packing fixtures. |
| `scan_circuit` | Proved the circuit encoder bound and correspondence of integer-valued real registers to the external code. |
| `scan_replay` | Implemented the executable and independent reference, six boundary proofs and the transpose negative control. |
| `blind_manuscript` | Checked the paper end to end, application dimensions, two-column residues and the four-row energy example. Flagged the inverse schedule. |
| `blind_walks` | Checked the cap, both potentials and 169 rational child pairs. Independently identified idle inverse work and suggested sharing the grid proof. |
| `blind_arithmetic` | Checked integer widths, costs and 750 small arithmetic cases. Distinguished a promised Hadamard from an arbitrary table in the open question. |
| `final_theorem` | Checked the revised paper and applications. Compared packing on all sign tables through width three. |
| `final_machines` | Examined both access modes, internal signals, inverse charges and tree passes, including 1,695 coprime inverse cases and 3,648 small power outputs. |
| `final_potentials` | Reviewed both walks, traces and acceptance. Tested conditional scores and moves and found the width-eight example above. |

The first blind round led to the fixed-schedule clarification, regression for idle steps, shared grid argument and tighter question wording. The product identity was added before the final freeze. Three new reviewers received only the revised snapshot, reading material and verification logs. Each passed accuracy, correctness under the stated model and elegance. The reviewers used the build logs for Lean execution. The [review record](../../records/f5ac818b-1940-4906-adf8-17d76708489a.md) gives their evidence and limits.

## Third edition and fresh blind review

The label and the numerical scale example are the only changes to the manuscript. The 126 second-edition inputs and build logs remain unchanged. The [additional manifest](formalization/edition-3.sha256) links those inputs and logs to both third-edition files. All three fresh GPT-6.3 Astra Max contexts independently passed accuracy, correctness and elegance in a blind review. They examined the original clean build and axiom logs, reperformed the component comparisons and checked the new schedule size. They did not run Lake themselves. The [review record](../../records/c7f03a22-5ca7-434b-a25c-574c456eafae.md) gives the source hashes, individual checks and formal scope.

The [scope note](h1/scope.md) separates selection on any sign table from results that require orthogonality. The rank bound and the hidden-center algorithm assume sign Hadamards. Arbitrary hidden sign edits in one row can already require quadratic reads. No input family was removed from the table theorem.

## Resuming the research

* **H1.** The [four live routes](continuation.md#what-remains-worth-testing) still separate learning the table, selecting directly, finding an adaptive obstruction and extending a promised family. For a direct test, start at $m=1$ on raw Hadamard entries. Try to distinguish the two promise intervals of the [linear score](h1/score.md) under fully adaptive probes while charging the choice of addresses. The [quadratic reduction](h1/contrast.md) identifies the extra statistic a positive solution still needs. A fixed batch lower bound alone cannot exclude an adaptive selector.
* **H2.** The [MLP pass and attention failure](h2/README.md) concern projected layer errors, a different criterion. The [reuse audit](h2/exposure.md) accounts for all 1,213 evaluation parents and shows sensitivity in the comparative p99. Plain Walsh already passed the MLP gates at lower cost. [H2c](../../investigation/79813252-b561-485c-bcbb-273c83140b4a.md) records the deferred attention experiment.
* **K.** The [engineering note](../../drafts/rekv-warm-gqa.note.md) reproduces the warm walk and setup timings from the [matched replay](k/README.md). Almost all net time saved came from layer 27. Charging observed priming reverses the conclusion. [ReKV3a](../../investigation/bb26c2ab-372c-4e78-87b8-03d29d1822b7.md) still calls for the full decoder under a fixed memory budget.
