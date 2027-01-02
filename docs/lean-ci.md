# When CI repeats a proof

[Lean verification](../.github/workflows/lean.yml) checks the manuscript and proof package digests and the small Walsh examples on every pull request and push to `main`. The separate research-map workflow still runs its integration checks. A change to a PDF or its checksum alone therefore need not start Lean.

The [planner](../scripts/lean_ci.py) compares the checked-out tree with the most recent completed push or scheduled run of this workflow on `main`. It requires a successful run from this repository and checks that the commit is an ancestor of the PR base or the previous push tip. Git compares file names, modes and blob IDs, including both sides of a move. No build outputs come from the previous run.

Each group includes its entry points, all source files in its directories and their transitive local imports. For example, editing `KVReads/AxiomAudit.lean` also reruns the Walsh scan and Li groups. Editing a Walsh cover theorem only selects its own group. Directory membership matters because some audits enumerate files and the scan generates imports. Python references, external fixtures and package inputs are tracked separately.

The workflow runs in full when it lacks a verified baseline, cannot establish dependencies, or sees a change to the planner, workflow, shared build settings, toolchain or dependency lock. Manual runs and the Sunday run at 05:23 UTC always run the full suite. The job summary lists selected and reused groups. The advisory linter covers the selected entry points. Full runs also check for duplicates across groups. The decision-certificate build belongs to the advisory linter and carries no required verification status.

| Group in the job summary | Scope |
| --- | --- |
| `signs` | Walsh signs, scan, circulant and Paley proofs |
| `kv` | KV reads, RefineKV, shared marks, halfspace, score features and Qualia |
| `li` | Li index, query costs and FP32 replays |
| `grid` | Fixed grid, gradient selection and GaugeFloors |
| `tc` | Selection limits, calibration information and shared axes |
| `cost` | Five standalone calibration proof packages |
| `cover` | Walsh circuit covers |
| `decision` | Decision certificates, advisory only |

When adding a command, include its inputs in `scripts/lean_ci.py` and extend `scripts/test_lean_ci.py`. Run `python3 -B scripts/test_lean_ci.py` from the repository root. Keep checks that validate papers and pinned inputs outside the conditional proof steps.
