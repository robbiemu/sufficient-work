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
| `cover` | Walsh circuit covers and the [fixed-watch edit theorem](../artifacts/walsh-engineering-note/proof/README.md) |
| `decision` | Decision certificates, advisory only |

When adding a command, include its inputs in `scripts/lean_ci.py` and extend `scripts/test_lean_ci.py`. Run `python3 -B scripts/test_lean_ci.py` from the repository root. Keep checks that validate papers and pinned inputs outside the conditional proof steps.

## Parallel checks

Pushing a new revision cancels superseded automatic runs of the same workflow on that PR. Each push to `main`, schedule, manual run and retry has a separate concurrency group. Retrying an older commit cannot cancel verification of a newer one. Neither workflow cancels the other.

- Research map runs the W4A8 replay and the remaining integration tests in parallel on every PR update and push to `main`. The `check` status requires both to pass.
- Lean plans once. When selected, the `tc` group runs on a separate runner alongside the other proof groups. Each starts from a fresh checkout. The `verify` status requires the plan and every selected job to succeed. It rejects an unexpected skip.
- The advisory linter runs once over the selected entry points. If both runners contribute modules, they upload only project `.olean` files, their companion files and `.ir` files for a combined pass. Only the linter consumes these artifacts, from the same run. Required proof builds and replays never read them. The handoff is checked, while lint findings remain advisory. If a retry needs an expired one-day artifact, rerun all jobs.

## When only the paper or its Lean proof changes

On pull requests and pushes to `main`, the [advisory check](../scripts/check_paper_changes.py) compares the PR base or previous push tip with the tested commit. This comparison is independent of the proof reuse baseline. Review warnings appear on the changed file and in the job summary, before checksum validation.

Each row with both TeX and Lean links in [the manuscript table](../lean/Manuscripts.md#from-manuscripts-to-checks) counts as one family. A change to any listed TeX file, its adjacent PDF or a PDF linked in that row counts as a paper change. The check follows local imports from the linked Lean entry points and uses both revisions so it can see removed files. A shared proof can prompt review of several families. Papers without a linked formalization and standalone Lean work outside these families are out of scope.

Check whether the statements, hypotheses or proof scope need updating. A citation correction or an internal proof refactor can legitimately change just one side. No matching edit is required to pass CI. Changing both sides does not establish agreement.
