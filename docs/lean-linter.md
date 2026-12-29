# Lean linter evaluation

[lean-linter v0.8.0](https://github.com/keithadler/lean-linter/tree/2d62a7ce028ebdcae3e3d1ae470bcf0951b7f05c)
found independently proved copies of the same lemmas in files that build
without warnings. Keep the check advisory. Some repeated statements have
deliberately different proofs, and five of the six supposedly unused private
lemmas are needed by the source as written.

## Scope and cost

The test used a clean archive of `lean/` at `a5d466fd78090f9da33fc9c4b5f3a6a4ab0cc1fd`,
Lean 4.36.0 (`611c117bfaf7`) and the project manifest including Mathlib
`fc4f59e577fe`. The linter built separately with the project's
[toolchain](../lean/lean-toolchain) in place of upstream's 4.37.1. Its
fixture tests passed with 39 default and six opt-in results, and both
native tactic labels matched.

The [25 entry points](../lean/run_lean_linter.py) pulled in 1,182 of the
1,252 Lean files under `lean/`. The other 70 include audits, fixtures and
standalone replays. Separate packages under `artifacts/` were out of scope.
The linter selected 16,140 declarations with source locations. One report
can describe a whole group.

| Local run on arm64 macOS with two Lean threads | Wall time | Result |
| --- | ---: | --- |
| Project builds with cached dependencies and warnings as errors | 1,434.20 s total | Passed |
| Separate linter build | 12.28 s | Passed |
| All 20 default checks, twice | 19.74 s, 9.31 s | 422 byte-identical JSON lines each time |
| Optional `unused-public` | 10.42 s | 18 reports |
| First local advisory run with 58 extra project modules to build | 45.98 s | 16 reports, all matching the full run |
| Final advisory run with all project modules built | 34.84 s | Same 16 reports |

The scan times include `lake env` and module loading. The step replay used
a separate copy with 1,124 modules already built. It fetched and built the
linter, built the remaining 58 `DecisionCertificates` modules, then spent
22.24 s on the selected checks. The final run fetched and rebuilt the
linter and spent 19.95 s scanning with quiet Lake output. It used the
public HTTPS URL without the workstation's local Git URL rewrites.
An earlier fetch failure correctly produced an infrastructure warning.
File cache state varied. These are local
measurements, with no estimate of hosted runner time.

## Findings and limits

- **Repeated proofs.** The 15 `duplicate` groups include four private proofs
  of scaling an exact rational dot product. [Residual](../lean/DecisionCertificates/Prefix/Residual.lean#L36),
  [Solves](../lean/DecisionCertificates/Prefix/Solves.lean#L18),
  [OneRow](../lean/DecisionCertificates/Prefix/OneRow.lean#L66) and
  [Linear](../lean/DecisionCertificates/StrictCutoff/Linear.lean#L16) all
  specialize `dot_linear a 0 y y x` and simplify the zero term. A shared
  lemma could replace them. The single `duplicate-sym` group pairs
  [reorder_three_sums](../lean/FixedGridQuantization/AlphabetInequality.lean#L60)
  and [sum_channels](../lean/FixedGridQuantization/Depressed/RunnerProducts.lean#L21).
  One is the reverse equality of the other.
- **Intentional overlap.** The [research proof](../lean/KVReads/Research/README.md)
  gives a finite-duality argument for the same minimax statement as
  [Moments](../lean/KVReads/Moments/Minimax.lean#L36). Replacing it with
  an alias would lose that argument.
- **Unused helpers.** Omitting [normKey_of_lower_score](../lean/GradientSelection/NormQueries.lean#L48)
  still allowed its file to compile. Repeating the test for the other five
  `dead-private` hits gave unknown identifiers. The proofs pass
  [lineAndKernel_apply](../lean/FixedGridQuantization/Scalar/Orbit.lean#L64)
  and [matrix_row](../lean/CalibrationInformation/Normal/Bank/RealLoss.lean#L28)
  to `simp`. The [chart_identity macro](../lean/GaugeFloors/Atlas/Alignment.lean#L22)
  uses the other three.
  The opt-in scan also missed three public `fields` consumers in
  [ReplayTC](../lean/ReplayTC.lean#L13), outside the selected imports.
- **Naming.** Both `name-shape` reports concern positivity. [base_pos](../lean/KVReads/Li/Marks/Expectation.lean#L29)
  and [scale_pos](../lean/KVReads/SharedMarks/ChargedFixedTariffs.lean#L77)
  prove `1 ≤ x`, which implies positivity. The sole `op-mismatch` hit
  [direct_sum](../lean/WalshSigns/Research/BlockRanges.lean#L212) names a
  direct-sum bound on probe costs.
- **Other suggestions.** There were 308 `universe`, 36 `duplicate-def`,
  two `near-duplicate-def`, 23 `proof-clone` and 28 `proof-variant` reports.
  For example, [screen](../lean/DecisionCertificates/StrictCutoff/Challenge.lean#L26)
  fixes `α : Type` with no promise of higher universes. These counts
  describe suggestions. Only selected examples were investigated.

[Verification](../.github/workflows/lean.yml) already checks warnings,
statements, manifests, axioms and executable replays. The linter's
[trust check](https://github.com/keithadler/lean-linter/blob/2d62a7ce028ebdcae3e3d1ae470bcf0951b7f05c/LeanLinter/Checks/Trust.lean)
reported zero direct concerns. The [manuscript audit](../lean/ManuscriptAudit.lean)
checks transitive dependencies and module coverage. A lint report cannot
establish either property or agreement with the paper.

## CI policy

The final step reports exact and symmetric duplicates, duplicate instances,
mislabels, namespace and docstring mismatches and vacuous statements. It
logs JSON lines and summarizes counts. Only duplicates fired here. It
has a four-minute command timeout, a five-minute step limit and skips
near the job deadline. All earlier verification steps remain unchanged.

The upstream binary exited 1 both for findings and for a missing module.
Use `lake -q env` to suppress Lake's own progress messages. In a replay
with a different Git URL configuration these preceded the linter header
and made an otherwise complete report fail validation.
The [wrapper](../lean/run_lean_linter.py) requires a positive declaration
count under the requested roots, every check's summary, well-formed rows
matching the counts and a consistent exit status (0 clean, 1 with findings).
An incomplete run, timeout, fetch or build error yields a separate
infrastructure warning and no lint verdict.

Before proposing any gate, review examples and intentional exceptions per
check. Run the same pinned tool, checks and modules on base and head.
Compare check, module, declaration and issue identity, ignoring line movement.
Use sorted group members for duplicates. Only a new, reviewed high-confidence
issue should block, such as an accidental contradictory hypothesis confirmed
in the source. Keep existing findings and heuristic suggestions advisory.
A failed comparison needs a rerun.

## Reproduce

From `lean/` with the pinned dependencies and Mathlib cache available, use
Bash. The module list starts with five primary roots, three supplementary
roots and `DecisionCertificates`, then the extra Walsh and KV targets.

```bash
export LEAN_NUM_THREADS=2
read -ra modules <<< "$(python3 -B -c 'from run_lean_linter import MODULES; print(*MODULES)')"
lake --no-cache --wfail build "${modules[@]:0:5}" "${modules[@]:9}"
lake -f tc-manuscripts.toml --no-cache --wfail build "${modules[@]:5:3}"
python3 -B test_run_lean_linter.py
python3 -B run_lean_linter.py
```

For the full scan, check out the linked linter commit in a separate
directory, set `tool` to its absolute path and run the following commands.
Each timed invocation here produced a complete summary and exited 1.

```bash
cp lean-toolchain "$tool/"
(cd "$tool" && lake build lean-linter && bash test/run.sh)
bin="$tool/.lake/build/bin/lean-linter"
time lake -q env "$bin" --json "${modules[@]}" > "$tool/default.jsonl"
time lake -q env "$bin" --json --checks unused-public "${modules[@]}" > "$tool/unused.jsonl"
```

To repeat a private-helper test, pipe a copy with just the reported
declaration omitted into Lean. Only the first command should pass.

```bash
sed '48,50d' GradientSelection/NormQueries.lean | lake env lean -DautoImplicit=false -DwarningAsError=true --stdin
sed '58,59d' FixedGridQuantization/Scalar/Orbit.lean | lake env lean -DautoImplicit=false -DwarningAsError=true --stdin
sed '23,24d' CalibrationInformation/Normal/Bank/RealLoss.lean | lake env lean -DautoImplicit=false -DwarningAsError=true --stdin
sed '17,19d' GaugeFloors/Atlas/Alignment.lean | lake env lean -DautoImplicit=false -DwarningAsError=true --stdin
```
