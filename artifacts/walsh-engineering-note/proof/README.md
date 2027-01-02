# Undetected column edits in Lean

[WalshEdit.missed_edit](WalshEdit.lean) applies to the leading real Walsh block
at every order `n ≥ 1609`. For any sets of at most two watched rows per column,
it gives a different matrix agreeing at every watched cell. The permitted edits
are a single column negation, a swap of distinct columns, or a swap followed
by negation of both swapped columns.

An unwatched column can be negated. Otherwise
[WalshEdit.missed_pair](WalshEdit/Signs.lean) applies `WalshCover.twoSignBound`
to the first 1,609 columns with all rows available. Both parities for every
pair would imply `1609 ≤ 1608`. A missing parity means the two columns agree
everywhere on the union of their watches or disagree everywhere there.
The corresponding swap preserves the watched values. Nonsingularity makes
each edit change the matrix.

[CheckWalshEdit.lean](CheckWalshEdit.lean) restates the theorem with literal
Walsh entries and all three edits written cell by cell. The proof addresses
fixed watch sets. Adaptive procedures and orthogonality are outside its scope.

## Replay

Lean and Mathlib are pinned to v4.36.0. From the repository root,
with the pinned toolchain on PATH and LEAN_PATH containing the absolute
directories of its prebuilt Mathlib and dependency modules, run

```sh
sh artifacts/walsh-engineering-note/proof/verify.sh --prebuilt
```

The script checks [LEAN.sha256](LEAN.sha256) and the existing
[WalshCover manifest](../../../lean/WALSH-COVER-SHA256SUMS), copies sources
into a fresh directory, and builds with one Lean thread and warnings as
errors. The prebuilt replay passed with 39 build jobs. The audit checked
82 declarations in 15 WalshCover modules and 5 in 2 WalshEdit modules.
Both theorem axiom lists contained only `propext`, `Classical.choice`, and
`Quot.sound`. The alternative build using the Lake manifest without
`--prebuilt` was not run.
