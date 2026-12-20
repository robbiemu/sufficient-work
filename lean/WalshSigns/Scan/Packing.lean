module

public import WalshSigns.Scan.Packing.Query

/-!
# Exact block queries

`Packing.ask_spec` evaluates the linear, square, and cap queries for disjoint
signed columns. `Packing.tableEncoder_spec` supplies the table implementation
of the one-index encoder. `Packing.power_spec` is the executable integer core.

The caller supplies a shared list of small distinct primes, stored inputs
and their index layouts. Each column has one destination and a multiplier
in `{-1, 0, 1}`. Zero omits that column. All three queried polynomials vanish
at zero, so empty block slots make no contribution.

`Run.work` is an arithmetic and indexed-access allowance. It includes reads
of materialized arrays, loop control, and result writes. `Run.peak` bounds
integer data magnitudes. The bound `2^registerBits` allows equality and thus
one more magnitude bit, plus a sign. These counters describe the algorithm.
Computing the counters themselves is outside the arithmetic model, as are
the bit costs of the exact-real registers.

The encoding uses a tree with padding factors of one. At a node of width
`w`, one pass spends at most a constant times `w` times the single-modulus
bit bound. Widths sum to the padded width on every level. Each repeated
query therefore pays for one root reduction per unpacked row and two
short reductions per visited fork.
-/
