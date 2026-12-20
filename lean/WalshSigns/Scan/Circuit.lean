module

public import WalshSigns.Scan.Circuit.Correct
public import WalshSigns.Scan.Circuit.Replay
public import WalshSigns.Scan.Circuit.Work

/-!
# Straight-line access to a real matrix and its transpose

`prepare_eq` certifies the one-time load. `computes_entry` and
`transpose_spec` identify the two passes. `setupWork_le`, `forwardWork_le`
and `transposeWork_le` bound their indexed exact-arithmetic work separately.
-/
