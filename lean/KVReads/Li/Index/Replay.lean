module

public import KVReads.Li.Index
meta import KVReads.Li.Index
import all Lean.Shell

/-!
# A negative integer peak, addressed rereads, and a tied head

Run from lean/ with
`lake env lean -DwarningAsError=true --run KVReads/Li/Index/Replay.lean`.
One tiny block checks three independent two-coordinate products. A
second uses non-dyadic rationals, including a negative third which
must be floored before the integer search. Pass `--full` to exercise
the two-row fractional case with a geometric search at every probe.
-/

public section

namespace KVReads.Li.Index.Replay

private def pair (b : ℕ) (k : Fin 2 → Fin 128 → ℚ) (q : Fin 3 → Fin 128 → ℚ)
    (answers : Fin 3 → ℚ) (expected : Fin 3 → ℤ) : IO Unit := do
  let db := block b k (Halfspace.Tree.zeroTapes 2)
  let r := read db q (by decide)
  let winners : Fin 3 → ℕ := ![1, 0, 1]
  for h in List.finRange 3 do
    unless r.integerPeak h = expected h ∧ (r.row h).val = winners h ∧
        r.peak h = answers h do
      throw (IO.userError s!"incorrect score or address for head {h.val}")
    let search := (Halfspace.lookup r.batch h).search
    unless search.tally.calls = 8 + db.directory.bits + Halfspace.width (query b 2 (q h)) do
      throw (IO.userError "wrong maximum search length")
    IO.println s!"width {b}, head {h.val}, row {(r.row h).val}, score {r.peak h}, probes {search.tally.calls}"

/-- Width zero gives S = 1024 and P = 2^32. The last query is zero,
so only the tagged first coordinate of the winning key survives. -/
private def small : IO Unit :=
  let k (i : Fin 2) (j : Fin 128) : ℚ := if j = 0 ∧ i = 0 ∨ j = 1 then -1 else 0
  let q (h : Fin 3) (j : Fin 128) : ℚ :=
    if h = 2 then 0 else if j = 0 then (if h = 0 then 1 else -1)
    else if j = 1 then 1 else 0
  let P : ℤ := 2^32
  pair 0 k q ![-1, 0, 0] ![P+1-1024*P^2, -1024*P, 1]

/-- The physical score is -1/9 - 1/8. The common query denominator
is six. The first integer coordinate rounds strictly down. -/
private def fractions : IO Unit := do
  let k (_ : Fin 1) (j : Fin 128) : ℚ := if j = 0 then -1/3 else if j = 1 then -1/4 else 0
  let q (_ : Fin 1) (j : Fin 128) : ℚ := if j = 0 then 1/3 else if j = 1 then 1/2 else 0
  let db := block 2 k (Halfspace.Tree.zeroTapes 1)
  let r := read db q (by decide)
  let S := Int.ofNat (Nat.shiftLeft 1 1036)
  let P := Int.ofNat (Nat.shiftLeft 1 2086)
  let expected := (2*P+1) * (P * (-S / 3)) + 3*P * (P * (-S / 4))
  unless r.integerPeak 0 = expected ∧ r.peak 0 = -17/72 do
    throw (IO.userError "incorrect rational score or signed floor")
  -- A 3121-bit key, a 2088-bit query and one occupied bin. Each probe
  -- buys one directory slot and one leaf at backing width 3120. The
  -- header is one bit wider. The three rational packets use frame 3129.
  let probes := 8 + 3121 + 2088 + 1
  let expectedLines := (3121+4096) + probes*2*(3120+4096) + 3*(3129+4096)
  unless lines db q r = expectedLines ∧ transferBits db q r = 1024 * expectedLines do
    throw (IO.userError "wrong aligned transfer bill for the addressed rational score")
  IO.println s!"fractional score {r.peak 0}, lines {expectedLines}"

/-- Changing the sign of the first query coordinate exchanges the
maximizer. The two keys have a common second coordinate. -/
private def extended : IO Unit :=
  let k (i : Fin 2) (j : Fin 128) : ℚ :=
    if j = 0 then (if i = 0 then -1/2 else -1/3) else if j = 1 then -1/4 else 0
  let q (h : Fin 3) (j : Fin 128) : ℚ :=
    if h = 2 then 0 else if j = 0 then (if h = 0 then 1/3 else -1/3)
    else if j = 1 then 1/2 else 0
  let S := Int.ofNat (Nat.shiftLeft 1 1036)
  let P := Int.ofNat (Nat.shiftLeft 1 2088)
  let a := P * (-S / 3) + 1
  let c := 3*P * (P * (-S / 4))
  pair 2 k q ![-17/72, 1/24, 0] ![(2*P+1)*a+c, (-2*P+1)*(P * (-S / 2))+c, a]

def check (full : Bool := false) : IO Unit := do
  Lean.Internal.setExitOnPanic true
  small
  fractions
  if full then extended

end KVReads.Li.Index.Replay

def main (args : List String) : IO Unit := KVReads.Li.Index.Replay.check (args.contains "--full")
