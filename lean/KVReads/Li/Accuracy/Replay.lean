module

public import KVReads.Li.Accuracy.IntegerWork
meta import KVReads.Li.Accuracy.IntegerWork
import all Lean.Shell

/-!
# Executable checks of the sparse emitter

Run `lake env lean --run KVReads/Li/Accuracy/Replay.lean` from `lean/`.
The expected words use the exact fractions below. The adjacent-word
comparisons in reference.py check both signs of the two midpoints.
The encoder maps either sign of rounded zero to the same +0 word.
-/

public section

namespace KVReads.Li.Accuracy.Replay

open KVReads.Moments.Parity (FiniteBF16)

/-- Use natural-number addresses, with a trap at every unlisted address.
Compare both integer runs with the rational emitter and the reference bits. -/
private def checkCase (tag : String) (R hit : List ℕ) (s : ℕ) (a : ℕ → ℕ)
    (value : ℕ → FiniteBF16) (expected : ℕ) : IO Unit := do
  let address (i : ℕ) := if i ∈ R ∨ i ∈ hit then i else panic! "unlisted address"
  let A (i : ℕ) := a (address i)
  let v (i : ℕ) (_ : Fin 128) := value (address i)
  let q := emit R.toFinset hit.toFinset ((s : ℚ) / 2^17) (fun i => (A i : ℚ) / 2^17) v 127
  let x := integerRun R.toFinset hit.toFinset 17 s A v 127
  let y := listRun R.reverse hit.reverse 17 s A v 127
  let n := R.length + hit.length
  unless x.1.bits.toNat = expected ∧ x.1 = y.1 ∧ x.1 = q ∧ y.2 ≤ x.2 ∧
      x.2 ≤ (14 * n + 410) * (n.size + 17 + 564)^2 do
    throw (IO.userError s!"{tag} failed, got {x.1.bits.toNat}, expected {expected}")
  IO.println s!"{tag} passed"

def check : IO Unit := do
  Lean.Internal.setExitOnPanic true
  let a (i : ℕ) := [6, 8, 1, 4][i]!
  let v (i : ℕ) := FiniteBF16.encodeSmall ([1, -1, 2, 0] : List ℤ)[i]!
  checkCase "empty" [] [] 4 a v 0
  checkCase "zero denominator" [0] [] 4 (fun _ => 0) v 0
  -- The window keeps 6. The three hits use 8, 4 and 4, giving 6/22.
  checkCase "heavy, light and equal" [0] [1, 2, 3] 4 a v 0x3e8ba2e9
  checkCase "negative (-1/7)" [0] [1] 4 a v 0xbe124925
  -- The least BF16 subnormal has magnitude 2⁻¹³³. The two ratios are
  -- 2⁻¹⁵⁰ and 3·2⁻¹⁵⁰, exactly halfway at consecutive FP32 ranks.
  let tiny (neg : Bool) (i : ℕ) : FiniteBF16 :=
    if i = 0 then ⟨neg, 0, 1⟩ else ⟨false, 0, 0⟩
  let share (n i : ℕ) := if i = 0 then n else 2^17-n
  checkCase "even lower midpoint" [0, 1] [] 1 (share 1) (tiny false) 0
  checkCase "even upper midpoint" [0, 1] [] 1 (share 3) (tiny false) 2
  checkCase "negative midpoint to positive zero" [0, 1] [] 1 (share 1) (tiny true) 0
  checkCase "negative midpoint to even magnitude" [0, 1] [] 1 (share 3) (tiny true) 0x80000002
  let largest (neg : Bool) : FiniteBF16 := ⟨neg, 254, 127⟩
  checkCase "positive BF16 maximum" [0] [] 1 a (fun _ => largest false) 0x7f7f0000
  checkCase "negative BF16 maximum" [0] [] 1 a (fun _ => largest true) 0xff7f0000
  checkCase "extreme cancellation" [0, 1] [] 1 (fun _ => 1)
    (fun i => largest (decide (i = 0))) 0
  checkCase "signed zero RMS" [0, 1] [] 1 a (fun i => ⟨decide (i = 0), 0, 0⟩) 0

end KVReads.Li.Accuracy.Replay

def main : IO Unit := KVReads.Li.Accuracy.Replay.check
