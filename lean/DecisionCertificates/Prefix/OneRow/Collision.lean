module

public import DecisionCertificates.Prefix.OneRow

/-! The same passing matrix bit, retained row and adjacent statistics can
still hide opposite final codes. Both strict readers stop in time. -/

@[expose] public section

namespace DecisionCertificates.Prefix.OneRow.Fixture
open Coefficients

def near (σ : Rat) : Columns 4 3 := fun k i =>
  if i.val = 0 then (if k.val = 1 then 0 else 1)
  else if i.val = k.val + 1 then 1
  else if i.val = 1 ∧ k.val = 2 then σ / 64 else 0

theorem guard_collision :
    let A := near 1
    let B := near (-1)
    let a := build A
    let b := build B
    let row := weights 125 1500 188
    a.ok = true ∧ b.ok = true ∧
    (∀ i, a.y i = b.y i) ∧
    (∀ i, normSq (A i) = normSq (B i)) ∧
    (∀ k : Fin 2, dot (A k.castSucc) (A k.succ) = dot (B k.castSucc) (B k.succ)) ∧
    read a row [0, 3] = (501 / 1000, 5 / 23104) ∧
    read b row [0, 3] = (501 / 1000, 5 / 23104) ∧
    code (501 / 1000) = 1 ∧
    (run a row).codes = [0, 3] ∧ (run b row).codes = [0, 3] ∧
    row.full A [0, 3] = 26074419 / 52059625 ∧
    row.full B [0, 3] = 25874419 / 52059625 ∧
    dense (row.full A) 3 = [0, 3, 1] ∧ dense (row.full B) 3 = [0, 3, 0] := by
  decide +kernel

end DecisionCertificates.Prefix.OneRow.Fixture
