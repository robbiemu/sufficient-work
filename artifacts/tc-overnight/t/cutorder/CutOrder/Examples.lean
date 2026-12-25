module

public import CutOrder.Proof

@[expose] public section

namespace CutOrder

/-- In the three-row example only the first orientation is complemented. -/
def tied (i : Fin 3) : Row Rat :=
  if i.val = 0 then ⟨1, -2⟩ else if i.val = 1 then ⟨-1, 2⟩ else ⟨0, 0⟩

def atHalf (i : Fin 3) : Bool := decide (0 < (tied i).score (1/2))

theorem tied_sorted : (List.finRange 3).Pairwise (fun a b => precedes tied a b = true) := by
  decide +kernel

theorem tied_run :
    let c := prepare tied
    let r := (plan c).run atHalf
    c.order.toList = [0, 1, 2] ∧ c.negative.toList = [true, false, false] ∧
    r.probes = [(1, false), (0, false)] ∧ r.answer.cut = 1 ∧
    r.answer.bits.toList = [false, false, false] := by
  simp only [prepare, List.mergeSort_of_pairwise tied_sorted]
  decide +kernel

/-- Reversing the equal roots breaks monotonicity and yields a wrong output. -/
theorem reversed_tie :
    let c : Cache 3 := ⟨#v[1, 0, 2], #v[true, false, false]⟩
    c.Permutation ∧ ¬c.Monotone atHalf ∧
    ((plan c).run atHalf).answer.bits[1] ≠ atHalf 1 := by
  intro c
  refine ⟨?_, ?_, ?_⟩
  · have ids : List.finRange 3 = [0, 1, 2] := by decide +kernel
    rw [Cache.Permutation, ids]
    exact List.Perm.swap 0 1 [2]
  · intro h
    have earlier := h 0 1 (by decide +kernel) (by decide +kernel)
    exact absurd earlier (by decide +kernel)
  · decide +kernel

end CutOrder
