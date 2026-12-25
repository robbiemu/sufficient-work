module

public import DecisionCertificates.StrictCutoff.Proof

public section

namespace DecisionCertificates.StrictCutoff

/-- Closed upper equality rejects. Lower equality with room above is ambiguous. -/
theorem boundaries :
    screen (-3 : Rat) (some (-2, -1)) = some true ∧
    screen (-1 : Rat) (some (-2, -1)) = some false ∧
    screen (0 : Rat) (some (0, 0)) = some false ∧
    screen (0 : Rat) (some (0, 1)) = none ∧
    screen (0 : Rat) (some (1, -1)) = none ∧
    resolve (0 : Rat) (some (1, -1)) (fun _ => false) = false ∧
    resolve (0 : Rat) none (fun _ => true) = true := by decide

/-- The binary64 predecessor of 1/4 and 1/4 lead to different decisions on a tie. -/
theorem cutoffWord :
    screen ((1 : Rat) / 4 - 1 / 2^55) (some (1/4, 1/4)) = some true ∧
    screen ((1 : Rat) / 4) (some (1/4, 1/4)) = some false := by decide +kernel

/-- Merely ordering the endpoints does not prove that a fast report is safe. -/
theorem unsoundReport :
    screen (0 : Rat) (some (0, 0)) = some false ∧
    ¬ Encloses (1 : Rat) (some (0, 0)) := by
  refine ⟨by decide, fun h => ?_⟩
  exact (by decide : ¬ (1 : Rat) ≤ 0) (h (by decide)).2

end DecisionCertificates.StrictCutoff
