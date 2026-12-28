module

public import SharedAxes.Endpoint.Alignment
public import SharedAxes.Endpoint.Gap
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! At the private-basis test, construct the simultaneous block matchings and
lift them at the prescribed width. A failed test costs a uniform positive amount. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Endpoint

open Matrix Finset

variable {m n k : ℕ}

variable {a b : ℕ} {A : Matrix (Fin m) (Fin k) ℝ}
  {B : Matrix (Fin k) (Fin a) ℝ} {D : Matrix (Fin k) (Fin b) ℝ}

theorem fixed_entry (π : Policy A B D) (he : π.lossTwo = nuclearFloor (A*D)) :
    blockEntries (A*B) (A*D) π.output π.rightOne - pairing (A*B) (A*B) ≤ π.lossOne := by
  have hm := matching_of_risk_eq_nuclear _ _ _ _ _ π.meanTwo he
  have hd : (gram (inAxes π.output (A*D) π.rightTwo)).IsDiag := hm.gram_isDiag
  rw [gram_inAxes] at hd
  rw [← split_entries _ _ _ _ hd,← entryFloor_inAxes]
  exact entryFloor_le_coupledRisk _ _ _ π.meanOne

theorem fixed_lower (π : Policy A B D) (he : π.lossTwo = nuclearFloor (A*D)) :
    lower (A*B) (A*D) ≤ π.lossOne :=
  (sub_le_sub (block_bound _ _ _ _) le_rfl).trans (fixed_entry π he)

theorem fixed_gap (h : ¬ Compatible (A*B) (A*D)) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ π : Policy A B D, π.lossTwo = nuclearFloor (A*D) →
      lower (A*B) (A*D) + ε ≤ π.lossOne := by
  obtain ⟨ε,he,hb⟩ := strict_gap _ _ h
  refine ⟨ε,he,fun π hp ↦ ?_⟩
  unfold lower
  linarith only [fixed_entry π hp,hb π.output π.rightOne]

theorem matching_lift (hB : Contraction (A*B)) (hD : Contraction (A*D))
    (h : Compatible (A*B) (A*D)) :
    ∃ π : Policy A B D, π.lossTwo = nuclearFloor (A*D) ∧ π.lossOne = lower (A*B) (A*D) := by
  obtain ⟨Q,hQ⟩ := ready_basis h
  obtain ⟨E,J,he,ha,hj⟩ := range_projector A
  have hfix : E * (A*B) = A*B := by rw [← Matrix.mul_assoc,ha]
  obtain ⟨P,hd,hd₂,matched⟩ := compatible_output hQ he hfix (commute_projector_gram he ha D)
  obtain ⟨fix, lift⟩ := image_equations ha hj P hd
  obtain ⟨R,hR⟩ := private_matching P _ hd₂
  obtain ⟨π,_,_,_,l₁,l₂⟩ := realize_entry_floors A B D hB hD P Q R _ _ fix lift
  refine ⟨π,l₂.trans ((entryFloor_eq_nuclear_iff _ _ _).mpr hR),?_⟩
  rw [l₁,entryFloor_inAxes,lower,split_entries _ _ _ _ hd₂,(block_eq_iff _ _ _ _).mpr matched]

/-- The first product uses a single private basis across all second eigenspaces. -/
theorem private_basis_iff (hB : Contraction (A*B)) (hD : Contraction (A*D)) :
    (∃ π : Policy A B D, π.lossTwo = nuclearFloor (A*D) ∧ π.lossOne = lower (A*B) (A*D)) ↔
      Compatible (A*B) (A*D) := by
  refine ⟨?_,matching_lift hB hD⟩
  rintro ⟨π,h₂,h₁⟩
  by_contra h
  obtain ⟨ε,hε,hs⟩ := fixed_gap h
  linarith only [hε,h₁,hs π h₂]

end SharedAxes.Endpoint
