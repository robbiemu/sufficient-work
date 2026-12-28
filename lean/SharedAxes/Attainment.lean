module

public import SharedAxes.Realization

/-! Exact fixed-axis policy existence, separate minima and all second-task budgets at commutation. -/

@[expose] public section

namespace SharedAxes

open Matrix

variable {m k n a b : ℕ}

theorem private_matching (P : Axes m) (C : Matrix (Fin m) (Fin n) ℝ)
    (hd : (inBasis P (gram C)).IsDiag) : ∃ Q : Axes n, PartialMatching (inAxes P C Q) := by
  rw [← gram_left_axes] at hd
  obtain ⟨Q, hm, _⟩ := align_orthogonal_rows _ hd
  exact ⟨Q, hm⟩

variable (A : Matrix (Fin m) (Fin k) ℝ) (B : Matrix (Fin k) (Fin a) ℝ)
    (D : Matrix (Fin k) (Fin b) ℝ) (hB : Contraction (A * B)) (hD : Contraction (A * D))

def budgetValues (budget : ℝ) : Set ℝ :=
  {r | ∃ π : Policy A B D, π.lossOne = r ∧ π.lossTwo ≤ budget}

include hB hD

/-- The main simultaneous-attainment theorem for the supplied factors. -/
theorem simultaneous_floors_iff :
    (∃ π : Policy A B D, π.lossOne = nuclearFloor (A * B) ∧ π.lossTwo = nuclearFloor (A * D)) ↔
      Commute (gram (A * B)) (gram (A * D)) := by
  constructor
  · rintro ⟨π, h₁, h₂⟩
    exact π.commute_of_attains h₁ h₂
  · intro hcomm
    obtain ⟨P, d, H, h₁, h₂, hfix, hlift⟩ := common_image_axes A B D hcomm
    obtain ⟨Q, hQ⟩ := private_matching P _ h₁
    obtain ⟨R, hR⟩ := private_matching P _ h₂
    obtain ⟨π, _, _, _, l₁, l₂⟩ := realize_entry_floors A B D hB hD P Q R d H hfix hlift
    exact ⟨π, l₁.trans ((entryFloor_eq_nuclear_iff _ _ _).mpr hQ),
      l₂.trans ((entryFloor_eq_nuclear_iff _ _ _).mpr hR)⟩

/-- An individual minimum is attained even when the other product still has to use the same
in-range weight and gauge. No commutation of the two Grams is assumed. -/
theorem individual_minima :
    IsLeast (Set.range fun π : Policy A B D ↦ π.lossOne) (nuclearFloor (A * B)) ∧
    IsLeast (Set.range fun π : Policy A B D ↦ π.lossTwo) (nuclearFloor (A * D)) := by
  constructor
  · refine ⟨?_, fun r ⟨π, he⟩ ↦ he ▸ π.lower_bounds.1⟩
    obtain ⟨P, d, H, h₁, _, hfix, hlift⟩ := common_image_axes A B B (Commute.refl _)
    obtain ⟨Q, hQ⟩ := private_matching P _ h₁
    obtain ⟨π, _, _, _, l₁, _⟩ := realize_entry_floors A B D hB hD P Q 1 d H hfix hlift
    exact ⟨π, l₁.trans ((entryFloor_eq_nuclear_iff _ _ _).mpr hQ)⟩
  · refine ⟨?_, fun r ⟨π, he⟩ ↦ he ▸ π.lower_bounds.2⟩
    obtain ⟨P, d, H, h₂, _, hfix, hlift⟩ := common_image_axes A D D (Commute.refl _)
    obtain ⟨R, hR⟩ := private_matching P _ h₂
    obtain ⟨π, _, _, _, _, l₂⟩ := realize_entry_floors A B D hB hD P 1 R d H hfix hlift
    exact ⟨π, l₂.trans ((entryFloor_eq_nuclear_iff _ _ _).mpr hR)⟩

theorem budget_feasible_iff (budget : ℝ) :
    (budgetValues A B D budget).Nonempty ↔ nuclearFloor (A * D) ≤ budget := by
  constructor
  · rintro ⟨_, π, _, hπ⟩
    exact π.lower_bounds.2.trans hπ
  · intro hb
    obtain ⟨π, he⟩ := (individual_minima A B D hB hD).2.1
    exact ⟨π.lossOne, π, rfl, he.trans_le hb⟩

theorem commuting_budget_minimum (hcomm : Commute (gram (A * B)) (gram (A * D)))
    {budget : ℝ} (hb : nuclearFloor (A * D) ≤ budget) :
    IsLeast (budgetValues A B D budget) (nuclearFloor (A * B)) := by
  obtain ⟨π, h₁, h₂⟩ := (simultaneous_floors_iff A B D hB hD).mpr hcomm
  exact ⟨⟨π, h₁, h₂.trans_le hb⟩, fun _ ⟨p, he, _⟩ ↦ p.lower_bounds.1.trans he.le⟩

end SharedAxes
