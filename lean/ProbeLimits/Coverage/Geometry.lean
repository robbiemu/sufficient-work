module

public import ProbeLimits.Coverage.Geometry.Orders
public import ProbeLimits.Coverage.Geometry.Angles

/-! The balanced and neighboring sign layers in the real panel game. The public
lengths, projected rows, and both strict orders agree throughout the family. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage.Geometry

open Neighbors FullPanels

theorem valid (s : Signs) : Target.direction.Domain readout (instancePanel s) := by
  refine ⟨panel_valid s, fun _ ↦ ?_⟩
  rw [selected_set, winner_set]
  change leftCenter s ≠ 0 ∧ rightCenter s ≠ 0
  exact ⟨norm_pos_iff.mp (center_norm_pos s).1, norm_pos_iff.mp (center_norm_pos s).2⟩

theorem high (s : Signs) (hs : s ∈ layer 32) :
    (999 : ℝ)/1000 < cosine (center ((instancePanel s).selected readout) (instancePanel s).rows)
      (center (instancePanel s).winners (instancePanel s).rows) := by
  rw [selected_set, winner_set]
  exact balanced_cosine s hs

theorem low (s : Signs) (hs : s ∈ adjacent) : ¬ Target.direction.Passes readout (instancePanel s) := by
  change ¬ 4/5 ≤ cosine (center ((instancePanel s).selected readout) _) (center (instancePanel s).winners _)
  rw [selected_set, winner_set]
  apply not_le.mpr
  exact ((le_abs_self _).trans_lt (adjacent_cosine s hs)).trans (by norm_num)

end ProbeLimits.Coverage.Geometry
