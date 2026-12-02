module

public import FixedGridQuantization.Coupled.BoxCharts
import Mathlib.Tactic.NormNum

/-! Exact alphabet and attainable minima on the four-dimensional region. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

/-- Optimize a class with one distinguished point and an attained lower bound
on all its competitors. -/
theorem minimum_with_exception (K J : Mat₂) (P : Mat₂ → Prop) (E : ℝ)
    (hJ : P J) (hE : E ∈ matrixLoss K '' {Z | P Z})
    (hbound : ∀ Z, P Z → Z ≠ J → E ≤ matrixLoss K Z) :
    IsLeast (matrixLoss K '' {Z | P Z}) (min (matrixLoss K J) E) := by
  constructor
  · rcases le_total (matrixLoss K J) E with h | h
    · rw [min_eq_left h]
      exact ⟨J, hJ, rfl⟩
    · rwa [min_eq_right h]
  · rintro _ ⟨Z, hZ, rfl⟩
    by_cases he : Z = J
    · subst Z
      exact min_le_left _ _
    · exact (min_le_right _ _).trans (hbound Z hZ he)

theorem box_unique_full {a b c d : ℝ} (h : Box a b c d)
    (hgap : fullLoss a b c d < boxOtherLoss a b c d) {Z : Mat₂}
    (hZ : ProductAlphabet (k := Fin 2) Z)
    (hwin : matrixLoss (!![a, b; c, d] : Mat₂) Z ≤ fullLoss a b c d) :
    Z = allMaximum (Fin 2) := by
  by_contra hne
  exact (not_lt_of_ge hwin) (hgap.trans_le (box_other_bound h hZ hne))

/-- The four-dimensional theorem includes the faces `a = 2` and `d = 2`.
The attainable loss at the threshold uses the second chart. -/
theorem four_dimensional_box {a b c d : ℝ} (h : Box a b c d) :
    IsLeast (alphabetLosses (!![a, b; c, d] : Mat₂))
      (min (fullLoss a b c d) (boxOtherLoss a b c d)) ∧
    IsLeast (attainableLosses (!![a, b; c, d] : Mat₂))
      (if 1/4 < gamma a b c d then min (fullLoss a b c d) (boxOtherLoss a b c d)
       else boxOtherLoss a b c d) := by
  let K : Mat₂ := !![a, b; c, d]
  have hE := box_chart_loss h
  have haE : boxOtherLoss a b c d ∈ alphabetLosses K := by
    obtain ⟨Z, hZ, he⟩ := hE
    exact ⟨Z, attainable_mem_alphabet hZ, he⟩
  constructor
  · rw [← fullLoss_eq]
    exact minimum_with_exception K _ _ _ allMaximum_alphabet haE
      (fun _ hZ hne ↦ box_other_bound h hZ hne)
  · by_cases hγ : 1/4 < gamma a b c d
    · rw [ite_eq_left hγ, ← fullLoss_eq]
      exact minimum_with_exception K _ _ _ ((allMaximum_iff_gamma h.sector).2 hγ) hE
        (fun _ hZ hne ↦ box_other_bound h (attainable_mem_alphabet hZ) hne)
    · rw [ite_eq_right hγ]
      refine ⟨hE, ?_⟩
      rintro _ ⟨Z, hZ, rfl⟩
      apply box_other_bound h (attainable_mem_alphabet hZ)
      rintro rfl
      exact hγ ((allMaximum_iff_gamma h.sector).1 hZ)

/-- The strict in-range seed in the manuscript. -/
theorem seed_gap :
    let K : Mat₂ := !![39/20, 13/10; 13/10, 39/20]
    IsLeast (alphabetLosses K) (197/200) ∧ IsLeast (attainableLosses K) (217/200) := by
  have h : Box (39/20) (13/10) (13/10) (39/20) := by constructor <;> norm_num
  have ht := four_dimensional_box h
  norm_num [gamma_strict_test h.sector, fullLoss, boxOtherLoss, min_def] at ht
  exact ht

end FixedGridQuantization.Coupled
