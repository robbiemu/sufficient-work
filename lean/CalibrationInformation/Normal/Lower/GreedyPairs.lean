module

public import CalibrationInformation.Normal.Lower.Score
public import Mathlib.Data.Fin.Tuple.Sort

/-! Pair the contributions of every two positions in descending ratio order.
Tied ratios contribute zero. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower

open Finset

def inputFields : Fin 76 ≃ InputField := (@finProdFinEquiv 19 4).symm

noncomputable def descending (c : Vector) : Order :=
  (Tuple.sortDesc (ratio c ∘ inputFields)).trans inputFields

theorem descending_order (c : Vector) : Antitone (ratio c ∘ descending c) :=
  Tuple.antitone_sortDesc (ratio c ∘ inputFields)

private theorem difference_of_sides {n : ℕ} (w : Fin n → ℚ) (i : Fin n) :
    (∑ j, w j) - w i - 2*(∑ j, if j < i then w j else 0) =
      ∑ j, (if i < j then w j else if j < i then -w j else 0) := by
  have hi : w i = ∑ j, if i = j then w j else 0 := by simp
  conv_lhs => rw [hi]
  rw [mul_sum, ←sum_sub_distrib,←sum_sub_distrib]
  apply sum_congr rfl
  intro j _
  rcases lt_trichotomy i j with h|rfl|h
  · simp [h,h.ne,not_lt.mpr h.le]
  · simp
  · simp [h,h.ne',not_lt.mpr h.le]
    ring

/-- Symmetrization of the exact midpoint expectations of the individual intervals. -/
theorem sorted_pair_sum {n : ℕ} (r w : Fin n → ℚ) (hr : Antitone r) :
    4*(∑ i, r i*(w i/2)*((∑ j, w j) - w i - 2*(∑ j, if j < i then w j else 0))) =
      ∑ i, ∑ j, w i*w j*|r i-r j| := by
  let term (i j : Fin n) := r i*(w i/2)*(if i < j then w j else if j < i then -w j else 0)
  have entry (i j : Fin n) : 2*(term i j + term j i) = w i*w j*|r i-r j| := by
    rcases lt_trichotomy i j with h|rfl|h
    · simp only [term,h,not_lt.mpr h.le,↓reduceIte,abs_of_nonneg (sub_nonneg.mpr (hr h.le))]
      ring
    · simp [term]
    · simp only [term,h,not_lt.mpr h.le,↓reduceIte,abs_of_nonpos (sub_nonpos.mpr (hr h.le))]
      ring
  simp_rw [difference_of_sides, mul_sum]
  change (∑ i, ∑ j, 4*term i j) = _
  simp_rw [←entry, mul_add, sum_add_distrib]
  rw [sum_comm (f := fun i j ↦ 2*term j i)]
  simp_rw [←mul_sum]
  ring

theorem double_triangle {n : ℕ} (f : Fin n → Fin n → ℚ)
    (hs : ∀ i j, f i j = f j i) (hd : ∀ i, f i i = 0) :
    (∑ i, ∑ j, f i j) = 2*(∑ i, ∑ j, if j < i then f i j else 0) := by
  let g (i j : Fin n) := if j < i then f i j else 0
  have h (i j : Fin n) : f i j = g i j + g j i := by
    rcases lt_trichotomy i j with k|rfl|k
    · simp [g,k,not_lt.mpr k.le,hs i j]
    · simp [g,hd]
    · simp [g,k,not_lt.mpr k.le]
  calc
    _ = ∑ i, ∑ j, (g i j+g j i) := by
      apply sum_congr rfl
      intro i _
      exact sum_congr rfl (fun j _ ↦ h i j)
    _ = 2*(∑ i, ∑ j, g i j) := by
      simp only [sum_add_distrib]
      rw [sum_comm (f := fun i j ↦ g j i)]
      ring

end CalibrationInformation.Normal.Lower
