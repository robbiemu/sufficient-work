module

public import GaugeFloors.Rotations.Maximum
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Every rounded code product with the maximum spectrum is a signed copy of the
positive all-maximum product. Outer sign changes preserve actual rounded factorizations. -/

@[expose] public section

namespace GaugeFloors

open Matrix FixedGridQuantization

private theorem ternary_abs_le_one (x : ℝ) : |ternary x| ≤ 1 := by
  rcases ternary_mem x with h | h | h <;> rw [h] <;> norm_num

private theorem channel_abs_le_one (x y : ℝ) : |ternary x * ternary y| ≤ 1 := by
  rw [abs_mul]
  calc
    _ ≤ 1 * |ternary y| := mul_le_mul_of_nonneg_right (ternary_abs_le_one x) (abs_nonneg _)
    _ ≤ 1 := by simpa using ternary_abs_le_one y

private theorem saturated_sum {a b : ℝ} (ha : |a| ≤ 1) (hb : |b| ≤ 1) (h : |a+b| = 2) :
    a+b = 2*a := by
  obtain ⟨ha₁, ha₂⟩ := abs_le.mp ha
  obtain ⟨hb₁, hb₂⟩ := abs_le.mp hb
  by_cases h₀ : 0 ≤ a+b
  · rw [abs_of_nonneg h₀] at h
    linarith
  · rw [abs_of_neg (lt_of_not_ge h₀)] at h
    linarith

private theorem saturated_entries {Z : M₂} (hcap : ∀ i j, |Z i j| ≤ 2) (hE : energy Z = 16) :
    ∀ i j, |Z i j| = 2 := by
  have hs i j : (Z i j)^2 ≤ 4 := by
    have h := (sq_le_sq₀ (abs_nonneg (Z i j)) (by norm_num)).mpr (hcap i j)
    norm_num [sq_abs] at h
    exact h
  rw [energy_entries] at hE
  intro i j
  suffices h : (Z i j)^2 = (2 : ℝ)^2 by
    simpa using (sq_eq_sq_iff_abs_eq_abs _ _).mp h
  fin_cases i <;> fin_cases j
  · change (Z 0 0)^2 = 2^2
    linarith only [hE, hs 0 1, hs 1 0, hs 1 1, hs 0 0]
  · change (Z 0 1)^2 = 2^2
    linarith only [hE, hs 0 1, hs 1 0, hs 1 1, hs 0 0]
  · change (Z 1 0)^2 = 2^2
    linarith only [hE, hs 0 1, hs 1 0, hs 1 1, hs 0 0]
  · change (Z 1 1)^2 = 2^2
    linarith only [hE, hs 0 1, hs 1 0, hs 1 1, hs 0 0]

private def signDiagonal (s : Fin 2 → ℝ) (hs : ∀ i, s i = -1 ∨ s i = 1) : O₂ :=
  ⟨Matrix.diagonal s, (Matrix.mem_orthogonalGroup_iff (Fin 2) ℝ).mpr (by
    rw [Matrix.diagonal_transpose, Matrix.diagonal_mul_diagonal]
    ext i j
    by_cases h : i = j
    · subst j
      rcases hs i with hi | hi <;> simp [hi]
    · simp [h])⟩

private theorem ternary_signed {s : ℝ} (hs : s = -1 ∨ s = 1) (x : ℝ) :
    ternary (s * x) = s * ternary x := by
  rcases hs with rfl | rfl <;> simp [ternary_neg]

private theorem round_left_sign (X : M₂) (s : Fin 2 → ℝ) (hs : ∀ i, s i = -1 ∨ s i = 1) :
    roundMatrix (Matrix.diagonal s * X) = Matrix.diagonal s * roundMatrix X := by
  ext i j
  simp [Matrix.diagonal_mul, ternary_signed (hs i)]

private theorem round_right_sign (Y : M₂) (s : Fin 2 → ℝ) (hs : ∀ i, s i = -1 ∨ s i = 1) :
    roundMatrix (Y * Matrix.diagonal s) = roundMatrix Y * Matrix.diagonal s := by
  ext i j
  simp only [Matrix.mul_diagonal, roundMatrix_apply]
  rw [mul_comm (Y i j), ternary_signed (hs j), mul_comm]

/-- From any actual maximum-energy rounded realization, outer row and column signs give an
actual realization of the positive all-maximum symbol, with the same target singular values. -/
theorem normalize_maximum_spectrum {T Z : M₂} (h : Attainable T Z) (hE : energy Z = 16) :
    ∃ S, OuterOrbit T S ∧ Attainable S (allMaximum (Fin 2)) := by
  obtain ⟨X, Y, hT, hZ⟩ := h
  let u i := ternary (X i 0)
  let v j := ternary (Y 0 j)
  have hz (i j) : Z i j = u i * v j + ternary (X i 1) * ternary (Y 1 j) := by
    rw [← hZ]
    simp [u, v, Matrix.mul_apply, Fin.sum_univ_two]
  have cap (i j) : |Z i j| ≤ 2 := by
    rw [hz]
    calc
      _ ≤ |u i * v j| + |ternary (X i 1) * ternary (Y 1 j)| := abs_add_le _ _
      _ ≤ 2 := by
        dsimp only [u, v]
        linarith only [channel_abs_le_one (X i 0) (Y 0 j), channel_abs_le_one (X i 1) (Y 1 j)]
  have he := saturated_entries cap hE
  have hrep i j : Z i j = 2*(u i * v j) := by
    rw [hz i j]
    exact saturated_sum (channel_abs_le_one _ _) (channel_abs_le_one _ _)
      ((hz i j) ▸ he i j)
  have hs₁ i : u i = -1 ∨ u i = 1 := by
    rcases ternary_mem (X i 0) with h | h | h
    · exact Or.inl h
    · have h₀ := he i 0
      rw [hrep i 0, show u i = 0 from h] at h₀
      norm_num at h₀
    · exact Or.inr h
  have hs₂ j : v j = -1 ∨ v j = 1 := by
    rcases ternary_mem (Y 0 j) with h | h | h
    · exact Or.inl h
    · have h₀ := he 0 j
      rw [hrep 0 j, show v j = 0 from h] at h₀
      norm_num at h₀
    · exact Or.inr h
  refine ⟨Matrix.diagonal u * T * Matrix.diagonal v,
    ⟨signDiagonal u hs₁, signDiagonal v hs₂, by simp [signDiagonal]⟩, ?_⟩
  refine ⟨Matrix.diagonal u * X, Y * Matrix.diagonal v, ?_, ?_⟩
  · rw [← hT]
    simp only [Matrix.mul_assoc]
  · rw [round_left_sign X u hs₁, round_right_sign Y v hs₂, Matrix.mul_assoc,
      ← Matrix.mul_assoc (roundMatrix X), hZ, ← Matrix.mul_assoc]
    ext i j
    simp only [Matrix.mul_diagonal, Matrix.diagonal_mul, hrep, allMaximum, Matrix.of_apply,
      Fintype.card_fin, Nat.cast_ofNat]
    rcases hs₁ i with hi | hi <;> rcases hs₂ j with hj | hj <;> rw [hi, hj] <;> norm_num

/-- The strict cutoff applies to every product with the maximum spectrum (4,0). -/
theorem maximum_spectrum_iff_gap (K : M₂) :
    (∃ T Z, OuterOrbit K T ∧ Attainable T Z ∧ HasSpectrum Z 4 0) ↔
      1 < Real.sqrt (major K) - Real.sqrt (minor K) := by
  constructor
  · rintro ⟨T, Z, horb, hZ, hs⟩
    have hE : energy Z = 16 := by linarith only [hs.2.2.1]
    obtain ⟨S, hS, hmax⟩ := normalize_maximum_spectrum hZ hE
    exact (allMaximum_iff_gap K).mp ⟨S, horb.trans hS, hmax⟩
  · intro h
    obtain ⟨T, hT, hmax⟩ := (allMaximum_iff_gap K).mpr h
    exact ⟨T, _, hT, hmax, allMaximum_spectrum⟩

end GaugeFloors
