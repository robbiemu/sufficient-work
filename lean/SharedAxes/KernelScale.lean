module

public import SharedAxes.SelectorLift
public import SharedAxes.Matching

/-! One finite scale makes every unused input row in both tasks fit the ternary range. -/

@[expose] public section

namespace SharedAxes

open Matrix GaugeFloors.Stochastic

variable {m k n a b : ℕ}

private theorem abs_entry_le_sum (W : Matrix (Fin k) (Fin n) ℝ) (t : Fin k) (j : Fin n) :
    |W t j| ≤ entrySum W :=
  (Finset.single_le_sum (f := fun j ↦ |W t j|) (fun _ _ ↦ abs_nonneg _) (Finset.mem_univ j)).trans
    (Finset.single_le_sum (f := fun t ↦ ∑ j, |W t j|)
      (fun _ _ ↦ Finset.sum_nonneg fun _ _ ↦ abs_nonneg _) (Finset.mem_univ t))

private theorem entrySum_nonneg (W : Matrix (Fin k) (Fin n) ℝ) : 0 ≤ entrySum W :=
  Finset.sum_nonneg fun _ _ ↦ Finset.sum_nonneg fun _ _ ↦ abs_nonneg _

private noncomputable def diagonalGauge (s : Fin k → ℝ) (hs : ∀ t, s t ≠ 0) : InnerGauge k :=
  ⟨diagonal s, diagonal (fun t ↦ (s t)⁻¹), by simp [diagonal_mul_diagonal, hs],
    by simp [diagonal_mul_diagonal, hs]⟩

/-- Increase only kernel columns. On a used inner coordinate the target itself supplies the bound. -/
theorem scale_kernel_rows (p : RowSelector (Fin m) (Fin k)) (Y : Matrix (Fin k) (Fin a) ℝ)
    (Z : Matrix (Fin k) (Fin b) ℝ) (hy : UnitEntries (p.matrix ℝ * Y))
    (hz : UnitEntries (p.matrix ℝ * Z)) :
    ∃ S : InnerGauge k, p.matrix ℝ * S.val = p.matrix ℝ ∧
      UnitEntries (S.inv * Y) ∧ UnitEntries (S.inv * Z) := by
  classical
  let c := 1 + entrySum Y + entrySum Z
  have hc : 0 < c := by dsimp [c]; linarith [entrySum_nonneg Y, entrySum_nonneg Z]
  let used (t : Fin k) := ∃ i, p.index i = some t
  let s (t : Fin k) := if used t then 1 else c
  have hs (t : Fin k) : s t ≠ 0 := by by_cases h : used t <;> simp [s, h, hc.ne']
  let S := diagonalGauge s hs
  have bound {n : ℕ} (W : Matrix (Fin k) (Fin n) ℝ) (hW : UnitEntries (p.matrix ℝ * W))
      (hm : entrySum W ≤ c) : UnitEntries (S.inv * W) := by
    intro t j
    change |(diagonal (fun t ↦ (s t)⁻¹) * W) t j| ≤ 1
    rw [diagonal_mul]
    by_cases ht : used t
    · obtain ⟨i, hi⟩ := ht
      have hsel : used t := ⟨i, hi⟩
      simpa [s, hsel, p.matrix_mul, hi] using hW i j
    · rw [show s t = c by simp [s, ht], abs_mul, abs_inv, abs_of_pos hc, ← div_eq_inv_mul]
      exact (div_le_one hc).mpr ((abs_entry_le_sum W t j).trans hm)
  refine ⟨S, ?_, bound Y hy (by dsimp [c]; linarith [entrySum_nonneg Z]),
    bound Z hz (by dsimp [c]; linarith [entrySum_nonneg Y])⟩
  ext i t
  change (p.matrix ℝ * diagonal s) i t = p.matrix ℝ i t
  rw [mul_diagonal]
  by_cases hi : p.index i = some t
  · have hu : used t := ⟨i, hi⟩
    simp [s, hu]
  · simp [RowSelector.matrix, hi]

end SharedAxes
