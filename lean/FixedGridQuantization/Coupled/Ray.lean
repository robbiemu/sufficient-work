module

public import FixedGridQuantization.Coupled.Box
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-! Exact distortion beyond the decoded endpoint on the symmetric ray. -/

@[expose] public section

namespace FixedGridQuantization.Coupled

private theorem swapped_columns {Z : Mat₂} (h : ProductAlphabet (k := Fin 2) Z) :
    ProductAlphabet (k := Fin 2) (Z.submatrix id Fin.rev) := by
  obtain ⟨U, V, hU, hV, rfl⟩ := h
  exact ⟨U, V.submatrix id Fin.rev, hU, fun i j ↦ hV i (Fin.rev j), rfl⟩

/-- The symmetric restriction when both off-diagonals saturate follows by swapping output columns. -/
theorem saturated_offdiagonals {Z : Mat₂} (h : ProductAlphabet (k := Fin 2) Z)
    (hb : Z 0 1 = 2) (hc : Z 1 0 = 2) :
    Z 0 0 = Z 1 1 ∧ (Z 0 0 = -2 ∨ Z 0 0 = 0 ∨ Z 0 0 = 2) := by
  exact saturated_diagonals (swapped_columns h) hb hc

private theorem ray_sector {M : ℝ} (h : 2 < M) : Sector M 2 2 M :=
  ⟨by norm_num, by norm_num, h, h, h, h⟩

theorem ray_cell {M : ℝ} (h : 2 < M) :
    Attainable (!![M, 2; 2, M] : Mat₂) (allMaximum (Fin 2)) ↔ M < 17/4 := by
  rw [allMaximum_iff_gamma (ray_sector h), gamma_strict_test (ray_sector h)]
  constructor
  · rintro ⟨_, hs⟩
    nlinarith only [hs]
  · intro hh
    constructor <;> nlinarith only [hh]

private theorem ray_nearest {M z : ℝ} (hm : 2 ≤ M) (hz : FiveLevel z) :
    (M-2)^2 ≤ (M-z)^2 := by
  rcases hz with rfl | rfl | rfl | rfl | rfl <;> linarith

private theorem ray_drop {M z : ℝ} (hm : 2 ≤ M) (hz : FiveLevel z) (hne : z ≠ 2) :
    (M-2)^2 + (2*M-3) ≤ (M-z)^2 := by
  rcases hz with rfl | rfl | rfl | rfl | rfl <;> first | contradiction | linarith

private theorem ray_other_bound {M : ℝ} (hm : 2 < M) {Z : Mat₂}
    (hZ : ProductAlphabet (k := Fin 2) Z) (hne : Z ≠ allMaximum (Fin 2)) :
    2*(M-2)^2 + min 8 (2*M-2) ≤ matrixLoss (!![M, 2; 2, M] : Mat₂) Z := by
  rw [loss_two_entries]
  have ha := ray_nearest hm.le (alphabet_entry hZ 0 0)
  have hd := ray_nearest hm.le (alphabet_entry hZ 1 1)
  have hb := sq_nonneg (2-Z 0 1)
  have hc := sq_nonneg (2-Z 1 0)
  have hfull : ¬ (Z 0 0 = 2 ∧ Z 0 1 = 2 ∧ Z 1 0 = 2 ∧ Z 1 1 = 2) := by
    rintro ⟨ea, eb, ec, ed⟩
    apply hne
    rw [← eta_two Z, maximum_two, ea, eb, ec, ed]
  by_cases diag : Z 0 0 = 2 ∧ Z 1 1 = 2
  · obtain ⟨ebc, e⟩ := saturated_diagonals hZ diag.1 diag.2
    rw [diag.1, diag.2, ← ebc]
    rcases e with he | he | he
    · rw [he]; linarith only [min_le_left (8:ℝ) (2*M-2)]
    · rw [he]; linarith only [min_le_left (8:ℝ) (2*M-2)]
    · exact (hfull ⟨diag.1, he, ebc.symm.trans he, diag.2⟩).elim
  by_cases off : Z 0 1 = 2 ∧ Z 1 0 = 2
  · obtain ⟨ead, e⟩ := saturated_offdiagonals hZ off.1 off.2
    rw [off.1, off.2, ← ead]
    rcases e with he | he | he
    · rw [he]; linarith only [min_le_left (8:ℝ) (2*M-2), hm]
    · rw [he]; linarith only [min_le_left (8:ℝ) (2*M-2), hm]
    · exact (hfull ⟨he, off.1, off.2, ead.symm.trans he⟩).elim
  have dh : 2*(M-2)^2 + (2*M-3) ≤ (M-Z 0 0)^2 + (M-Z 1 1)^2 := by
    by_cases ea : Z 0 0 = 2
    · have ed : Z 1 1 ≠ 2 := fun e ↦ diag ⟨ea,e⟩
      linarith only [ha, ray_drop hm.le (alphabet_entry hZ 1 1) ed]
    · linarith only [hd, ray_drop hm.le (alphabet_entry hZ 0 0) ea]
  have oh : 1 ≤ (2-Z 0 1)^2 + (2-Z 1 0)^2 := by
    by_cases eb : Z 0 1 = 2
    · have ec : Z 1 0 ≠ 2 := fun e ↦ off ⟨eb,e⟩
      linarith only [hb, ray_drop (M := (2:ℝ)) le_rfl (alphabet_entry hZ 1 0) ec]
    · linarith only [hc, ray_drop (M := (2:ℝ)) le_rfl (alphabet_entry hZ 0 1) eb]
  linarith only [dh, oh, min_le_right (8:ℝ) (2*M-2)]

private theorem middle_ray_chart {M : ℝ} (hlo : 17/4 ≤ M) (hhi : M ≤ 5) :
    Attainable (!![M, 2; 2, M] : Mat₂) !![2, 2; 1, 1] := by
  refine ⟨!![1, 1; 7/2, 0], !![4/7, 2*M/7; M-4/7, 2-2*M/7], ?_, ?_⟩
  · rw [mul_two]
    ext i j
    fin_cases i <;> fin_cases j <;> simp
    ring
  · have hy₁ := (ternary_eq_one_iff (2*M/7)).2 (by linarith)
    have hy₂ := (ternary_eq_one_iff (M-4/7)).2 (by linarith)
    have hy₃ := (ternary_eq_one_iff (2-2*M/7)).2 (by linarith)
    rw [round_two, round_two, hy₁, hy₂, hy₃, mul_two]
    norm_num [ternary]

private theorem final_ray_chart {M : ℝ} (hlo : 5 ≤ M) :
    Attainable (!![M, 2; 2, M] : Mat₂) !![2, 0; 0, 2] := by
  refine ⟨!![1, 1; 1, -1], !![(M+2)/2, (M+2)/2; (M-2)/2, (2-M)/2], ?_, ?_⟩
  · rw [mul_two]
    ext i j
    fin_cases i <;> fin_cases j <;> simp <;> ring
  · have hy₀ := (ternary_eq_one_iff ((M+2)/2)).2 (by linarith)
    have hy₂ := (ternary_eq_one_iff ((M-2)/2)).2 (by linarith)
    have hy₃ := (ternary_eq_neg_one_iff ((2-M)/2)).2 (by linarith)
    rw [round_two, round_two, hy₀, hy₂, hy₃, mul_two]
    norm_num [ternary]

/-- All three branches, with the tied point 17/4 on the middle branch and both
upper witnesses giving the same error at 5. -/
theorem saturated_ray {M : ℝ} (hm : 2 < M) :
    let K : Mat₂ := !![M, 2; 2, M]
    IsLeast (alphabetLosses K) (2*(M-2)^2) ∧
    IsLeast (attainableLosses K)
      (2*(M-2)^2 + if M < 17/4 then 0 else if M ≤ 5 then 2*M-2 else 8) := by
  let K : Mat₂ := !![M, 2; 2, M]
  have base : matrixLoss K (allMaximum (Fin 2)) = 2*(M-2)^2 := by
    dsimp only [K]
    rw [fullLoss_eq, fullLoss]
    ring
  have low (Z : Mat₂) (hZ : ProductAlphabet (k := Fin 2) Z) : 2*(M-2)^2 ≤ matrixLoss K Z := by
    dsimp only [K]
    rw [loss_two_entries]
    linarith only [ray_nearest hm.le (alphabet_entry hZ 0 0), ray_nearest hm.le (alphabet_entry hZ 1 1),
      sq_nonneg (2-Z 0 1), sq_nonneg (2-Z 1 0)]
  constructor
  · exact ⟨⟨_, allMaximum_alphabet, base⟩, fun _ ⟨Z,hZ,he⟩ ↦ he ▸ low Z hZ⟩
  · by_cases h₁ : M < 17/4
    · rw [ite_eq_left h₁, add_zero]
      exact ⟨⟨_, (ray_cell hm).2 h₁, base⟩, fun _ ⟨Z,hZ,he⟩ ↦ he ▸ low Z (attainable_mem_alphabet hZ)⟩
    · rw [ite_eq_right h₁]
      have other (Z : Mat₂) (hZ : Attainable K Z) :
          2*(M-2)^2 + min 8 (2*M-2) ≤ matrixLoss K Z := by
        apply ray_other_bound hm (attainable_mem_alphabet hZ)
        rintro rfl
        exact h₁ ((ray_cell hm).1 hZ)
      by_cases h₂ : M ≤ 5
      · rw [ite_eq_left h₂]
        refine ⟨⟨_, middle_ray_chart (le_of_not_gt h₁) h₂, ?_⟩, ?_⟩
        · rw [loss_two]
          ring
        · rintro _ ⟨Z,hZ,rfl⟩
          simpa only [min_eq_right (by linarith : 2*M-2 ≤ 8)] using other Z hZ
      · rw [ite_eq_right h₂]
        refine ⟨⟨_, final_ray_chart (le_of_not_ge h₂), ?_⟩, ?_⟩
        · rw [loss_two]
          ring
        · rintro _ ⟨Z,hZ,rfl⟩
          simpa only [min_eq_left (by linarith : 8 ≤ 2*M-2)] using other Z hZ

end FixedGridQuantization.Coupled
