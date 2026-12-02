module

public import GaugeFloors.RunnerUp3.Witness
public import FixedGridQuantization.Channels
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Exact reachability of the canonical aligned representative and its positive
block obstruction. -/

@[expose] public section

namespace GaugeFloors

open FixedGridQuantization
open scoped BigOperators

private theorem runner_block_pos {K : M₃} (h : Attainable K runnerCode) :
    ∃ (X : Matrix (Fin 2) (Fin 3) ℝ) (Y : Matrix (Fin 3) (Fin 2) ℝ),
      (∀ i j, 1/2 < X i j) ∧ (∀ j l, 1/2 < Y j l) ∧
        ∀ i l, (X*Y) i l = K i.castSucc l.castSucc := by
  obtain ⟨U,V,hUV,hround⟩ := h
  have hsat (i l : Fin 2) : (roundMatrix U * roundMatrix V) i.castSucc l.castSucc =
      (Fintype.card (Fin 3) : ℝ) := by
    rw [hround]
    fin_cases i <;> fin_cases l <;> norm_num [runnerCode]
  have hp (i : Fin 2) (j : Fin 3) (l : Fin 2) :
      ternary (U i.castSucc j)*ternary (V j l.castSucc) = 1 :=
    roundedChannel_unit_of_saturated_entry i.castSucc j l.castSucc (hsat i l)
  let s (j : Fin 3) := ternary (U 0 j)
  have hs (j) : s j = -1 ∨ s j = 1 := by
    rcases ternary_mem (U 0 j) with h | h | h
    · exact Or.inl h
    · have hz : ternary (U 0 j)*ternary (V j 0) = 1 := hp 0 j 0
      simp [h] at hz
    · exact Or.inr h
  have hs2 (j) : s j*s j=1 := by
    rcases hs j with h | h <;> norm_num [h]
  have hV (j : Fin 3) (l : Fin 2) : ternary (V j l.castSucc) = s j := by
    have hz : s j*ternary (V j l.castSucc)=1 := hp 0 j l
    calc
      _ = (s j*s j)*ternary (V j l.castSucc) := by rw [hs2, one_mul]
      _ = _ := by rw [mul_assoc, hz, mul_one]
  have hU (i : Fin 2) (j : Fin 3) : ternary (U i.castSucc j) = s j := by
    have hz := hp i j 0
    rw [hV] at hz
    calc
      _ = ternary (U i.castSucc j)*(s j*s j) := by rw [hs2, mul_one]
      _ = _ := by rw [← mul_assoc, hz, one_mul]
  have hsx (x e : ℝ) (he : e = -1 ∨ e = 1) (hx : ternary x = e) :
      1/2 < e*x := by
    rcases he with rfl | rfl
    · linarith [(ternary_eq_neg_one_iff x).1 hx]
    · simpa using (ternary_eq_one_iff x).1 hx
  let X : Matrix (Fin 2) (Fin 3) ℝ := Matrix.of fun i j ↦ s j*U i.castSucc j
  let Y : Matrix (Fin 3) (Fin 2) ℝ := Matrix.of fun j l ↦ s j*V j l.castSucc
  refine ⟨X,Y,fun i j ↦ hsx _ _ (hs j) (hU i j),fun j l ↦ hsx _ _ (hs j) (hV j l),?_⟩
  intro i l
  rw [← hUV,Matrix.mul_apply,Matrix.mul_apply]
  apply Finset.sum_congr rfl
  intro j _
  change (s j*U i.castSucc j)*(s j*V j l.castSucc) = _
  calc
    _ = (s j*s j)*(U i.castSucc j*V j l.castSucc) := by ring
    _ = _ := by rw [hs2,one_mul]

/-- Strict half-unit cells exclude the canonical form when the aligned diagonal
offset reaches the cutoff. -/
theorem runner3_canonical_exclusion {δ : ℝ} (hc : runnerCutoff ≤ δ) :
    ¬ Attainable (runnerTarget δ) runnerCode := by
  intro h
  obtain ⟨X,Y,hX,hY,hM⟩ := runner_block_pos h
  have h01 : (X*Y) 0 1 ≤ runnerC := by rw [hM]; rfl
  have h10 : (X*Y) 1 0 ≤ runnerC := by rw [hM]; rfl
  obtain ⟨i,hi⟩ := positive_block_diagonal_strict X Y runnerC hX hY h01 h10
  have hd : (X*Y) i i = δ+runnerC := by
    rw [hM]
    fin_cases i <;> rfl
  rw [hd] at hi
  have he : (Fintype.card (Fin 3) : ℝ) = 3 := by norm_num
  rw [he] at hi
  exact (not_lt_of_ge hc) (by unfold runnerCutoff; linarith)

theorem runner3_canonical_iff {δ : ℝ} (hδ : 6 ≤ δ) :
    Attainable (runnerTarget δ) runnerCode ↔ δ < runnerCutoff := by
  refine ⟨fun h ↦ lt_of_not_ge (fun he ↦ runner3_canonical_exclusion he h), runner3_canonical_attainment hδ⟩

theorem runner3_canonical_loss (δ : ℝ) :
    matrixLoss (runnerTarget δ) runnerCode = 3*δ^2+49-9*√17 := by
  have hc : runnerC = 9/4+3/4*runnerE := by unfold runnerC runnerE; ring
  have hs : (√17 : ℝ)^2 = 17 := Real.sq_sqrt (by norm_num)
  have hne : (√17 : ℝ) ≠ 0 := (Real.sqrt_pos.mpr (by norm_num)).ne'
  have he : 17*runnerE = 9*√17 := by
    unfold runnerE
    rw [← mul_div_assoc]
    apply (div_eq_iff hne).2
    nlinarith only [hs]
  have he2 : runnerE^2 = 81/17 := by
    unfold runnerE
    rw [div_pow,hs]
    norm_num
  simp [matrixLoss,runnerTarget,runnerCode,Fin.sum_univ_three,hc]
  nlinarith only [he,he2]

/-- A quarter-unit entrywise neighborhood of the canonical representative at
offset 16 still excludes the saturated runner-up block. -/
theorem runner3_canonical_exclusion_near16 (K : M₃)
    (hnear : ∀ i j, |K i j-(runnerTarget 16) i j| ≤ 1/4) :
    ¬ Attainable K runnerCode := by
  intro h
  obtain ⟨X,Y,hX,hY,hM⟩ := runner_block_pos h
  have hc := runner_constants.2.1
  have hlo := runner_constants.1
  have h01 : (X*Y) 0 1 ≤ 17/4 := by
    rw [hM]
    have hp := (abs_le.mp (hnear 0 1)).2
    change K 0 1-runnerC ≤ 1/4 at hp
    change K 0 1 ≤ 17/4
    linarith
  have h10 : (X*Y) 1 0 ≤ 17/4 := by
    rw [hM]
    have hp := (abs_le.mp (hnear 1 0)).2
    change K 1 0-runnerC ≤ 1/4 at hp
    change K 1 0 ≤ 17/4
    linarith
  obtain ⟨i,hi⟩ := positive_block_diagonal_strict X Y (17/4) hX hY h01 h10
  have hd : 18 < (X*Y) i i := by
    rw [hM]
    have hp := (abs_le.mp (hnear i.castSucc i.castSucc)).1
    have he : runnerTarget 16 i.castSucc i.castSucc = 16+runnerC := by fin_cases i <;> rfl
    rw [he] at hp
    linarith
  norm_num at hi
  linarith

end GaugeFloors
