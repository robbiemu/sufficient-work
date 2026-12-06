module

public import KVReads.RefineKV.Switching.Rows
public import KVReads.RefineKV.Feedback.Observation
import Mathlib.Tactic

/-! Initial information, the revealing observation, and exact BF16 inputs. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Switching

open Feedback (Coordinate Value pairSign rowIndex ExactBF16)

/-- The fixed layout gives each prompt page 32 rows. The suffix has one row. -/
structure Observation where
  queries : Fin 6 → Coordinate → ℝ
  suffixKey : Coordinate → ℝ
  suffixValue : Value
  keyMean : PageId → Coordinate → ℝ
  valueMean : PageId → Value
  minimum : PageId → Coordinate → ℝ
  maximum : PageId → Coordinate → ℝ
  valueCap : PageId → ℝ

noncomputable def observations (w : Fin 4) : Observation where
  queries := query
  suffixKey := 0
  suffixValue := 0
  keyMean := fun p k => realMean (fun i => key w p i k)
  valueMean := fun p => ∑ i, (32 : ℝ)⁻¹ • rowValue p i
  minimum := fun p k => Finset.univ.inf' Finset.univ_nonempty (fun i => key w p i k)
  maximum := fun p k => Finset.univ.sup' Finset.univ_nonempty (fun i => key w p i k)
  valueCap := fun p => Finset.univ.sup' Finset.univ_nonempty (fun i => ‖rowValue p i‖)

@[simp] theorem value_mean_zero (p : PageId) : (∑ i, (32 : ℝ)⁻¹ • rowValue p i) = 0 := by
  simp only [rowValue, smul_comm (32 : ℝ)⁻¹ (valueCap p)]
  rw [← Finset.smul_sum, Feedback.value_mean_zero, smul_zero]

theorem key_minimum (w : Fin 4) (p : PageId) (k : Coordinate) :
    (observations w).minimum p k = -boxHeight p k := by
  dsimp only [observations]
  apply le_antisymm
  · have h := Finset.inf'_le (fun i => key w p i k) (Finset.mem_univ (rowIndex.symm (0, 1)))
    simpa only [key_first_pair, Feedback.pairSign_one, neg_one_mul] using h
  · exact Finset.le_inf' _ _ (fun i _ => (abs_le.mp (abs_key_le_box w p i k)).1)

theorem key_maximum (w : Fin 4) (p : PageId) (k : Coordinate) :
    (observations w).maximum p k = boxHeight p k := by
  dsimp only [observations]
  apply le_antisymm
  · exact Finset.sup'_le _ _ (fun i _ => (abs_le.mp (abs_key_le_box w p i k)).2)
  · have h := Finset.le_sup' (fun i => key w p i k) (Finset.mem_univ (rowIndex.symm (0, 0)))
    simpa only [key_first_pair, Feedback.pairSign_zero, one_mul] using h

theorem observations_formula (w : Fin 4) :
    observations w = ⟨query, 0, 0, 0, 0, -boxHeight, boxHeight, valueCap⟩ := by
  have hmin : (observations w).minimum = -boxHeight := funext fun p => funext (key_minimum w p)
  have hmax : (observations w).maximum = boxHeight := funext fun p => funext (key_maximum w p)
  simp only [observations] at hmin hmax ⊢
  simp only [hmin, hmax, key_mean_zero, value_mean_zero, norm_rowValue, Finset.sup'_const]
  rfl

theorem global_cap (w : Fin 4) :
    IsGreatest {x : ℝ | x = ‖(observations w).suffixValue‖ ∨ ∃ p i, x = ‖rowValue p i‖} 1 := by
  refine ⟨Or.inr ⟨.inl 0, 0, by simp [valueCap]⟩, ?_⟩
  rintro x (rfl | ⟨p, i, rfl⟩)
  · simp [observations]
  · rw [norm_rowValue]
    exact (valueCap_bounds p).2

theorem observations_eq (w v : Fin 4) : observations w = observations v := by
  rw [observations_formula, observations_formula]

theorem initial_decision_eq {α : Type*} (policy : Observation → α) (w v : Fin 4) :
    policy (observations w) = policy (observations v) := congrArg policy (observations_eq w v)

/-- In the third row of A, the only zero among coordinates 0 through 3 is w. -/
theorem sparse_coordinate (w j : Fin 4) {p : PageId} (hp : p ∈ common) :
    key w p (rowIndex.symm (1, 0)) (j.castLE (by decide)) = 0 ↔ j = w := by
  rcases p with i | p
  · simp [key, pairHeight, boxHeight, j.isLt, Fin.ext_iff]
  · exact (inr_not_mem_common p hp).elim

theorem common_page_reveals {p : PageId} (hp : p ∈ common) :
    Function.Injective (fun w => key w p) := by
  intro w v e
  apply (sparse_coordinate v w hp).mp
  change key w p = key v p at e
  rw [← e]
  exact (sparse_coordinate w w hp).mpr rfl

open KVReads.Moments.Parity (FiniteBF16)

private theorem small_bf16 (z : ℤ) (hz : |z| ≤ 16) : ExactBF16 (z : ℝ) := by
  refine ⟨FiniteBF16.encodeSmall z, ?_⟩
  rw [FiniteBF16.encodeSmall_exact hz, Rat.cast_intCast]

private theorem zero_bf16 : ExactBF16 0 := by
  simpa using small_bf16 0 (by norm_num)

private theorem signed_bf16 {x : ℝ} (hx : ExactBF16 x) (r : Fin 2) :
    ExactBF16 (pairSign r * x) := by
  unfold pairSign
  split
  · simpa using hx
  · obtain ⟨⟨s, e, f⟩, rfl⟩ := hx
    refine ⟨⟨!s, e, f⟩, ?_⟩
    cases s <;> by_cases he : e = 0 <;> simp [FiniteBF16.toRat, he]

theorem query_bf16 (h : Fin 6) (k : Coordinate) : ExactBF16 (query h k) := by
  unfold query queryScale
  split
  · split
    · simpa using small_bf16 8 (by norm_num)
    · simpa using small_bf16 (-8) (by norm_num)
  · exact zero_bf16

theorem key_bf16 (w : Fin 4) (p : PageId) (i : Fin 32) (k : Coordinate) :
    ExactBF16 (key w p i k) := by
  unfold key
  apply signed_bf16
  unfold pairHeight
  split
  · exact zero_bf16
  · rcases p with l | ⟨j, l⟩ | l <;> simp only [boxHeight] <;> split
    · simpa using small_bf16 12 (by norm_num)
    · exact zero_bf16
    · simpa using small_bf16 8 (by norm_num)
    · exact zero_bf16
    · simpa using small_bf16 1 (by norm_num)
    · exact zero_bf16

private theorem valueCap_bf16 (p : PageId) : ExactBF16 (valueCap p) := by
  rcases p with i | i | i
  · simpa [valueCap] using small_bf16 1 (by norm_num)
  · refine ⟨⟨false, 123, 0⟩, ?_⟩
    norm_num [valueCap, FiniteBF16.toRat, Fin.ext_iff]
  · simpa [valueCap] using small_bf16 1 (by norm_num)

theorem rowValue_bf16 (p : PageId) (i : Fin 32) (k : Coordinate) :
    ExactBF16 (rowValue p i k) := by
  simp only [rowValue, Feedback.rowValue, Feedback.valueAxis, PiLp.smul_apply,
    PiLp.single_apply, smul_eq_mul, mul_left_comm (valueCap p)]
  apply signed_bf16
  split
  · simpa using valueCap_bf16 p
  · simpa using zero_bf16

/-- Each original scalar is the exact decoding of a finite BF16 bit pattern. -/
theorem inputs_bf16 (w : Fin 4) :
    (∀ h k, ExactBF16 (query h k)) ∧
      (∀ p i k, ExactBF16 (key w p i k)) ∧
      (∀ p i k, ExactBF16 (rowValue p i k)) ∧
      (∀ k, ExactBF16 ((observations w).suffixKey k) ∧
        ExactBF16 ((observations w).suffixValue k)) :=
  ⟨query_bf16, key_bf16 w, rowValue_bf16, fun _ => ⟨zero_bf16, zero_bf16⟩⟩

end KVReads.RefineKV.Switching
