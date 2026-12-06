module

public import KVReads.RefineKV.Feedback.Rows
public import KVReads.Moments.Parity.Operands
import Mathlib.Tactic

/-! What a reader sees initially, what one common page reveals, and the BF16 operands. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Feedback

/-- Exact-real observations. Page IDs, layout and the 32 rows per page are
fixed. The suffix consists of a single key and value. -/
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
  keyMean := fun p k ↦ realMean (fun i ↦ key w p i k)
  valueMean := fun _ ↦ ∑ i, (32 : ℝ)⁻¹ • rowValue i
  minimum := fun p k ↦ Finset.univ.inf' Finset.univ_nonempty (fun i ↦ key w p i k)
  maximum := fun p k ↦ Finset.univ.sup' Finset.univ_nonempty (fun i ↦ key w p i k)
  valueCap := fun _ ↦ Finset.univ.sup' Finset.univ_nonempty (fun i ↦ ‖rowValue i‖)

@[simp] theorem value_mean_zero : (∑ i, (32 : ℝ)⁻¹ • rowValue i) = 0 := by
  have hs : (∑ i : Fin 32, pairSign (rowIndex i).2) = 0 := by
    simpa using sum_signed_pairs (fun _ ↦ 1)
  rw [← Finset.smul_sum]
  simp only [rowValue, ← Finset.sum_smul, hs, zero_smul, smul_zero]

theorem key_minimum (w : Fin 4) (p : PageId) (k : Coordinate) :
    (observations w).minimum p k = -boxHeight p k := by
  dsimp only [observations]
  apply le_antisymm
  · have h := Finset.inf'_le (fun i ↦ key w p i k) (Finset.mem_univ (rowIndex.symm (0, 1)))
    simpa only [key_first_pair, pairSign_one, neg_one_mul] using h
  · exact Finset.le_inf' _ _ (fun i _ ↦ (abs_le.mp (abs_key_le_box w p i k)).1)

theorem key_maximum (w : Fin 4) (p : PageId) (k : Coordinate) :
    (observations w).maximum p k = boxHeight p k := by
  dsimp only [observations]
  apply le_antisymm
  · exact Finset.sup'_le _ _ (fun i _ ↦ (abs_le.mp (abs_key_le_box w p i k)).2)
  · have h := Finset.le_sup' (fun i ↦ key w p i k) (Finset.mem_univ (rowIndex.symm (0, 0)))
    simpa only [key_first_pair, pairSign_zero, one_mul] using h

/-- Centroids vanish, the first pair attains both box endpoints, and the
norm cap of each page (also the global cap) is one. -/
theorem observations_formula (w : Fin 4) :
    observations w = ⟨query, 0, 0, 0, 0, -boxHeight, boxHeight, fun _ ↦ 1⟩ := by
  have hmin : (observations w).minimum = -boxHeight := funext fun p ↦ funext (key_minimum w p)
  have hmax : (observations w).maximum = boxHeight := funext fun p ↦ funext (key_maximum w p)
  simp only [observations] at hmin hmax ⊢
  simp only [hmin, hmax, key_mean_zero, value_mean_zero, norm_rowValue, Finset.sup'_const]
  rfl

theorem observations_eq (w v : Fin 4) : observations w = observations v := by
  rw [observations_formula, observations_formula]

/-- In particular, choosing a permutation from the observations at a fixed
random seed gives a common order in every cache. -/
theorem initial_decision_eq {α : Type*} (policy : Observation → α) (w v : Fin 4) :
    policy (observations w) = policy (observations v) := congrArg policy (observations_eq w v)

/-- In the third row of A, the only zero among coordinates 0 through 3 is w. -/
theorem sparse_coordinate (w j : Fin 4) {p : PageId} (hp : p ∈ common) :
    key w p (rowIndex.symm (1, 0)) (j.castLE (by decide)) = 0 ↔ j = w := by
  rcases p with i | ⟨k, i⟩
  · simp [key, pairHeight, boxHeight, j.isLt, Fin.ext_iff]
  · exact (inr_not_mem_common k i hp).elim

theorem common_page_reveals {p : PageId} (hp : p ∈ common) :
    Function.Injective (fun w ↦ key w p) := by
  intro w v e
  apply (sparse_coordinate v w hp).mp
  change key w p = key v p at e
  rw [← e]
  exact (sparse_coordinate w w hp).mpr rfl

open KVReads.Moments.Parity (FiniteBF16)

/-- An original coordinate is the exact decoding of a finite BF16 bit pattern. -/
def ExactBF16 (x : ℝ) : Prop := ∃ y : FiniteBF16, (y.toRat : ℝ) = x

namespace ExactBF16

private theorem zero : ExactBF16 0 := by
  refine ⟨⟨false, 0, 0⟩, ?_⟩
  norm_num [FiniteBF16.toRat]

private theorem one : ExactBF16 1 := by
  refine ⟨⟨false, 127, 0⟩, ?_⟩
  norm_num [FiniteBF16.toRat, Fin.ext_iff]

private theorem eight : ExactBF16 8 := by
  refine ⟨⟨false, 130, 0⟩, ?_⟩
  norm_num [FiniteBF16.toRat, Fin.ext_iff]

private theorem nine_halves : ExactBF16 (9 / 2) := by
  refine ⟨⟨false, 129, 16⟩, ?_⟩
  norm_num [FiniteBF16.toRat, Fin.ext_iff]

private theorem scale (h : Fin 6) : ExactBF16 (queryScale h) := by
  refine ⟨⟨false, 129, ⟨121 + h.val, by omega⟩⟩, ?_⟩
  norm_num [FiniteBF16.toRat, Fin.ext_iff, queryScale]
  ring

private theorem neg {x : ℝ} (hx : ExactBF16 x) : ExactBF16 (-x) := by
  obtain ⟨⟨s, e, f⟩, rfl⟩ := hx
  refine ⟨⟨!s, e, f⟩, ?_⟩
  cases s <;> by_cases he : e = 0 <;> simp [FiniteBF16.toRat, he]

private theorem signed {x : ℝ} (hx : ExactBF16 x) (r : Fin 2) :
    ExactBF16 (pairSign r * x) := by
  unfold pairSign
  split
  · simpa using hx
  · simpa using hx.neg

end ExactBF16

theorem query_bf16 (h : Fin 6) (k : Coordinate) : ExactBF16 (query h k) := by
  unfold query
  split
  · exact ExactBF16.scale h
  · exact ExactBF16.zero

theorem key_bf16 (w : Fin 4) (p : PageId) (i : Fin 32) (k : Coordinate) :
    ExactBF16 (key w p i k) := by
  unfold key
  apply ExactBF16.signed
  unfold pairHeight
  split
  · exact ExactBF16.zero
  · rcases p with l | ⟨j, l⟩ <;> simp only [boxHeight] <;> split
    · exact ExactBF16.eight
    · exact ExactBF16.zero
    · exact ExactBF16.nine_halves
    · exact ExactBF16.zero

theorem rowValue_bf16 (i : Fin 32) (k : Coordinate) : ExactBF16 (rowValue i k) := by
  simp only [rowValue, valueAxis, PiLp.smul_apply, PiLp.single_apply, smul_eq_mul]
  apply ExactBF16.signed
  split
  · exact ExactBF16.one
  · exact ExactBF16.zero

/-- All original key, value and query coordinates, including the exact suffix. -/
theorem inputs_bf16 (w : Fin 4) :
    (∀ h k, ExactBF16 (query h k)) ∧
      (∀ p i k, ExactBF16 (key w p i k)) ∧
      (∀ i k, ExactBF16 (rowValue i k)) ∧
      (∀ k, ExactBF16 ((observations w).suffixKey k) ∧
        ExactBF16 ((observations w).suffixValue k)) :=
  ⟨query_bf16, key_bf16 w, rowValue_bf16, fun _ ↦ ⟨ExactBF16.zero, ExactBF16.zero⟩⟩

end KVReads.RefineKV.Feedback
