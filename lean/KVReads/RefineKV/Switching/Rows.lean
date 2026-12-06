module

public import KVReads.RefineKV.Switching.Layout
public import KVReads.RefineKV.Feedback.Rows
import Mathlib.Tactic

/-! The signed queries, keys, and Euclidean values of the four switching caches. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Switching

open Feedback (Coordinate Value headCoordinate pairSign rowIndex sum_signed_pairs)

/-- Key half-widths in the 128 coordinates. -/
noncomputable def boxHeight (p : PageId) (k : Coordinate) : ℝ :=
  match p with
  | .inl _ => if k.val < 4 then 12 else 0
  | .inr (.inl (j, _)) => if k.val = j.val then 8 else 0
  | .inr (.inr _) => if k.val < 4 then 1 else 0

theorem boxHeight_nonneg (p : PageId) (k : Coordinate) : 0 ≤ boxHeight p k := by
  rcases p with i | ⟨j, i⟩ | i <;> simp only [boxHeight] <;> split <;> norm_num

/-- The first pair of A attains both extrema. Later pairs vanish on coordinate w. -/
noncomputable def pairHeight (w : Fin 4) (p : PageId) (j : Fin 16) (k : Coordinate) : ℝ :=
  if p ∈ common ∧ k.val = w.val ∧ j ≠ 0 then 0 else boxHeight p k

noncomputable def key (w : Fin 4) (p : PageId) (i : Fin 32) (k : Coordinate) : ℝ :=
  pairSign (rowIndex i).2 * pairHeight w p (rowIndex i).1 k

@[simp] theorem key_first_pair (w : Fin 4) (p : PageId) (r : Fin 2) (k : Coordinate) :
    key w p (rowIndex.symm (0, r)) k = pairSign r * boxHeight p k := by
  simp [key, pairHeight]

theorem abs_key_le_box (w : Fin 4) (p : PageId) (i : Fin 32) (k : Coordinate) :
    |key w p i k| ≤ boxHeight p k := by
  rw [key, abs_mul, Feedback.abs_pairSign, one_mul, pairHeight]
  split
  · simpa using boxHeight_nonneg p k
  · rw [abs_of_nonneg (boxHeight_nonneg p k)]

@[simp] theorem key_mean_zero (w : Fin 4) (p : PageId) (k : Coordinate) :
    realMean (fun i ↦ key w p i k) = 0 := by
  simp only [realMean, key, sum_signed_pairs (fun j ↦ pairHeight w p j k), zero_div]

noncomputable def queryScale (h : Fin 6) : ℝ := if h.val < 4 then 8 else -8

@[simp] theorem abs_queryScale (h : Fin 6) : |queryScale h| = 8 := by
  unfold queryScale
  split <;> norm_num

noncomputable def query (h : Fin 6) (k : Coordinate) : ℝ :=
  if k = headCoordinate h then queryScale h else 0

noncomputable def queryLogit (h : Fin 6) (k : Coordinate → ℝ) : ℝ :=
  (∑ i, query h i * k i) / Real.sqrt 128

theorem queryLogit_eq (h : Fin 6) (k : Coordinate → ℝ) :
    queryLogit h k = queryScale h * k (headCoordinate h) / Real.sqrt 128 := by
  simp only [queryLogit, query, ite_mul, zero_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]

noncomputable def rowLogit (w : Fin 4) (p : PageId) (h : Fin 6) (i : Fin 32) : ℝ :=
  queryLogit h (key w p i)

theorem rowLogit_eq (w : Fin 4) (p : PageId) (h : Fin 6) (i : Fin 32) :
    rowLogit w p h i = pairSign (rowIndex i).2 *
      (queryScale h * pairHeight w p (rowIndex i).1 (headCoordinate h) / Real.sqrt 128) := by
  rw [rowLogit, queryLogit_eq, key]
  ring

@[simp] theorem rowLogit_mean_zero (w : Fin 4) (p : PageId) (h : Fin 6) :
    realMean (rowLogit w p h) = 0 := by
  simp only [realMean, rowLogit_eq]
  rw [sum_signed_pairs (fun j ↦ queryScale h * pairHeight w p j (headCoordinate h) / Real.sqrt 128)]
  exact zero_div _

/-- Alternating values have magnitude 1/16 on B pages and one elsewhere. -/
noncomputable def valueCap : PageId → ℝ
  | .inl _ => 1
  | .inr (.inl _) => 1 / 16
  | .inr (.inr _) => 1

theorem valueCap_bounds (p : PageId) : 0 < valueCap p ∧ valueCap p ≤ 1 := by
  rcases p with i | i | i <;> norm_num [valueCap]

noncomputable def rowValue (p : PageId) (i : Fin 32) : Value :=
  valueCap p • Feedback.rowValue i

@[simp] theorem norm_rowValue (p : PageId) (i : Fin 32) : ‖rowValue p i‖ = valueCap p := by
  rw [rowValue, norm_smul, Feedback.norm_rowValue, mul_one, Real.norm_eq_abs,
    abs_of_pos (valueCap_bounds p).1]

end KVReads.RefineKV.Switching
