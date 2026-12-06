module

public import KVReads.RefineKV.Feedback.Layout
public import KVReads.RefineKV.CenteredLogits
public import Mathlib.Analysis.InnerProductSpace.PiL2
public import Mathlib.Logic.Equiv.Fin.Basic
import Mathlib.Tactic

/-! The attention operands and initially visible summaries for the quartet. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Feedback

abbrev Coordinate := Fin 128
abbrev Value := EuclideanSpace ℝ Coordinate

/-- Pair number and the sign within that pair, in the manuscript's row order. -/
def rowIndex : Fin 32 ≃ Fin 16 × Fin 2 :=
  (finProdFinEquiv (m := 16) (n := 2)).symm

theorem sum_rows {X : Type*} [AddCommMonoid X] (f : Fin 16 × Fin 2 → X) :
    (∑ i : Fin 32, f (rowIndex i)) = ∑ j : Fin 16, ∑ r : Fin 2, f (j, r) := by
  rw [← Fintype.sum_prod_type]
  exact Fintype.sum_equiv rowIndex _ _ (fun _ ↦ rfl)

noncomputable def pairSign (r : Fin 2) : ℝ := if r = 0 then 1 else -1

@[simp] theorem pairSign_zero : pairSign 0 = 1 := by simp [pairSign]

@[simp] theorem pairSign_one : pairSign 1 = -1 := by
  simp [pairSign]

@[simp] theorem abs_pairSign (r : Fin 2) : |pairSign r| = 1 := by
  unfold pairSign
  split <;> norm_num

theorem sum_signed_pairs (f : Fin 16 → ℝ) :
    (∑ i : Fin 32, pairSign (rowIndex i).2 * f (rowIndex i).1) = 0 := by
  rw [sum_rows (fun jr ↦ pairSign jr.2 * f jr.1)]
  apply Finset.sum_eq_zero
  intro j _
  simp [Fin.sum_univ_two]

/-- Coordinate half-width of the key box, independent of the hidden world. -/
noncomputable def boxHeight (p : PageId) (k : Coordinate) : ℝ :=
  match p with
  | .inl _ => if k.val < 4 then 8 else 0
  | .inr (j, _) => if k.val = j.val then 9/2 else 0

theorem boxHeight_nonneg (p : PageId) (k : Coordinate) : 0 ≤ boxHeight p k := by
  cases p <;> simp only [boxHeight] <;> split <;> norm_num

/-- After the first signed pair, the light coordinate in A has zero keys. -/
noncomputable def pairHeight (w : Fin 4) (p : PageId) (j : Fin 16) (k : Coordinate) : ℝ :=
  if p ∈ common ∧ k.val = w.val ∧ j ≠ 0 then 0 else boxHeight p k

theorem pairHeight_nonneg (w : Fin 4) (p : PageId) (j : Fin 16) (k : Coordinate) :
    0 ≤ pairHeight w p j k := by
  unfold pairHeight
  split
  · exact le_rfl
  · exact boxHeight_nonneg p k

theorem pairHeight_le_boxHeight (w : Fin 4) (p : PageId) (j : Fin 16) (k : Coordinate) :
    pairHeight w p j k ≤ boxHeight p k := by
  unfold pairHeight
  split
  · exact boxHeight_nonneg p k
  · exact le_rfl

noncomputable def key (w : Fin 4) (p : PageId) (i : Fin 32) (k : Coordinate) : ℝ :=
  pairSign (rowIndex i).2 * pairHeight w p (rowIndex i).1 k

@[simp] theorem key_first_pair (w : Fin 4) (p : PageId) (r : Fin 2) (k : Coordinate) :
    key w p (rowIndex.symm (0, r)) k = pairSign r * boxHeight p k := by
  simp [key, pairHeight]

theorem abs_key_le_box (w : Fin 4) (p : PageId) (i : Fin 32) (k : Coordinate) :
    |key w p i k| ≤ boxHeight p k := by
  rw [key, abs_mul, abs_pairSign, one_mul, abs_of_nonneg (pairHeight_nonneg w p _ k)]
  exact pairHeight_le_boxHeight w p _ k

@[simp] theorem key_mean_zero (w : Fin 4) (p : PageId) (k : Coordinate) :
    realMean (fun i ↦ key w p i k) = 0 := by
  rw [realMean]
  change (∑ i : Fin 32, pairSign (rowIndex i).2 * pairHeight w p (rowIndex i).1 k) /
    (Fintype.card (Fin 32) : ℝ) = 0
  rw [sum_signed_pairs (fun j ↦ pairHeight w p j k)]
  exact zero_div _

def headCoordinate (h : Fin 6) : Coordinate := (blockOf h).castLE (by decide)

noncomputable def queryScale (h : Fin 6) : ℝ := (249 + (h.val : ℝ)) / 32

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

/-- Place the alternating scalar values on the first Euclidean coordinate. -/
noncomputable def valueAxis : Value := PiLp.single 2 0 (1 : ℝ)

noncomputable def rowValue (i : Fin 32) : Value := pairSign (rowIndex i).2 • valueAxis

@[simp] theorem norm_rowValue (i : Fin 32) : ‖rowValue i‖ = 1 := by
  simp [rowValue, valueAxis, norm_smul, Real.norm_eq_abs, PiLp.norm_single]

end KVReads.RefineKV.Feedback
