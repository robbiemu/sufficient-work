module

public import ProbeLimits.Coverage.Geometry.Rows
public import ProbeLimits.Exchange.Numerators
import Mathlib.Order.Preorder.Finite

/-! The projected cosine orders IDs by their printed number. The full cosine
exchanges just numbers 16 and 17. Both orders are strict. -/

@[expose] public section

noncomputable section

namespace ProbeLimits.Coverage.Geometry

open Finset Neighbors FullPanels
open scoped InnerProductSpace

abbrev printed : Ranking 16 48 := finSumFinEquiv
abbrev permuted : Ranking 16 48 := printed.trans (Equiv.swap (15 : Fin 64) 16)

theorem printed_number (i : Id) : number i = (printed i).val + 1 := by
  rcases i with i | i
  · rfl
  · change 17 + i.val = 16 + i.val + 1
    omega

abbrev headVec (i : Id) : Two := !₂[x i, y i]

private theorem head_norm_bounds (i : Id) : R - 1 ≤ ‖headVec i‖ ∧ ‖headVec i‖ ≤ R := by
  have hs : ‖headVec i‖^2 = x i^2 + y i^2 := norm_two_sq _
  have hx := (x_bounds i).1
  have xpos : 0 ≤ x i := Real.sqrt_nonneg _
  have hxnorm : x i ≤ ‖headVec i‖ :=
    (sq_le_sq₀ xpos (norm_nonneg _)).mp (by linarith only [hs, sq_nonneg (y i)])
  constructor
  · linarith
  · apply (sq_le_sq₀ (norm_nonneg _) (by norm_num [R])).mp
    linarith only [hs, x_sq i, sq_nonneg (a i), sq_nonneg (b i), sq_nonneg (z i)]

private theorem head_norm_pos (i : Id) : 0 < ‖headVec i‖ := by
  apply lt_of_lt_of_le _ (head_norm_bounds i).1
  norm_num [R]

theorem query_ne : queryVec ≠ 0 := by
  intro h
  have e := congrArg (fun v : Five ↦ v 1) h
  norm_num [queryVec] at e

theorem project_query_norm : ‖project readout queryVec‖ = 1 := by
  rw [project_query]
  apply (sq_eq_sq₀ (norm_nonneg _) zero_le_one).mp
  rw [norm_two_sq]
  norm_num

theorem panel_valid (s : Signs) : (instancePanel s).Valid readout := by
  refine ⟨query_ne, norm_pos_iff.mp ?_, fun i ↦ ⟨norm_pos_iff.mp ?_, norm_pos_iff.mp ?_⟩⟩
  · change 0 < ‖project readout queryVec‖
    rw [project_query_norm]
    norm_num
  · rw [equal_length]
    norm_num [R]
  · rw [project_candidate]
    exact head_norm_pos i

def projectedScore (s : Signs) (i : Id) : ℝ :=
  cosine (project readout queryVec) (project readout ((instancePanel s).rows i))

theorem projected_score (s : Signs) (i : Id) : projectedScore s i = y i / ‖headVec i‖ := by
  rw [projectedScore, cosine, project_query_norm, one_mul, project_query, project_candidate,
    PiLp.inner_apply, Fin.sum_univ_two]
  simp

theorem projected_strict (s : Signs) {i j : Id} (lt : number i < number j) :
    projectedScore s j < projectedScore s i := by
  have d : (number i : ℝ) + 1 ≤ number j := by exact_mod_cast lt
  have gap : y j + 1/1000000000 ≤ y i := by unfold y; linarith
  rw [projected_score, projected_score, div_lt_div_iff₀ (head_norm_pos j) (head_norm_pos i)]
  calc
    _ ≤ y j * R := mul_le_mul_of_nonneg_left (head_norm_bounds i).2 (y_bounds j).1.le
    _ < y i * (R-1) := by unfold R; linarith only [gap, (y_bounds i).2]
    _ ≤ _ := mul_le_mul_of_nonneg_left (head_norm_bounds j).1 (y_bounds i).1.le

def fullNumerator (i : Id) : ℕ := 65 - number i + (if i ∈ reference then 1000 else 0)

theorem full_score (s : Signs) (i : Id) :
    cosine queryVec ((instancePanel s).rows i) =
      (fullNumerator i : ℝ) / 1000000000 / (‖queryVec‖ * R) := by
  rw [cosine, equal_length, inner_five]
  change (0 * x i + 1 * y i + 1 * z i + 0 * (b i * sigma s i) + 0 * a i) / _ = _
  have h : number i ≤ 65 := (number_bounds i).2.trans (by decide)
  unfold fullNumerator y z
  split_ifs <;> push_cast [Nat.cast_sub h] <;> ring

/-- The 63 adjacent integer key comparisons certify the entire strict full order. -/
private theorem full_keys : StrictAnti (fun k : Fin 64 ↦ fullNumerator (permuted.symm k)) := by
  apply Fin.strictAnti_iff_succ_lt.mpr
  decide +kernel

theorem full_strict (s : Signs) {i j : Id} (lt : permuted i < permuted j) :
    cosine queryVec ((instancePanel s).rows j) < cosine queryVec ((instancePanel s).rows i) := by
  have keys : fullNumerator j < fullNumerator i := by simpa using full_keys lt
  rw [full_score, full_score]
  apply div_lt_div_of_pos_right _ (mul_pos (norm_pos_iff.mpr query_ne) (by norm_num [R]))
  apply div_lt_div_of_pos_right _ (by norm_num)
  exact_mod_cast keys

private theorem order_of_strict (priority e : Ranking 16 48) (score : Id → ℝ)
    (strict : ∀ i j, e i < e j → score j < score i) : orderBy priority score = e := by
  have mono : StrictMono (fun k : Fin 64 ↦ orderBy priority score (e.symm k)) := by
    intro k l h
    apply (orderBy_lt ..).mpr
    exact Or.inl (strict _ _ (by simpa using h))
  apply Equiv.ext
  intro i
  simpa using congrFun mono.eq_id (e i)

theorem projected_order (s : Signs) :
    ((instancePanel s).observations readout).readoutRank readout = printed := by
  apply order_of_strict
  intro i j h
  apply projected_strict
  rw [printed_number, printed_number]
  exact Nat.add_lt_add_right h 1

theorem full_order (s : Signs) : (instancePanel s).fullRank = permuted :=
  order_of_strict _ _ _ fun _ _ h ↦ full_strict s h

theorem rank_eq (s t : Signs) : (instancePanel s).fullRank = (instancePanel t).fullRank := by
  rw [full_order, full_order]

theorem selected_set (s : Signs) : (instancePanel s).selected readout = insiders := by
  rw [Panel.selected, projected_order]
  decide +kernel

theorem winner_set (s : Signs) : (instancePanel s).winners = reference := by
  rw [Panel.winners, full_order]
  decide +kernel

theorem hits (s : Signs) : ((instancePanel s).winners ∩ (instancePanel s).selected readout).card = 15 := by
  rw [winner_set, selected_set]
  decide +kernel

def relativeOrder (s : Signs) : Fin 64 ≃ Fin 64 :=
  (((instancePanel s).observations readout).readoutRank readout).symm.trans (instancePanel s).fullRank

theorem relative_order (s : Signs) : relativeOrder s = Equiv.swap 15 16 := by
  ext k
  simp [relativeOrder, projected_order, full_order, permuted]

theorem kendall (s : Signs) :
    1 - 2 * ((Exchange.reversedPairs (relativeOrder s)).card : ℚ) / ((64 : ℕ).choose 2) =
      1007/1008 := by
  rw [relative_order]
  exact Exchange.kendall_minus

end ProbeLimits.Coverage.Geometry
