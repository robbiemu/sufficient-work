module

public import KVReads.Moments.Parity.Rows
public import Mathlib.Analysis.Complex.Trigonometric

/-! The two finite histories have equal score and value multisets and opposite softmax outputs. -/

@[expose] public section

namespace KVReads.Moments.Parity

open scoped BigOperators
noncomputable section

/-- A zero-sum multiset of signs has equal numbers of positive and negative entries. -/
private theorem signs_negate {m : Multiset ℤ} (hm : ∀ x ∈ m, x = 1 ∨ x = -1)
    (hsum : m.sum = 0) : m.map (fun x ↦ -x) = m := by
  have split : m = Multiset.replicate (m.count 1) 1 +
      Multiset.replicate (m.count (-1)) (-1) := by
    ext x
    by_cases hx : x = 1
    · subst x
      norm_num [Multiset.count_replicate]
    by_cases hn : x = -1
    · subst x
      norm_num [Multiset.count_replicate]
    have hmem : x ∉ m := fun h ↦ (hm x h).elim hx hn
    simp [Multiset.count_replicate, Ne.symm hx, Ne.symm hn, hmem]
  have counts : m.count 1 = m.count (-1) := by
    have h := congrArg Multiset.sum split
    simp [hsum] at h
    omega
  calc
    _ = (Multiset.replicate (m.count 1) 1 +
          Multiset.replicate (m.count (-1)) (-1)).map (fun x : ℤ ↦ -x) :=
      congrArg _ split
    _ = Multiset.replicate (m.count 1) 1 + Multiset.replicate (m.count (-1)) (-1) := by
      simp [counts, add_comm]
    _ = m := split.symm

theorem opposite_integer_values (r : ℕ) :
    (Finset.univ : Finset (Row r)).val.map (fun i ↦ -valueInteger i) =
      Finset.univ.val.map (valueInteger (r := r)) := by
  let m := (Finset.univ : Finset (Row r)).val.map valueInteger
  have hm (x : ℤ) (hx : x ∈ m) : x = 1 ∨ x = -1 := by
    obtain ⟨i, _, rfl⟩ := Multiset.mem_map.mp hx
    exact valueInteger_cases i
  have hsum : m.sum = 0 := by
    change (∑ i : Row r, valueInteger i) = 0
    have hz : (∑ i : Row r, (valueInteger i : ℝ)) = 0 := by
      simpa using signed_moment_zero (Nat.zero_le r) 0
    exact_mod_cast hz
  simpa [m, Multiset.map_map, Function.comp_def] using signs_negate hm hsum

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- The positive page has value `(-1)^(n-j) • e` at every copy of level `j`.
The negative page uses `History.opposite`. -/
def history (r : ℕ) (h : ℝ) (hh : 0 ≤ h) (e : E) :
    History (-((r+1 : ℕ) : ℝ) * h) (((r+1 : ℕ) : ℝ) * h) E where
  Row := Row r
  finiteRow := inferInstance
  nonemptyRow := inferInstance
  score i := ⟨(keyInteger i : ℝ) * h,
    mul_le_mul_of_nonneg_right (by exact_mod_cast (keyInteger_bounds i).1) hh,
    mul_le_mul_of_nonneg_right (by exact_mod_cast (keyInteger_bounds i).2) hh⟩
  value i := (valueInteger i : ℝ) • e

variable {r : ℕ} {h : ℝ} (hh : 0 ≤ h) (e : E)

theorem history_moment {d : ℕ} (hd : d ≤ r) : (history r h hh e).moment d = 0 := by
  change (∑ i : Row r, ((keyInteger i : ℝ) * h)^d • ((valueInteger i : ℝ) • e)) = 0
  simp only [smul_smul, ← Finset.sum_smul, signed_moment_zero hd, zero_smul]

theorem history_observe : (history r h hh e).opposite.observe r = (history r h hh e).observe r :=
  History.opposite_observe _ fun d ↦ history_moment hh e (Nat.le_of_lt_succ d.isLt)

theorem history_value_multiset :
    (Finset.univ : Finset (Row r)).val.map (history r h hh e).opposite.value =
      Finset.univ.val.map (history r h hh e).value := by
  have hmap := congrArg (Multiset.map (fun x : ℤ ↦ (x : ℝ) • e)) (opposite_integer_values r)
  change Multiset.map (fun i : Row r ↦ -((valueInteger i : ℝ) • e)) Finset.univ.val =
    Multiset.map (fun i : Row r ↦ (valueInteger i : ℝ) • e) Finset.univ.val
  simpa only [Multiset.map_map, Function.comp_def, Int.cast_neg, neg_smul] using hmap

theorem history_row_norm (i : Row r) : ‖(history r h hh e).value i‖ = ‖e‖ := by
  rcases valueInteger_cases i with hi | hi <;> simp [history, hi]

theorem history_scale : (history r h hh e).scale = ‖e‖ := by
  let H := history r h hh e
  apply le_antisymm
  · exact (pi_norm_le_iff_of_nonneg (norm_nonneg e)).2 fun i ↦ (history_row_norm hh e i).le
  · let i := Classical.choice (rowNonempty r)
    rw [← history_row_norm hh e i]
    exact norm_le_pi_norm H.value i

theorem history_output : (history r h hh e).output = Real.tanh h ^ (r + 1) • e := by
  change (∑ i : Row r, Real.exp ((keyInteger i : ℝ) * h))⁻¹ •
    (∑ i : Row r, Real.exp ((keyInteger i : ℝ) * h) • ((valueInteger i : ℝ) • e)) = _
  simp only [smul_smul, ← Finset.sum_smul, exp_sum, signed_exp_sum]
  rw [← div_eq_inv_mul, mul_div_mul_left _ _ (by positivity), ← div_pow, ← Real.tanh_eq]

theorem history_half_separation (he : ‖e‖ = 1) :
    ‖(history r h hh e).output - (history r h hh e).opposite.output‖ / 2 =
      Real.tanh h ^ (r + 1) := by
  have hnonneg : 0 ≤ Real.tanh h := by
    rw [Real.tanh_eq]
    exact div_nonneg (sub_nonneg.mpr (Real.exp_monotone (by linarith))) (by positivity)
  rw [History.opposite_output, sub_neg_eq_add, ← two_smul ℝ _, norm_smul,
    Real.norm_of_nonneg (by norm_num : (0 : ℝ) ≤ 2), history_output, norm_smul,
    Real.norm_of_nonneg (pow_nonneg hnonneg _), he]
  ring

end
end KVReads.Moments.Parity
