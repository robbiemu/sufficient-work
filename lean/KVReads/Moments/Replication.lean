module

public import KVReads.Moments.History
public import Mathlib.Algebra.Order.Floor.Semiring

/-! Replicate the signed weights as ordinary rows, rounding their counts up. -/

@[expose] public section

namespace KVReads.Moments

open scoped BigOperators
noncomputable section

private theorem sum_copies {ι : Type} [Fintype ι] (m : ι → ℕ) (f : ι → ℝ) :
    (∑ p : (i : ι) × Fin (m i), f p.1) = ∑ i, (m i : ℝ) * f i := by
  rw [Fintype.sum_sigma]
  simp [nsmul_eq_mul]

/-- The history uses exactly ⌈L |wᵢ|⌉ rows at each score. Their total signed value is L wᵢ.
Choosing L against the rounding slack gives the lower bound at any strict tolerance. -/
theorem indistinguishable_pair_of_weights {r : ℕ} {a b t : ℝ} {E : Type*}
    [NormedAddCommGroup E] [NormedSpace ℝ E] (e : E) (he : ‖e‖ = 1) (ht : 0 ≤ t)
    {ι : Type} [Fintype ι] (s : ι → Score a b) (w : ι → ℝ)
    (hnull : ∀ j : Fin (r + 1), ∑ i, w i * (s i : ℝ) ^ (j : ℕ) = 0)
    (hgap : t * (∑ i, |w i| * Real.exp (s i : ℝ)) < ∑ i, w i * Real.exp (s i : ℝ)) :
    ∃ H : History a b E, (∀ j : Fin (r + 1), H.moment j = 0) ∧
      H.opposite.observe r = H.observe r ∧ 0 < H.scale ∧ t < ‖H.output‖ / H.scale := by
  classical
  let A := ∑ i, w i * Real.exp (s i : ℝ)
  let B := ∑ i, |w i| * Real.exp (s i : ℝ)
  let C := ∑ i, Real.exp (s i : ℝ)
  have hB : 0 ≤ B := Finset.sum_nonneg fun _ _ ↦ by positivity
  have hA : 0 < A := (mul_nonneg ht hB).trans_lt hgap
  have hAt : 0 < A - t * B := sub_pos.mpr hgap
  obtain ⟨i₀, hi₀⟩ : ∃ i, w i ≠ 0 := by
    by_contra! h
    simp [A, h] at hA
  obtain ⟨L, hL⟩ := exists_gt (max 0 (t * C / (A - t * B)))
  have hL0 : 0 < L := (le_max_left _ _).trans_lt hL
  have hLT := (div_lt_iff₀ hAt).1 ((le_max_right _ _).trans_lt hL)
  let m (i : ι) := ⌈L * |w i|⌉₊
  have hm {i : ι} (hw : w i ≠ 0) : 0 < m i :=
    Nat.ceil_pos.mpr (mul_pos hL0 (abs_pos.mpr hw))
  have hmlo (i : ι) : L * |w i| ≤ (m i : ℝ) := Nat.le_ceil _
  have hmhi (i : ι) : (m i : ℝ) ≤ L * |w i| + 1 :=
    (Nat.ceil_lt_add_one (mul_nonneg hL0.le (abs_nonneg (w i)))).le
  let x (i : ι) := L * w i / (m i : ℝ)
  have hmx (i : ι) : (m i : ℝ) * x i = L * w i := by
    by_cases hw : w i = 0
    · simp [x, hw]
    · have hm₀ : (m i : ℝ) ≠ 0 := by exact_mod_cast (Nat.ne_of_gt (hm hw))
      simp [x, mul_div_cancel₀, hm₀]
  let H : History a b E := {
    Row := (i : ι) × Fin (m i)
    finiteRow := inferInstance
    nonemptyRow := ⟨⟨i₀, ⟨0, hm hi₀⟩⟩⟩
    score := fun p ↦ s p.1
    value := fun p ↦ x p.1 • e }
  have vector_sum (f : ι → ℝ) :
      (∑ p : H.Row, f p.1 • H.value p) = (L * ∑ i, w i * f i) • e := by
    change (∑ p : (i : ι) × Fin (m i), f p.1 • (x p.1 • e)) = _
    simp only [smul_smul, ← Finset.sum_smul]
    congr 1
    rw [sum_copies m (fun i ↦ f i * x i), Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    calc
      (m i : ℝ) * (f i * x i) = ((m i : ℝ) * x i) * f i := by ring
      _ = _ := by rw [hmx]; ring
  have hzero (j : Fin (r + 1)) : H.moment j = 0 := by
    rw [show H.moment j = _ from vector_sum (fun i ↦ (s i : ℝ) ^ (j : ℕ)),
      hnull j, mul_zero, zero_smul]
  have hZ : H.normalizer ≤ L * B + C := by
    change (∑ p : (i : ι) × Fin (m i), Real.exp (s p.1 : ℝ)) ≤ _
    rw [sum_copies m (fun i ↦ Real.exp (s i : ℝ))]
    calc
      _ ≤ ∑ i, (L * |w i| + 1) * Real.exp (s i : ℝ) :=
        Finset.sum_le_sum fun i _ ↦ mul_le_mul_of_nonneg_right (hmhi i) (Real.exp_pos _).le
      _ = L * B + C := by
        simp only [add_mul, one_mul, mul_assoc, Finset.sum_add_distrib, Finset.mul_sum, B, C]
  have hy : t < H.normalizer⁻¹ * (L * A) := by
    rw [← div_eq_inv_mul]
    apply (lt_div_iff₀ H.normalizer_pos).2
    calc
      t * H.normalizer ≤ t * (L * B + C) := mul_le_mul_of_nonneg_left hZ ht
      _ < L * A := by linarith only [hLT]
  have hout : H.output = (H.normalizer⁻¹ * (L * A)) • e := by
    unfold History.output
    rw [show (∑ p : H.Row, Real.exp (H.score p : ℝ) • H.value p) = (L * A) • e from
      vector_sum (fun i ↦ Real.exp (s i : ℝ)), smul_smul]
  have ho : t < ‖H.output‖ := by
    rwa [hout, norm_smul, Real.norm_eq_abs, abs_of_pos (ht.trans_lt hy), he, mul_one]
  have hM : H.scale ≤ 1 := by
    apply (pi_norm_le_iff_of_nonneg zero_le_one).2
    intro p
    change ‖x p.1 • e‖ ≤ 1
    have hp : 0 < (m p.1 : ℝ) := by exact_mod_cast (Nat.zero_lt_of_lt p.2.isLt)
    rw [norm_smul, Real.norm_eq_abs, he, mul_one]
    simp only [x, abs_div, abs_mul, abs_of_pos hL0, abs_of_pos hp]
    exact (div_le_one hp).2 (hmlo _)
  have hMpos : 0 < H.scale := by
    by_contra! h
    have hv : H.value = 0 := norm_eq_zero.mp (le_antisymm h (norm_nonneg _))
    have hz : H.output = 0 := by simp [History.output, hv]
    rw [hz, norm_zero] at ho
    exact ht.not_gt ho
  exact ⟨H, hzero, H.opposite_observe hzero, hMpos,
    (lt_div_iff₀ hMpos).2 ((mul_le_of_le_one_right ht hM).trans_lt ho)⟩

end
end KVReads.Moments
