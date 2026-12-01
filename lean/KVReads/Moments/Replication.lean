module

public import KVReads.Moments.GridWitness
public import KVReads.Moments.History

/-! Turn a signed finite-grid witness into two ordinary equal-row-weight softmax histories. -/

@[expose] public section

namespace KVReads.Moments

open scoped BigOperators
noncomputable section

private theorem sum_copies {ι : Type} [Fintype ι] (m : ι → ℕ) (f : ι → ℝ) :
    (∑ p : (i : ι) × Fin (m i), f p.1) = ∑ i, (m i : ℝ) * f i := by
  rw [Fintype.sum_sigma]
  simp [nsmul_eq_mul]

/-- Each group has a positive integer number of ordinary rows. Its total signed value is
exactly L times the dual mass; rounding changes only the softmax denominator. -/
private theorem realize_grid {r : ℕ} {a b t : ℝ} {E : Type*} [NormedAddCommGroup E]
    [NormedSpace ℝ E] (e : E) (he : ‖e‖ = 1) (ht : 0 ≤ t)
    (S : Finset (Score a b)) (w : S → ℝ)
    (hnull : ∀ j : Fin (r + 1), ∑ i, w i * i.1.1 ^ (j : ℕ) = 0)
    (hmass : ∑ i, |w i| * Real.exp i.1.1 ≤ 1) (htA : t < ∑ i, w i * Real.exp i.1.1) :
    ∃ H : History a b E, (∀ j : Fin (r + 1), H.moment j = 0) ∧ 0 < H.scale ∧
      t < ‖H.output‖ / H.scale := by
  classical
  let A := ∑ i : S, w i * Real.exp i.1.1
  let C := ∑ i : S, Real.exp i.1.1
  have hA : 0 < A := ht.trans_lt htA
  have hAt : 0 < A - t := sub_pos.mpr htA
  have hnS : Nonempty S := by
    by_contra! h
    let := h
    simp [A] at hA
  let i₀ := Classical.choice hnS
  obtain ⟨L, hL⟩ := exists_gt (max 0 (t * C / (A - t)))
  have hL0 : 0 < L := (le_max_left _ _).trans_lt hL
  have hLT := (div_lt_iff₀ hAt).1 ((le_max_right _ _).trans_lt hL)
  let m (i : S) := ⌊L * |w i|⌋₊ + 1
  have hm (i : S) : 0 < (m i : ℝ) := by dsimp [m]; positivity
  have hmlo (i : S) : L * |w i| ≤ (m i : ℝ) := by
    simpa [m] using (Nat.lt_floor_add_one (L * |w i|)).le
  have hmhi (i : S) : (m i : ℝ) ≤ L * |w i| + 1 := by
    simpa [m] using add_le_add_right (Nat.floor_le (mul_nonneg hL0.le (abs_nonneg (w i)))) (1 : ℝ)
  let x (i : S) := L * w i / (m i : ℝ)
  have hmx (i : S) : (m i : ℝ) * x i = L * w i := by
    dsimp [x]
    field_simp [(hm i).ne']
  let H : History a b E := {
    Row := (i : S) × Fin (m i)
    finiteRow := inferInstance
    nonemptyRow := ⟨⟨i₀, ⟨0, Nat.zero_lt_succ _⟩⟩⟩
    score := fun p ↦ p.1.1
    value := fun p ↦ x p.1 • e }
  have vector_sum (f : S → ℝ) :
      (∑ p : H.Row, f p.1 • H.value p) = (L * ∑ i, w i * f i) • e := by
    change (∑ p : (i : S) × Fin (m i), f p.1 • (x p.1 • e)) = _
    simp only [smul_smul, ← Finset.sum_smul]
    congr 1
    rw [sum_copies m (fun i ↦ f i * x i), Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    calc
      (m i : ℝ) * (f i * x i) = ((m i : ℝ) * x i) * f i := by ring
      _ = _ := by rw [hmx]; ring
  have hzero (j : Fin (r + 1)) : H.moment j = 0 := by
    rw [show H.moment j = _ from vector_sum (fun i ↦ i.1.1 ^ (j : ℕ)), hnull j, mul_zero, zero_smul]
  have hZ : H.normalizer ≤ L + C := by
    change (∑ p : (i : S) × Fin (m i), Real.exp p.1.1.1) ≤ _
    rw [sum_copies m (fun i ↦ Real.exp i.1.1)]
    calc
      _ ≤ ∑ i : S, (L * |w i| + 1) * Real.exp i.1.1 :=
        Finset.sum_le_sum (fun i _ ↦ mul_le_mul_of_nonneg_right (hmhi i) (Real.exp_pos _).le)
      _ = L * (∑ i : S, |w i| * Real.exp i.1.1) + C := by
        simp only [add_mul, one_mul, mul_assoc, Finset.sum_add_distrib, Finset.mul_sum, C]
      _ ≤ L + C := by gcongr; simpa using mul_le_mul_of_nonneg_left hmass hL0.le
  have hy : t < H.normalizer⁻¹ * (L * A) := by
    rw [← div_eq_inv_mul]
    apply (lt_div_iff₀ H.normalizer_pos).2
    exact (mul_le_mul_of_nonneg_left hZ ht).trans_lt (by linarith)
  have hout : H.output = (H.normalizer⁻¹ * (L * A)) • e := by
    unfold History.output
    rw [show (∑ p : H.Row, Real.exp (H.score p : ℝ) • H.value p) = (L * A) • e from
      vector_sum (fun i ↦ Real.exp i.1.1), smul_smul]
  have ho : t < ‖H.output‖ := by
    rwa [hout, norm_smul, Real.norm_eq_abs, abs_of_pos (ht.trans_lt hy), he, mul_one]
  have hM : H.scale ≤ 1 := by
    apply (pi_norm_le_iff_of_nonneg zero_le_one).2
    intro p
    change ‖x p.1 • e‖ ≤ 1
    rw [norm_smul, Real.norm_eq_abs, he, mul_one]
    simp only [x, abs_div, abs_mul, abs_of_pos hL0, abs_of_pos (hm p.1)]
    exact (div_le_one (hm _)).2 (hmlo _)
  have hMpos : 0 < H.scale := by
    by_contra! h
    have hv : H.value = 0 := norm_eq_zero.mp (le_antisymm h (norm_nonneg _))
    have hz : H.output = 0 := by simp [History.output, hv]
    rw [hz, norm_zero] at ho
    exact (not_lt_of_ge ht) ho
  exact ⟨H, hzero, hMpos, (lt_div_iff₀ hMpos).2 ((mul_le_of_le_one_right ht hM).trans_lt ho)⟩

/-- The second history negates every value, leaving the exact observations unchanged. -/
theorem indistinguishable_pair {r : ℕ} {a b t : ℝ} {E : Type*} [NormedAddCommGroup E]
    [NormedSpace ℝ E] (e : E) (he : ‖e‖ = 1) (ht : 0 ≤ t) (htE : t < bestError r a b) :
    ∃ H : History a b E, (∀ j : Fin (r + 1), H.moment j = 0) ∧
      H.opposite.observe r = H.observe r ∧ 0 < H.scale ∧ t < ‖H.output‖ / H.scale := by
  obtain ⟨S, w, hnull, hmass, hsum⟩ := exists_grid_weights ht htE
  obtain ⟨H, hzero, hpos, hgap⟩ := realize_grid e he ht S w hnull hmass hsum
  exact ⟨H, hzero, H.opposite_observe hzero, hpos, hgap⟩

end
end KVReads.Moments
