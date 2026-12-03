module

public import FixedHistogram
public import KFixedMetadata

/-! The exact one-head minimax value with fixed bins/counts, arbitrary vector
values, actual maximum norm, exact feature/value sums and the score multiset. -/

@[expose] public section

namespace KFixedHistogram

open scoped BigOperators
open KVReads.Moments KFixedMetadata
noncomputable section

variable {I : Type} [Fintype I] {a b : ℝ} {d : ℕ}
variable {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [Nontrivial E]

abbrev Rows (n : I → ℕ) := (i : I) × Fin (n i)

def history (n : I → ℕ) [Nonempty (Rows n)] (s : I → Score a b) (x : Rows n → E) :
    History a b E := ⟨Rows n, inferInstance, inferInstance, fun r ↦ s r.1, x⟩

private theorem count_sum (n : I → ℕ) (f : I → ℝ) :
    ∑ r : Rows n, f r.1 = ∑ i, (n i : ℝ) * f i := by
  rw [Fintype.sum_sigma]
  simp

def mass (n : I → ℕ) (s : I → Score a b) : ℝ := ∑ i, (n i : ℝ) * Real.exp (s i : ℝ)

omit [NormedAddCommGroup E] [NormedSpace ℝ E] [Nontrivial E] in
private theorem history_mass (n : I → ℕ) [Nonempty (Rows n)] (s : I → Score a b)
    (x : Rows n → E) : (history n s x).normalizer = mass n s :=
  count_sum n (fun i ↦ Real.exp (s i : ℝ))

private def features (s : I → Score a b) (φ : Fin d → Score a b → ℝ) :
    (Fin d → ℝ) →ₗ[ℝ] (I → ℝ) where
  toFun c i := featureWeight c φ (s i)
  map_add' x y := by ext i; simp [featureWeight, add_mul, Finset.sum_add_distrib]
  map_smul' t x := by ext i; simp [featureWeight, mul_assoc, Finset.mul_sum]

/-- The best linear feature estimator is minimax among *all* decoders of the
given observation. Its radius uses the histogram fixed before choosing values. -/
theorem attention_minimax (n : I → ℕ) [Nonempty (Rows n)] (s : I → Score a b)
    (φ : Fin d → Score a b → ℝ) :
    ∃ c : Fin d → ℝ,
      IsLeast {t : ℝ | 0 ≤ t ∧ ∃ A : Obs a b d E → E, ∀ x : Rows n → E,
        let H := history n s x
        0 < H.scale → ‖A (observe φ H) - H.output‖ / H.scale ≤ t}
        (residual n (fun i ↦ Real.exp (s i : ℝ)) (fun i ↦ featureWeight c φ (s i)) / mass n s) ∧
      ∀ k : Fin d → ℝ,
        residual n (fun i ↦ Real.exp (s i : ℝ)) (fun i ↦ featureWeight c φ (s i)) ≤
        residual n (fun i ↦ Real.exp (s i : ℝ)) (fun i ↦ featureWeight k φ (s i)) := by
  classical
  let target (i : I) := Real.exp (s i : ℝ)
  let F := features s φ
  obtain ⟨_, u, ⟨c, rfl⟩, best, hunit, hnull, htarget⟩ :=
    fixed_histogram_duality n F.range target
  let δ := residual n target (F c)
  have hδ : 0 ≤ δ := Finset.sum_nonneg fun i _ ↦ mul_nonneg (Nat.cast_nonneg (n i)) (abs_nonneg _)
  have hZ : 0 < mass n s :=
    (history_mass n s (fun _ ↦ (0 : E))) ▸ (history n s (fun _ ↦ (0 : E))).normalizer_pos
  refine ⟨c, ⟨⟨div_nonneg hδ hZ.le, estimate c, ?_⟩, ?_⟩,
    fun k ↦ best (F k) (Set.mem_range_self k)⟩
  · intro x _ hpos
    have hu := fixed_multiset_upper φ c (history n s x) hpos
    rw [history_mass] at hu
    change _ ≤ (∑ r : Rows n, |featureWeight c φ (s r.1) - target r.1|) / mass n s at hu
    rw [count_sum n (fun i ↦ |featureWeight c φ (s i) - target i|)] at hu
    simpa only [residual, abs_sub_comm (featureWeight c φ _) _] using hu
  · rintro t ⟨ht, A, hA⟩
    by_contra! hsmall
    change t < δ / mass n s at hsmall
    have hδpos : 0 < δ := (div_pos_iff_of_pos_right hZ).mp (ht.trans_lt hsmall)
    obtain ⟨e, he⟩ := exists_unit_direction (E := E)
    let x (r : Rows n) : E := u r.1 • e
    let H := history n s x
    have hu : H.scale ≤ 1 := by
      apply (pi_norm_le_iff_of_nonneg zero_le_one).2
      intro r
      simpa [H, history, x, norm_smul, he, Real.norm_eq_abs] using hunit r.1
    have contract (f : I → ℝ) :
        (∑ r : Rows n, f r.1 • x r) = (∑ i, u i * ((n i : ℝ) * f i)) • e := by
      simp only [x, smul_smul, ← Finset.sum_smul]
      rw [count_sum n (fun i ↦ f i * u i)]
      congr 1
      apply Finset.sum_congr rfl
      intro i _
      ring
    have hout : H.output = ((mass n s)⁻¹ * δ) • e := by
      change H.normalizer⁻¹ • (∑ r : Rows n, target r.1 • x r) = _
      rw [history_mass, contract, htarget, smul_smul]
    have hnorm : ‖H.output‖ = δ / mass n s := by
      rw [hout, norm_smul, he, mul_one, Real.norm_eq_abs, abs_of_pos (mul_pos (inv_pos.mpr hZ) hδpos)]
      exact (div_eq_inv_mul ..).symm
    have hscale : 0 < H.scale := by
      by_contra! hzero
      have hz : H.value = 0 := norm_eq_zero.mp (le_antisymm hzero (norm_nonneg _))
      have : H.output = 0 := by simp [History.output, hz]
      rw [this, norm_zero] at hnorm
      exact (div_pos hδpos hZ).ne hnorm
    have kernel (j : Fin d) : featureSum φ H j = 0 := by
      have hcol : (fun i ↦ φ j (s i)) ∈ F.range := by
        refine ⟨Pi.single j 1, ?_⟩
        ext i
        simp [F, features, featureWeight, Pi.single_apply]
      change (∑ r : Rows n, φ j (s r.1) • x r) = 0
      rw [contract (fun i ↦ φ j (s i)), hnull _ hcol, zero_smul]
    have hgap : t < ‖H.output‖ / H.scale := by
      apply (lt_div_iff₀ hscale).2
      rw [hnorm]
      exact (mul_le_of_le_one_right ht hu).trans_lt hsmall
    rcases fixed_multiset_lower φ A H hscale kernel hgap with h | h
    · exact h.not_ge (hA x hscale)
    · exact h.not_ge (hA (-x) (H.opposite_scale ▸ hscale))

end
end KFixedHistogram

#print axioms KFixedHistogram.attention_minimax
