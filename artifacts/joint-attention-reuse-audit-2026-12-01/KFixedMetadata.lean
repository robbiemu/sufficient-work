module

public import KVReads.Moments.Decision

/-! Exact finite-history bounds for K1b3 at a given score multiset, with the
actual maximum value norm and exact feature/value sums as the observation.
The upper bound allows coefficients selected for this multiset. The opposite
pair lower bound applies when every reported feature/value sum vanishes.
-/

@[expose] public section

namespace KFixedMetadata

open KVReads.Moments
open scoped BigOperators
noncomputable section

variable {a b : ℝ} {d : ℕ} {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

abbrev Obs (a b : ℝ) (d : ℕ) (E : Type*) :=
  Multiset (Score a b) × ℝ × (Fin d → E)

def featureSum (φ : Fin d → Score a b → ℝ) (H : History a b E) (j : Fin d) : E :=
  ∑ i, φ j (H.score i) • H.value i

def observe (φ : Fin d → Score a b → ℝ) (H : History a b E) : Obs a b d E :=
  (H.scores, H.scale, featureSum φ H)

def estimate (c : Fin d → ℝ) (o : Obs a b d E) : E :=
  ((o.1.map (fun s : Score a b ↦ Real.exp (s : ℝ))).sum)⁻¹ • ∑ j, c j • o.2.2 j

def featureWeight (c : Fin d → ℝ) (φ : Fin d → Score a b → ℝ) (s : Score a b) : ℝ :=
  ∑ j, c j * φ j s

/-- The sum of absolute weight residuals divided by positive exact mass is
a deterministic normalized output certificate for this particular multiset. -/
theorem fixed_multiset_upper (φ : Fin d → Score a b → ℝ) (c : Fin d → ℝ)
    (H : History a b E) (hM : 0 < H.scale) :
    ‖estimate c (observe φ H) - H.output‖ / H.scale ≤
      (∑ i, |featureWeight c φ (H.score i) - Real.exp (H.score i : ℝ)|) / H.normalizer := by
  let δ (i : H.Row) := featureWeight c φ (H.score i) - Real.exp (H.score i : ℝ)
  have hm : ∑ j, c j • featureSum φ H j = ∑ i, featureWeight c φ (H.score i) • H.value i := by
    simp only [featureSum, featureWeight, Finset.smul_sum, smul_smul, Finset.sum_smul]
    rw [Finset.sum_comm]
  have hr : estimate c (observe φ H) - H.output = H.normalizer⁻¹ • ∑ i, δ i • H.value i := by
    simp only [estimate, observe, History.normalizer_from_scores, hm, History.output, δ, sub_smul,
      Finset.sum_sub_distrib, smul_sub]
  have hrow (i : H.Row) : ‖δ i • H.value i‖ ≤ |δ i| * H.scale := by
    rw [norm_smul, Real.norm_eq_abs]
    exact mul_le_mul_of_nonneg_left (norm_le_pi_norm H.value i) (abs_nonneg _)
  have hsum := (norm_sum_le Finset.univ _).trans (Finset.sum_le_sum (fun i _ ↦ hrow i))
  rw [← Finset.sum_mul] at hsum
  apply (div_le_iff₀ hM).2
  rw [hr, norm_smul, Real.norm_eq_abs, abs_of_pos (inv_pos.mpr H.normalizer_pos)]
  calc
    _ ≤ H.normalizer⁻¹ * ((∑ i, |δ i|) * H.scale) :=
      mul_le_mul_of_nonneg_left hsum (inv_nonneg.mpr H.normalizer_pos.le)
    _ = _ := by simp only [δ, div_eq_mul_inv]; ring

/-- Every decoder sees exactly the same multiset, scale and summary in the
two opposite histories, so at least one loss exceeds each smaller threshold. -/
theorem fixed_multiset_lower (φ : Fin d → Score a b → ℝ) (A : Obs a b d E → E)
    (H : History a b E) (hM : 0 < H.scale) (hnull : ∀ j, featureSum φ H j = 0)
    {t : ℝ} (hgap : t < ‖H.output‖ / H.scale) :
    t < ‖A (observe φ H) - H.output‖ / H.scale ∨
      t < ‖A (observe φ H.opposite) - H.opposite.output‖ / H.opposite.scale := by
  have hsum : featureSum φ H.opposite = featureSum φ H := by
    funext j
    have h : featureSum φ H.opposite j = -featureSum φ H j := by
      change (∑ i : H.Row, φ j (H.score i) • (-H.value i)) = -featureSum φ H j
      simp only [featureSum, smul_neg, Finset.sum_neg_distrib]
    rw [h, hnull j, neg_zero]
  have hobs : observe φ H.opposite = observe φ H := by
    simp only [observe, History.opposite_scale, hsum, show H.opposite.scores = H.scores from rfl]
  have htri := two_point_radius_le (A (observe φ H)) H.output hM.le
  rw [hobs, History.opposite_output, History.opposite_scale]
  by_contra! h
  linarith [h.1, h.2]

end
end KFixedMetadata

#print axioms KFixedMetadata.fixed_multiset_upper
#print axioms KFixedMetadata.fixed_multiset_lower
