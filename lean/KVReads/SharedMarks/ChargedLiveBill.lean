module

public import KVReads.SharedMarks.ChargedLiveMarkBill
public import KVReads.SharedMarks.ChargedBitsBudget

/-! Composition of the executed gap and comparison bills with the
fixed-format tariffs, on the same trace that supplies the output words. -/

@[expose] public section

open MeasureTheory Set
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBF16Call ChargedReader ChargedMarkWork ChargedBits ChargedAccuracy

noncomputable section

variable {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] {n d : ℕ}

def liveBitBill (input : Data H κ n d) (δ₀ : ℚ) (k : ℕ) (order : List H) (base perRow : ℝ≥0∞)
    (z : Seeds (input.prepare δ₀) n k) : ℝ≥0∞ :=
  let p := input.prepare δ₀
  if n + 1 < target p k then base + ((n+1 : ℕ) : ℝ≥0∞) * perRow
  else base + freshGapCharge p n k z
      (control p input.value (completeTest p input.weight (assembled p n k z))) (initial n) +
    liveMarkBill input δ₀ k order z +
    (if hasDense (liveTrace input δ₀ k z) then ((n+1 : ℕ) : ℝ≥0∞)*perRow else 0)

theorem liveBitBill_le_budget (input : Data H κ n d) (δ₀ : ℚ) (k width : ℕ) (order : List H) (horder : order.Nodup)
    (base perRow : ℝ≥0∞) (hd : 0 < d) (hvalid : input.headerValid)
    (hwidth : familyBase d k (input.prepare δ₀).upper+1 ≤ width) :
    let p := input.prepare δ₀
    ∀ᵐ z ∂seedMeasure p n k, liveBitBill input δ₀ k order base perRow z ≤
      bitBudget input p k width base perRow (markMultiplier H k) z := by
  let p := input.prepare δ₀
  filter_upwards [ae_freshGapCharge_le (State := State H n) (Reply := Reply H κ n) p n k,
    liveMarkBill_le_budget input δ₀ k width order horder hd hvalid hwidth, liveTrace_matches input δ₀ k] with z hg hm ht
  by_cases hn : n+1 < target (input.prepare δ₀) k
  · simp only [liveBitBill, bitBudget, ite_eq_left hn, le_refl]
  · have hdense : (if hasDense (liveTrace input δ₀ k z)
        then ((n+1 : ℕ) : ℝ≥0∞)*perRow else 0) = denseBudget input p k perRow z := by
      have ht' : liveTrace input δ₀ k z =
          (coupledRun p input.value input.weight (assembled p n k z) k).1 := ht
      rw [ht']
      unfold denseBudget denseUsed
      by_cases hb : hasDense (coupledRun p input.value input.weight (assembled p n k z) k).1 = true
      · simp [hb]
      · simp [hb]
    simp only [liveBitBill, bitBudget, ite_eq_right hn]
    rw [hdense]
    have hg' := hg (control p input.value (completeTest p input.weight (assembled p n k z))) (initial n)
    have hg'' : freshGapCharge p n k z
        (control p input.value (completeTest p input.weight (assembled p n k z))) (initial n) ≤
          644 * gapBudget p n k (stageBase (n+1) k 0) 4 z := by
      simpa only [stageBase, addressBits, ChargedGrid.addressWidth, Nat.cast_zero, add_zero] using hg'
    exact add_le_add (add_le_add (add_le_add le_rfl hg'') hm) le_rfl

theorem live_expected_bit_bill (input : Data H κ n d) (δ₀ : ℚ) (k width K₀ : ℕ) (order : List H) (horder : order.Nodup)
    (base perRow : ℝ≥0∞) (hd : 0 < d) (hvalid : input.headerValid) (hδ : 0 < (δ₀ : ℝ))
    (hfixed : target (input.prepare δ₀) k ≤ K₀)
    (hwidth : familyBase d k (input.prepare δ₀).upper+1 ≤ width) :
    let p := input.prepare δ₀
    ∫⁻ z, liveBitBill input δ₀ k order base perRow z ∂seedMeasure p n k ≤
      envelopePolynomial H (n+1) k width K₀ base perRow (markMultiplier H k) := by
  let p := input.prepare δ₀
  have hK := positive_target k input δ₀ hd hvalid hδ
  have hB : ∀ h, 1 ≤ p.upper h := fun h => by
    exact_mod_cast (input.envelopes δ₀ hd hvalid h).upper_ref
  exact (lintegral_mono_ae (liveBitBill_le_budget input δ₀ k width order horder base perRow hd hvalid hwidth)).trans
    (expected_polynomial_budget input p k width K₀ base perRow _ hK hfixed hd hB)

theorem live_uniform_row_reads (input : Data H κ n d) (δ₀ : ℚ) (k K₀ : ℕ)
    (hd : 0 < d) (hvalid : input.headerValid) (hδ : 0 < (δ₀ : ℝ))
    (hfixed : target (input.prepare δ₀) k ≤ K₀) :
    let p := input.prepare δ₀
    (∫ z, (liveKeyReads input δ₀ k z : ℝ) ∂seedMeasure p n k) ≤ 2 + 2*K₀ ∧
    (∫ z, (liveValueReads input δ₀ k z : ℝ) ∂seedMeasure p n k) ≤ 2 + 2*K₀ := by
  have hk : (target (input.prepare δ₀) k : ℝ) ≤ K₀ := by exact_mod_cast hfixed
  have hx : (1:ℝ) ≤ ((n + 1 : ℕ):ℝ)+1 := le_add_of_nonneg_left (by positivity)
  have hp : ((n+1:ℕ):ℝ) / (((n+1:ℕ):ℝ)+1)^3 ≤ 1 := by
    apply (div_le_one (by positivity)).2
    have h := pow_le_pow_right₀ hx (show 1 ≤ 3 by decide)
    rw [pow_one] at h
    linarith
  have hsum : 1 + 2 * target (input.prepare δ₀) k + ((n+1:ℕ):ℝ) / (((n+1:ℕ):ℝ)+1)^3 ≤
      2 + 2 * K₀ := by linarith only [hk,hp]
  have h := live_read_certificate input δ₀ k hd hvalid hδ
  exact ⟨h.1.trans hsum, h.2.trans hsum⟩

end
end KVReads.SharedMarks.ChargedSeedCall
