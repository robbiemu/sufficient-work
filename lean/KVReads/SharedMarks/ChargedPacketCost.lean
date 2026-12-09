module

public import KVReads.SharedMarks.ChargedLiveBill
public import KVReads.SharedMarks.ChargedLiveTariffs
public import KVReads.SharedMarks.ChargedSeedPrefixes

/-! Transfer the bounds for reached gaps, installed marks, and deterministic
arithmetic to the bill returned by one execution. -/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedBF16Call ChargedReader ChargedGrid ChargedFixedTariffs ChargedDiscovery

noncomputable section

variable {H κ : Type*} [Fintype H] [Nonempty H] [DecidableEq H] [Fintype κ] {n d : ℕ}

def maxTarget (H : Type*) [Fintype H] (δ₀ R₀ : ℚ) (k : ℕ) : ℕ :=
  ⌈8*(1+(accuracyRadius^2)⁻¹)*R₀ / (δ₀ / (Fintype.card H * (k+1 : ℕ)))⌉₊

omit [DecidableEq H] [Fintype κ] in
theorem header_target_le (input : Data H κ n d) (δ₀ R₀ : ℚ) (k : ℕ)
    (hδ : 0 < (δ₀ : ℝ)) (hR : (input.prepare δ₀).ratio ≤ R₀) :
    target (input.prepare δ₀) k ≤ maxTarget H δ₀ R₀ k := by
  have hH : (0:ℚ) < Fintype.card H := by exact_mod_cast Fintype.card_pos
  have hβ : 0 < budget (input.prepare δ₀) k := by
    unfold budget
    exact div_pos (by exact_mod_cast hδ) (mul_pos hH (by positivity))
  exact target_bounded _ k hβ R₀ hR

def polynomialBound (H κ : Type*) [Fintype H] [Fintype κ] (d n k : ℕ) (δ₀ R₀ : ℚ) : ℝ≥0∞ :=
  let K₀ := maxTarget H δ₀ R₀ k
  let P := fixedStructure H κ d k δ₀ K₀
  let L := addressWidth n+1
  envelopePolynomial H n k (uniformMarkWidth d k) K₀
    (ChargedFixedTariffs.fixedConstant P * L^4 : ℕ)
    (ChargedFixedTariffs.denseConstant P * L^2 : ℕ) (markMultiplier H k)

theorem expected_work_of_live_bill (input : Data H κ n d) (δ₀ R₀ : ℚ)
    (k : ℕ) (order : List H) (horder : order.Nodup) (hd : 0 < d)
    (hvalid : input.headerValid) (hδ : 0 < (δ₀ : ℝ))
    (hR : (input.prepare δ₀).ratio ≤ R₀)
    (work : Seeds (input.prepare δ₀) n k → ℝ≥0∞)
    (hwork : let P := fixedStructure H κ d k δ₀ (maxTarget H δ₀ R₀ k)
      ∀ᵐ z ∂seedMeasure (input.prepare δ₀) n k,
        work z ≤ liveBitBill input δ₀ k order (sparseTariff P (n+1))
          (denseConstant P * (addressWidth (n+1)+1)^2 : ℕ) z) :
    ∫⁻ z, work z ∂seedMeasure (input.prepare δ₀) n k ≤
      polynomialBound H κ d (n+1) k δ₀ R₀ := by
  let K₀ := maxTarget H δ₀ R₀ k
  let P := fixedStructure H κ d k δ₀ K₀
  let L := addressWidth (n+1) + 1
  let base : ℝ≥0∞ := sparseTariff P (n+1)
  let row : ℝ≥0∞ := (denseConstant P * L^2 : ℕ)
  have hfixed := header_target_le input δ₀ R₀ k hδ hR
  have hwidth := uniformMarkWidth_spec input δ₀ k
  have hbase : base ≤ ((fixedConstant P * L^4 : ℕ) : ℝ≥0∞) :=
    Nat.cast_le.mpr (sparseTariff_le P (n+1))
  refine (lintegral_mono_ae hwork).trans ?_
  refine (live_expected_bit_bill input δ₀ k _ K₀ order horder base row hd hvalid hδ hfixed hwidth).trans ?_
  unfold polynomialBound envelopePolynomial
  dsimp only
  exact add_le_add (add_le_add (add_le_add hbase le_rfl) le_rfl) le_rfl

end
end KVReads.SharedMarks.ChargedSeedCall
