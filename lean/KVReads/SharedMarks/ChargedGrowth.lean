module

public import KVReads.SharedMarks.ChargedAggregate

/-!
# Polynomial growth of the addressed charge

The explicit upper bound below is a polynomial in the address width.
The only length-dependent target, the cap, is replaced by the bound from
the uniformly bounded ratio. The fallback probability absorbs the length
of the dense pass.
-/

@[expose] public section

open MeasureTheory
open scoped ENNReal

namespace KVReads.SharedMarks.ChargedSeedCall

open ChargedAccuracy ChargedBF16Call ChargedReader ChargedGrid

noncomputable section

variable {H κ : Type*} [Fintype H] [DecidableEq H] {n d : ℕ}

def widthFactor (n : ℕ) : ℝ := (addressWidth n : ℝ) + 1

omit [DecidableEq H] in
theorem target_bounded (p : Parameters H) (k : ℕ) (hβ : 0 < budget p k)
    (R₀ : ℚ) (hR : p.ratio ≤ R₀) :
    target p k ≤ ⌈8*(1+(accuracyRadius^2)⁻¹)*R₀ / budget p k⌉₊ := by
  unfold target
  apply Nat.ceil_mono
  exact div_le_div_of_nonneg_right (mul_le_mul_of_nonneg_left hR (by positivity)) hβ.le

def envelopePolynomial (H : Type*) [Fintype H] (n k width K₀ : ℕ)
    (base row mark : ℝ≥0∞) : ℝ≥0∞ :=
  base + 644 * (((k+1 : ℕ) : ℝ≥0∞) * ((4*K₀+3*addressWidth n+1 : ℕ) : ℝ≥0∞) *
    feeBound (stageBase n k 0) (1/4) 4) +
  mark * (ENNReal.ofReal (2*K₀) * feeBound (stageBase n k width) (4 * Fintype.card H*(k+1)) 5) +
  ((K₀+1 : ℕ) : ℝ≥0∞) * row

/-- The candidate gap slots contribute a linear factor in address width.
The pending marks contribute only a fixed factor. Because each per-stage
work expectation has degree four or five, these terms have degree five.
The deterministic tariffs are supplied by the fixed-format arithmetic
bounds and can be chosen as polynomials in the same width. -/
theorem expected_polynomial_budget (input : Data H κ n d) (p : Parameters H) (k width K₀ : ℕ)
    (base row mark : ℝ≥0∞) (hK : 0 < target p k) (hfixed : target p k ≤ K₀)
    (hd : 0 < d) (hB : ∀ h, 1 ≤ p.upper h) :
    ∫⁻ z, bitBudget input p k width base row mark z ∂seedMeasure p n k ≤
      envelopePolynomial H (n+1) k width K₀ base row mark := by
  unfold envelopePolynomial
  by_cases hn : n+1 < target p k
  · refine (expected_bitBudget_dense input p k width base row mark hn).trans ?_
    have hp : (target p k : ℝ≥0∞) ≤ ((K₀+1 : ℕ) : ℝ≥0∞) := by exact_mod_cast (by omega : target p k ≤ K₀+1)
    calc
      _ ≤ base + ((K₀+1 : ℕ) : ℝ≥0∞) * row := add_le_add le_rfl (mul_le_mul_left hp _)
      _ ≤ _ := add_le_add ((le_add_of_nonneg_right bot_le).trans (le_add_of_nonneg_right bot_le)) le_rfl
  · have hk := Nat.le_of_not_gt hn
    refine (expected_bitBudget_sparse input p k width base row mark hK hk hd hB).trans ?_
    have hslot : slotCount p n k ≤ 4*K₀+3*addressWidth (n+1)+1 :=
      (Nat.min_le_right _ _).trans (by unfold addressCap; omega)
    have hs : (slotCount p n k : ℝ≥0∞) ≤ ((4*K₀+3*addressWidth (n+1)+1 : ℕ) : ℝ≥0∞) :=
      Nat.cast_le.mpr hslot
    have hm : ENNReal.ofReal (2*target p k) ≤ ENNReal.ofReal (2*K₀) :=
      ENNReal.ofReal_le_ofReal (mul_le_mul_of_nonneg_left (by exact_mod_cast hfixed) (by norm_num))
    have hp : row ≤ ((K₀+1 : ℕ) : ℝ≥0∞) * row := by
      simpa only [one_mul] using mul_le_mul_left (show (1:ℝ≥0∞) ≤ ((K₀+1 : ℕ) : ℝ≥0∞) by
        exact_mod_cast (Nat.succ_pos K₀)) row
    gcongr

end
end KVReads.SharedMarks.ChargedSeedCall
