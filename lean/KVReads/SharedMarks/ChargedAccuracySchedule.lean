module

public import KVReads.SharedMarks.ChargedAccuracy
public import KVReads.SharedMarks.ChargedGrid

/-! Specialize the complete-tape risk certificate to the manuscript's length-scaled dyadic grid. -/

@[expose] public section

open MeasureTheory

namespace KVReads.SharedMarks.ChargedAccuracy

noncomputable section

/-- A grid indexed by `Fin (k+1)` has terminal index `Fin.last k`. -/
def dyadicCutoff (n K k : ℕ) (j : Fin (k + 1)) : ℝ :=
  (ChargedGrid.cutoff n K (k + 1) j.val : ℝ)

theorem dyadicCutoff_valid (n K k : ℕ) (j : Fin (k + 1)) :
    0 < dyadicCutoff n K k j ∧ dyadicCutoff n K k j ≤ 1 := by
  simp only [dyadicCutoff, ChargedGrid.cutoff, Rat.cast_div, Rat.cast_one, Rat.cast_pow,
    Rat.cast_ofNat]
  constructor
  · positivity
  · exact (div_le_one (by positivity)).2 (one_le_pow₀ (by norm_num))

theorem dyadicCutoff_last (n K k : ℕ) :
    dyadicCutoff n K k (Fin.last k) = (ChargedGrid.terminal n K : ℝ) := by
  simp [dyadicCutoff, ChargedGrid.cutoff, ChargedGrid.terminal_val]

/-- The allocation pays for all heads at all `k+1` potential levels. -/
def pairBudget (H : Type*) [Fintype H] (k : ℕ) (δ₀ : ℝ) : ℝ :=
  δ₀ / ((Fintype.card H : ℝ) * ((k + 1 : ℕ) : ℝ))

def targetSize (α β R : ℝ) : ℕ := ⌈8 * (1 + (α ^ 2)⁻¹) * R / β⌉₊

variable {ι H E : Type*} [Fintype ι] [Fintype H] [Nonempty H]
  [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- For the exact purchased-envelope grid on the sparse-length branch, the planned
failure probability is at most δ₀. Taking α = 1/50 gives the paper's test. -/
theorem lengthScaledRisk (k : ℕ) {α δ₀ R : ℝ}
    (a B : H → ℝ) (w : H → ι → ℝ) (ref : E) (v : ι → E)
    (bounds : ∀ h, Envelope (w h) (a h) (B h) R) (hα : 0 < α) (hδ : 0 < δ₀)
    (hsparse : targetSize α (pairBudget H k δ₀) R ≤ Fintype.card ι + 1) :
    let β := pairBudget H k δ₀
    let K := targetSize α β R
    let n := Fintype.card ι + 1
    (tapeLaw ι).real (plannedFailure (Fin.last k) α β B (dyadicCutoff n K k) w ref v) ≤ δ₀ := by
  let β := pairBudget H k δ₀
  let K := targetSize α β R
  let n := Fintype.card ι + 1
  let t := dyadicCutoff n K k
  have hH : 0 < (Fintype.card H : ℝ) := Nat.cast_pos.mpr Fintype.card_pos
  have hβ : 0 < β := div_pos hδ (mul_pos hH (by positivity))
  let h := Classical.arbitrary H
  have hR := (div_pos (zero_lt_one.trans_le (bounds h).upper_ref) (bounds h).lower_pos).trans_le
    (bounds h).ratio
  have hK : 0 < K := Nat.ceil_pos.mpr (div_pos (mul_pos (by positivity) hR) hβ)
  have hterminal : (K : ℝ) ≤ rowCount ι * t (Fin.last k) := by
    simpa only [t, dyadicCutoff_last, n, Nat.cast_add, Nat.cast_one, rowCount] using
      (ChargedGrid.terminal_bounds hK hsparse).1
  have htarget : (⌈8 * (1 + (α ^ 2)⁻¹) * R /
      (δ₀ / ((Fintype.card H : ℝ) * Fintype.card (Fin (k + 1))))⌉₊ : ℝ) ≤
        rowCount ι * t (Fin.last k) := by
    simpa only [Fintype.card_fin, K, targetSize, β, pairBudget] using hterminal
  simpa only [Fintype.card_fin, t, n, K, β, pairBudget] using
    scheduledRisk (Fin.last k) a B t w ref v bounds hα hδ
      (fun j => (dyadicCutoff_valid n K k j).1) (fun j => (dyadicCutoff_valid n K k j).2) htarget

end
end KVReads.SharedMarks.ChargedAccuracy
