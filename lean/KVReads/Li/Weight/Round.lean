module

public import KVReads.Li.Weight.Argument

/-! # Downward exponential on rational deficits

We reuse the fixed reader's Taylor evaluation, repeated squaring and
final shift after the new argument reduction. The real weight occurs only
in the proofs. -/

@[expose] public section

namespace KVReads.Li.Weight

open Halfspace.Coefficient

def start (j p : ℕ) := down (polynomial j (bits p)) (bits p)

def finish (j p : ℕ) := truncate (squares (start j p) (bits p) (steps p)) p

private theorem down_le {j p : ℕ} (h : j ≤ 2^bits p) :
    (j:ℝ) / 2^bits p ≤ 1 := by
  rw [div_le_one (by positivity)]
  exact_mod_cast h

theorem start_le {j p : ℕ} (h : j ≤ 2^bits p) : start j p ≤ 2^bits p := by
  have he := (polynomial_sound (down_le h)).1.trans
    (Real.exp_le_one_iff.mpr (div_nonpos_of_nonpos_of_nonneg (by simp) (by positivity)))
  rw [div_le_one (by positivity)] at he
  exact_mod_cast he

private theorem start_bounds {δ : ℚ} (hδ : 0 ≤ δ) {p : ℕ}
    (h : argument δ p ≤ 2^bits p) :
    let y := Real.exp (-((δ:ℝ) / Real.sqrt 128 / 2^steps p))
    (start (argument δ p) p:ℝ) / 2^bits p ≤ y ∧
      y - (start (argument δ p) p:ℝ) / 2^bits p ≤ 3 / 2^bits p := by
  have hs := argument_bounds hδ p
  have hr := exp_rounding (by positivity) hs.1
  have hg := hr.2.trans (sub_le_iff_le_add'.mpr hs.2)
  have hl := polynomial_sound (down_le h)
  dsimp only at hl
  rw [neg_div] at hl
  refine ⟨hl.1.trans hr.1, ?_⟩
  have hp := add_le_add hg hl.2
  rw [sub_add_sub_cancel, ← add_div] at hp
  exact hp.trans_eq (by ring)

private theorem unscaled {δ : ℚ} (hδ : 0 ≤ δ) {p : ℕ} (h : argument δ p ≤ 2^bits p) :
    let z := (squares (start (argument δ p) p) (bits p) (steps p):ℝ) / 2^bits p
    z ≤ exactWeight δ ∧ exactWeight δ - z ≤ 1 / 2^p := by
  have ht := start_bounds hδ h
  have hs := squares_bounds (Real.exp_pos _).le
    (Real.exp_le_one_iff.mpr (neg_nonpos.mpr (by positivity))) ht.1 ht.2 (steps p)
  dsimp only at hs
  rw [← Real.exp_nat_mul] at hs
  have he : ((2^steps p:ℕ):ℝ) * -((δ:ℝ) / Real.sqrt 128 / 2^steps p) =
      -(δ:ℝ) / Real.sqrt 128 := by
    push_cast
    field_simp
  rw [he] at hs
  refine ⟨hs.1, hs.2.trans ?_⟩
  rw [bits, pow_add, pow_add, div_le_div_iff₀ (by positivity) (by positivity)]
  linarith [show (0:ℝ) < 2^p * 2^steps p by positivity, show (0:ℝ) < 2^p by positivity]

theorem finish_bounds {δ : ℚ} (hδ : 0 ≤ δ) {p : ℕ} (h : argument δ p ≤ 2^bits p) :
    (finish (argument δ p) p:ℝ) / 2^p ≤ exactWeight δ ∧
      exactWeight δ - (finish (argument δ p) p:ℝ) / 2^p ≤ 2 / 2^p := by
  have hs := unscaled hδ h
  have ht := truncate_bounds (squares (start (argument δ p) p) (bits p) (steps p)) p
  have he := add_le_add hs.2 ht.2
  rw [sub_add_sub_cancel, ← add_div, one_add_one_eq_two] at he
  exact ⟨ht.1.trans hs.1, he⟩

end KVReads.Li.Weight
