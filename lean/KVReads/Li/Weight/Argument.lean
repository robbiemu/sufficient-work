module

public import KVReads.Halfspace.Coefficient.Run

/-! # Reducing a rational score deficit

The integer halfspace reader takes a deficit on a fixed lattice. Here the
denominator is part of the query. One new square comparison connects it to
the same directed Taylor and squaring kernels. -/

@[expose] public section

namespace KVReads.Li.Weight

open Halfspace.Coefficient

/-- The exact weight in the paper, used only in the specification. -/
noncomputable def exactWeight (δ : ℚ) : ℝ := Real.exp (-(δ:ℝ) / Real.sqrt 128)

theorem positive (δ : ℚ) : 0 < exactWeight δ := Real.exp_pos _

@[simp] theorem zero : exactWeight 0 = 1 := by simp [exactWeight]

theorem antitone : Antitone exactWeight := by
  intro x y h
  exact Real.exp_le_exp.mpr (div_le_div_of_nonneg_right
    (neg_le_neg (Rat.cast_le.mpr h)) (Real.sqrt_nonneg _))

theorem le_one {δ : ℚ} (h : 0 ≤ δ) : exactWeight δ ≤ 1 :=
  (antitone h).trans_eq zero

def argument (δ : ℚ) (p : ℕ) : ℕ :=
  ceilingRoot (δ.num.natAbs * 2^(p+3)) (128 * δ.den^2)

private theorem square_den (δ : ℚ) :
    ((128 * δ.den^2 : ℕ):ℝ) = ((δ.den:ℝ) * Real.sqrt 128)^2 := by
  rw [mul_pow, Real.sq_sqrt (by norm_num)]
  push_cast
  ring

private theorem scaled {δ : ℚ} (hδ : 0 ≤ δ) (p : ℕ) :
    ((δ.num.natAbs * 2^(p+3):ℕ):ℝ) / ((δ.den:ℝ) * Real.sqrt 128) =
      (δ / Real.sqrt 128 / 2^steps p) * 2^bits p := by
  have hnum : (δ.num.natAbs:ℝ) = δ.num :=
    by rw [← Int.cast_natCast, Int.natAbs_of_nonneg (Rat.num_nonneg.mpr hδ)]
  have := δ.den_pos
  push_cast
  rw [hnum, Rat.cast_def, show bits p = (p+3)+steps p by unfold bits; omega,
    pow_add (2:ℝ) (p+3)]
  field_simp

/-- The rounded argument lies at most one working-grid unit above the target. -/
theorem argument_bounds {δ : ℚ} (hδ : 0 ≤ δ) (p : ℕ) :
    let t := (argument δ p:ℝ) / 2^bits p
    let u := (δ:ℝ) / Real.sqrt 128 / 2^steps p
    u ≤ t ∧ t ≤ u + 1 / 2^bits p := by
  have := δ.den_pos
  have h := root_bounds (x := δ.num.natAbs * 2^(p+3)) (by positivity) (square_den δ)
  rw [scaled hδ] at h
  dsimp only [argument]
  refine ⟨(le_div_iff₀ (by positivity)).mpr h.1, ?_⟩
  rw [div_le_iff₀ (by positivity), add_mul, div_mul_cancel₀ _ (by positivity)]
  exact h.2

/-- The cutoff is decided entirely with integers, including equality. -/
theorem tail {δ : ℚ} (hδ : 0 ≤ δ) {p : ℕ} (h : ¬ argument δ p ≤ 2^bits p) :
    exactWeight δ ≤ 1 / 2^p := by
  have := δ.den_pos
  rw [argument, root_grid (by positivity) (square_den δ), scaled hδ] at h
  push_cast at h
  have h₁ : 1 < (δ:ℝ) / Real.sqrt 128 / 2^steps p := by
    by_contra! he
    exact h (mul_le_of_le_one_left (by positivity) he)
  have hp : (p:ℝ) ≤ 2^steps p := by
    exact_mod_cast le_trans (show p ≤ 2*p by omega) (Nat.lt_size_self (2*p)).le
  have hx : (2:ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp 1]
  have he := pow_le_pow_left₀ (by norm_num) hx p
  rw [← Real.exp_nat_mul, mul_one] at he
  rw [exactWeight, neg_div, Real.exp_neg, ← one_div]
  exact one_div_le_one_div_of_le (by positivity)
    (he.trans (Real.exp_le_exp.mpr (hp.trans ((one_lt_div (by positivity)).mp h₁).le)))

end KVReads.Li.Weight
