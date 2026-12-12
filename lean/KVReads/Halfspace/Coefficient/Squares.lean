module

public import KVReads.Halfspace.Coefficient.Taylor
public import KVReads.Halfspace.Coefficient.Argument

/-! # The directed squaring recurrence and final shift -/

@[expose] public section

namespace KVReads.Halfspace.Coefficient

/-- One exact division. Its unit error becomes a single output grid step. -/
theorem division_bounds (x : ℕ) {d : ℕ} (hd : 0 < d) :
    ((x/d:ℕ):ℝ) ≤ (x:ℝ) / d ∧ (x:ℝ) / d < ((x/d:ℕ):ℝ) + 1 := by
  refine ⟨Nat.cast_div_le, (div_lt_iff₀ (by positivity)).mpr ?_⟩
  exact_mod_cast (Nat.div_lt_iff_lt_mul hd).mp (Nat.lt_succ_self (x/d))

/-- Each division by a power of two discards low bits. -/
def squares (x b : ℕ) : ℕ → ℕ
  | 0 => x
  | k+1 => (squares x b k)^2 / 2^b

theorem square_grid (x b : ℕ) :
    let r := ((x^2 / 2^b : ℕ) : ℝ) / 2^b
    r ≤ ((x:ℝ) / 2^b)^2 ∧ ((x:ℝ) / 2^b)^2 - r ≤ 1 / 2^b := by
  have h := division_bounds (x^2) (d := 2^b) (by positivity)
  push_cast at h
  dsimp only
  rw [div_pow, sq ((2:ℝ)^b), div_mul_eq_div_div]
  exact ⟨div_le_div_of_nonneg_right h.1 (by positivity), by
    rw [← sub_div]
    exact div_le_div_of_nonneg_right (by linarith only [h.2]) (by positivity)⟩

/-- The initial error is at most three grid units. Each square at most
doubles the inherited error and adds one grid unit. -/
theorem squares_bounds {x b : ℕ} {y : ℝ} (hy : 0 ≤ y) (hy1 : y ≤ 1)
    (hx : (x:ℝ) / 2^b ≤ y) (he : y - x / 2^b ≤ 3 / 2^b) (k : ℕ) :
    let r := (squares x b k : ℝ) / 2^b
    r ≤ y^(2^k:ℕ) ∧ y^(2^k:ℕ) - r ≤ (4*2^k - 1) / 2^b := by
  induction k with
  | zero =>
    simp only [squares, pow_zero, pow_one, mul_one]
    rw [show (4:ℝ) - 1 = 3 by norm_num]
    exact ⟨hx, he⟩
  | succ k ih =>
    dsimp only at ih ⊢
    have h₀ : 0 ≤ (squares x b k : ℝ) / 2^b := by positivity
    have h₁ : y^(2^k:ℕ) ≤ 1 := pow_le_one₀ hy hy1
    have h₂ := square_grid (squares x b k) b
    rw [pow_succ (2:ℕ), pow_mul, squares]
    refine ⟨h₂.1.trans (pow_le_pow_left₀ h₀ ih.1 _), ?_⟩
    have hdiff : (y ^ (2^k:ℕ))^2 - ((squares x b k : ℝ)/2^b)^2 ≤
        2 * ((4 * 2^k - 1) / 2^b) := by
      rw [sq_sub_sq]
      exact mul_le_mul (by linarith only [ih.1, h₁]) ih.2
        (by linarith only [ih.1]) (by norm_num)
    have hp := add_le_add hdiff h₂.2
    rw [sub_add_sub_cancel, ← mul_div_assoc, ← add_div] at hp
    exact hp.trans_eq (by rw [pow_succ]; ring)

/-- Reduced argument error is bounded by its upward rounding distance.
Use exp(-u) ≥ 1-u, with no hypothesis of a positive lower approximation. -/
theorem exp_rounding {t u : ℝ} (hu : 0 ≤ u) (hut : u ≤ t) :
    Real.exp (-t) ≤ Real.exp (-u) ∧ Real.exp (-u) - Real.exp (-t) ≤ t-u := by
  refine ⟨Real.exp_le_exp.mpr (by linarith), ?_⟩
  have h := mul_le_mul_of_nonneg_left (Real.add_one_le_exp (u-t)) (Real.exp_pos (-u)).le
  rw [← Real.exp_add, show -u+(u-t) = -t by ring] at h
  have h' := mul_le_mul_of_nonneg_left (Real.exp_le_one_iff.mpr (neg_nonpos.mpr hu)) (sub_nonneg.mpr hut)
  nlinarith only [h, h']

def initial (a p : ℕ) : ℕ := down (polynomial (reduced a p) (bits p)) (bits p)

theorem initial_bounds {a p : ℕ} (ha : a < 12*p*dotUnit) :
    let y := Real.exp (-(a / scale / 2^steps p))
    (initial a p:ℝ) / 2^bits p ≤ y ∧ y - (initial a p:ℝ) / 2^bits p ≤ 3 / 2^bits p := by
  have h := reduced_bounds ha
  have u := exp_rounding (by have := scale_pos; positivity) h.1
  have hgap := u.2.trans (sub_le_iff_le_add'.mpr h.2.1)
  have hlow : (reduced a p:ℝ) / 2^bits p ≤ 1 := by
    rw [div_le_one (by positivity)]
    exact_mod_cast h.2.2
  have hl := polynomial_sound hlow
  dsimp only at hl
  rw [neg_div] at hl
  refine ⟨hl.1.trans u.1, ?_⟩
  have hp := add_le_add hgap hl.2
  rw [sub_add_sub_cancel, ← add_div] at hp
  exact hp.trans_eq (by ring)

def refined (a p : ℕ) := squares (initial a p) (bits p) (steps p)

theorem refined_bounds {a p : ℕ} (ha : a < 12*p*dotUnit) :
    (refined a p : ℝ) / 2^bits p ≤ weight a ∧
    weight a - (refined a p : ℝ) / 2^bits p ≤ 1 / 2^p := by
  have h := initial_bounds ha
  have hs := scale_pos
  have hr := squares_bounds (Real.exp_pos _).le
    (Real.exp_le_one_iff.mpr (neg_nonpos.mpr (by positivity))) h.1 h.2 (steps p)
  dsimp only at hr
  rw [← Real.exp_nat_mul] at hr
  have hc : (((2^steps p:ℕ):ℝ)) * -(a / scale / 2^steps p) = -(a:ℝ) / scale := by
    push_cast
    field_simp
  rw [hc] at hr
  refine ⟨hr.1, hr.2.trans ?_⟩
  rw [bits, pow_add, pow_add, div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [show (0:ℝ) < 2^p * 2^steps p by positivity, show (0:ℝ) < 2^p by positivity]

def truncate (x p : ℕ) : ℕ := x / 2^(steps p+3)

theorem truncate_bounds (x p : ℕ) :
    (truncate x p:ℝ) / 2^p ≤ x / 2^bits p ∧
    (x:ℝ) / 2^bits p - (truncate x p:ℝ) / 2^p ≤ 1 / 2^p := by
  have h := division_bounds x (d := 2^(steps p+3)) (by positivity)
  push_cast at h
  rw [show bits p = steps p+3+p by unfold bits; omega, pow_add (2:ℝ) (steps p+3),
    div_mul_eq_div_div]
  refine ⟨div_le_div_of_nonneg_right h.1 (by positivity), ?_⟩
  rw [← sub_div]
  exact div_le_div_of_nonneg_right (by unfold truncate; linarith only [h.2]) (by positivity)

end KVReads.Halfspace.Coefficient
