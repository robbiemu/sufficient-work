module

public import KVReads.Halfspace.Coefficient.Root
public import KVReads.SharedMarks.ChargedExpScore
public import Mathlib.Analysis.SpecialFunctions.Exp

/-!
# Upward rounding of the reduced score deficit

All comparisons before the analytic specification are integer comparisons.
The integer square root of a quotient is followed by one cross product to
distinguish an exact square from a strict lower endpoint.
-/

@[expose] public section

namespace KVReads.Halfspace

/-- A dot product of two integer unit vectors has physical unit 2⁻²⁶⁶. -/
def dotUnit : ℕ := 2^266

noncomputable def scale : ℝ := dotUnit * Real.sqrt 128

theorem scale_pos : 0 < scale := by unfold scale dotUnit; positivity

theorem scale_bounds : 45 * (dotUnit : ℝ) / 4 ≤ scale ∧ scale ≤ 12 * dotUnit := by
  have hs := Real.sq_sqrt (show (0:ℝ) ≤ 128 by norm_num)
  have hn := Real.sqrt_nonneg 128
  have hl : (45:ℝ)/4 ≤ Real.sqrt 128 := by nlinarith
  have hu : Real.sqrt 128 ≤ 12 := by nlinarith
  unfold scale
  constructor
  · convert mul_le_mul_of_nonneg_left hl (Nat.cast_nonneg (α := ℝ) dotUnit) using 1
    ring
  · rw [mul_comm (12:ℝ)]
    exact mul_le_mul_of_nonneg_left hu (Nat.cast_nonneg _)

noncomputable def weight (a : ℕ) : ℝ := Real.exp (-(a:ℝ) / scale)

theorem weight_pos (a : ℕ) : 0 < weight a := Real.exp_pos _

theorem weight_le_one (a : ℕ) : weight a ≤ 1 :=
  Real.exp_le_one_iff.mpr (div_nonpos_of_nonpos_of_nonneg (by simp) scale_pos.le)

theorem weight_tail {a p : ℕ} (ha : 12*p*dotUnit ≤ a) : weight a ≤ 1 / 2^p := by
  have hs : (p:ℝ) ≤ a / scale := by
    rw [le_div_iff₀ scale_pos]
    have h₁ := mul_le_mul_of_nonneg_left scale_bounds.2 (Nat.cast_nonneg (α := ℝ) p)
    have h₂ : 12*(p:ℝ)*dotUnit ≤ a := by exact_mod_cast ha
    exact h₁.trans (by ring_nf at h₂ ⊢; exact h₂)
  have hx : (2:ℝ) ≤ Real.exp 1 := by linarith [Real.add_one_le_exp 1]
  have he := pow_le_pow_left₀ (by norm_num) hx p
  rw [← Real.exp_nat_mul, mul_one] at he
  unfold weight
  rw [neg_div, Real.exp_neg, ← one_div]
  exact one_div_le_one_div_of_le (by positivity) (he.trans (Real.exp_le_exp.mpr hs))

namespace Coefficient

def ceilingRoot (x d : ℕ) : ℕ := (ceilingRun x d).1

theorem ceilingRoot_le {x d u : ℕ} (hd : 0 < d) :
    ceilingRoot x d ≤ u ↔ x^2 ≤ u^2 * d := by
  rw [ceilingRoot, ceilingRun_result x hd]
  let j := Nat.sqrt (x^2/d)
  have h : x^2 < (j+1)^2 * d :=
    (Nat.div_lt_iff_lt_mul hd).mp (Nat.lt_succ_sqrt' _)
  have h₀ : j^2 * d ≤ x^2 :=
    (Nat.le_div_iff_mul_le hd).mp (by rw [sq]; exact Nat.sqrt_le _)
  change (if j^2*d < x^2 then j+1 else j) ≤ u ↔ _
  split
  · rename_i hj
    constructor
    · exact fun hu => h.le.trans (Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hu _))
    · intro hu
      by_contra! hu'
      exact hj.not_ge (hu.trans (Nat.mul_le_mul_right _ (Nat.pow_le_pow_left (by omega) _)))
  · rename_i hj
    constructor
    · exact fun hu => (le_of_not_gt hj).trans
        (Nat.mul_le_mul_right _ (Nat.pow_le_pow_left hu _))
    · intro hu
      by_contra! hu'
      have hlt : u^2 * d < j^2 * d :=
        Nat.mul_lt_mul_of_pos_right (Nat.pow_lt_pow_left hu' (by decide)) hd
      exact hlt.not_ge (h₀.trans hu)

theorem root_grid {x d : ℕ} {z : ℝ} (hz : 0 < z) (hd : (d:ℝ) = z^2) (u : ℕ) :
    ceilingRoot x d ≤ u ↔ (x:ℝ) / z ≤ u := by
  have hd' : 0 < (d:ℝ) := by rw [hd]; positivity
  rw [ceilingRoot_le (by exact_mod_cast hd'), div_le_iff₀ hz,
    ← sq_le_sq₀ (Nat.cast_nonneg (α := ℝ) x) (by positivity : 0 ≤ (u:ℝ)*z), mul_pow (u:ℝ), ← hd]
  exact_mod_cast Iff.rfl

theorem root_bounds {x d : ℕ} {z : ℝ} (hz : 0 < z) (hd : (d:ℝ) = z^2) :
    (x:ℝ) / z ≤ ceilingRoot x d ∧ (ceilingRoot x d:ℝ) ≤ x / z + 1 := by
  refine ⟨(root_grid hz hd _).mp le_rfl, ?_⟩
  cases he : ceilingRoot x d with
  | zero => simp; positivity
  | succ r =>
    have h : ¬ ceilingRoot x d ≤ r := by omega
    rw [root_grid hz hd r] at h
    push_cast
    linarith

def steps (p : ℕ) : ℕ := (2*p).size
def bits (p : ℕ) : ℕ := p + steps p + 3
def reduced (a p : ℕ) : ℕ := ceilingRoot (a * 2^(p+3)) (128 * dotUnit^2)

private theorem scale_square : ((128 * dotUnit^2 : ℕ):ℝ) = scale^2 := by
  unfold scale
  rw [mul_pow, Real.sq_sqrt (by norm_num)]
  push_cast
  ring

private theorem scaled (a p : ℕ) :
    ((a * 2^(p+3):ℕ):ℝ) / scale = (a / scale / 2^(steps p)) * 2^(bits p) := by
  push_cast
  rw [show bits p = (p+3)+steps p by unfold bits; omega, pow_add (2:ℝ) (p+3)]
  have := scale_pos
  field_simp

theorem reduced_bounds {a p : ℕ} (ha : a < 12*p*dotUnit) :
    let t := (reduced a p:ℝ) / 2^bits p
    let y := (a:ℝ) / scale / 2^steps p
    y ≤ t ∧ t ≤ y + 1 / 2^bits p ∧ reduced a p ≤ 2^bits p := by
  have h := root_bounds (x := a * 2^(p+3)) scale_pos scale_square
  rw [scaled] at h
  dsimp only [reduced]
  refine ⟨(le_div_iff₀ (by positivity)).mpr h.1, ?_, ?_⟩
  · rw [div_le_iff₀ (by positivity), add_mul, div_mul_cancel₀ _ (by positivity)]
    exact h.2
  · rw [root_grid scale_pos scale_square, scaled]
    push_cast
    apply mul_le_of_le_one_left (by positivity)
    rw [div_le_one (by positivity), div_le_iff₀ scale_pos]
    have hp : (2:ℝ)*p ≤ 2^steps p := by exact_mod_cast (Nat.lt_size_self (2*p)).le
    have hx : (a:ℝ) < 12 * p * (dotUnit:ℝ) := by exact_mod_cast ha
    refine le_trans ?_ (mul_le_mul_of_nonneg_right hp scale_pos.le)
    have hf : (6:ℝ)*dotUnit ≤ scale := by linarith [scale_bounds.1, Nat.cast_nonneg (α := ℝ) dotUnit]
    nlinarith only [hx, mul_le_mul_of_nonneg_left hf (Nat.cast_nonneg (α := ℝ) p)]

end Coefficient
end KVReads.Halfspace
