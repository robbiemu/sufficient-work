module

public import KVReads.SharedMarks.ChargedExpScore
public import Mathlib.Analysis.Complex.ExponentialBounds
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv

/-! Exact integer Taylor reduction, geometric tail, and perturbation of the score. -/

@[expose] public section

namespace KVReads.SharedMarks.ChargedExp

def schoolbook (a b : ℕ) : ℕ := (max a.size b.size + 1)^2

structure Accumulator where
  power : ℤ
  denominator : ℕ
  numerator : ℤ
  bitWork : ℕ
  deriving DecidableEq, Repr

/-- Extend the polynomial by one degree, maintaining the common denominator
b^n n!. Each primitive's charge uses its own operand lengths. -/
def advance (a : ℤ) (b k : ℕ) (s : Accumulator) : Accumulator :=
  let f := b*k
  let A := s.power*a
  let D := s.denominator*f
  let t := s.numerator*(f:ℤ)
  ⟨A, D, t+A, s.bitWork + schoolbook b k + schoolbook s.power.natAbs a.natAbs +
    schoolbook s.denominator f + schoolbook s.numerator.natAbs f + schoolbook t.natAbs A.natAbs⟩

def evaluate (a : ℤ) (b : ℕ) : ℕ → Accumulator
  | 0 => ⟨1, 1, 1, 0⟩
  | k+1 => advance a b (k+1) (evaluate a b k)

def Accumulator.value (s : Accumulator) : ℚ := (s.numerator : ℚ)/(s.denominator : ℚ)

theorem evaluate_fields (a : ℤ) (b n : ℕ) :
    (evaluate a b n).power = a^n ∧ (evaluate a b n).denominator = b^n*n.factorial := by
  induction n with
  | zero => simp [evaluate]
  | succ n ih =>
    simp [evaluate, advance, ih.1, ih.2, pow_succ, Nat.factorial_succ]
    ring

theorem evaluate_denominator_pos (a : ℤ) {b : ℕ} (hb : 0 < b) (n : ℕ) :
    0 < (evaluate a b n).denominator := by
  rw [(evaluate_fields a b n).2]
  positivity

/-- The actual integer recurrence evaluates the rational Taylor polynomial. -/
theorem evaluate_exact (a : ℤ) {b : ℕ} (hb : 0 < b) (n : ℕ) :
    (evaluate a b n).value = ∑ j ∈ Finset.range (n+1), ((a:ℚ) / b)^j / j.factorial := by
  induction n with
  | zero => simp [evaluate, Accumulator.value]
  | succ n ih =>
    rw [Finset.sum_range_succ, ← ih]
    have hd : ((evaluate a b n).denominator : ℚ) ≠ 0 := by
      exact_mod_cast (evaluate_denominator_pos a hb n).ne'
    have hb' : (b : ℚ) ≠ 0 := by exact_mod_cast hb.ne'
    simp only [evaluate, advance, Accumulator.value, Int.cast_add, Int.cast_mul,
      Int.cast_natCast, Nat.cast_mul, Nat.cast_add_one, Nat.factorial_succ, pow_succ]
    rw [(evaluate_fields a b n).1]
    have he : ((evaluate a b n).denominator : ℚ) = (b:ℚ)^n * (n.factorial:ℚ) := by
      exact_mod_cast (evaluate_fields a b n).2
    rw [he]
    push_cast
    have hf : (n.factorial:ℚ) ≠ 0 := by positivity
    have hc : (b:ℚ)^n * (b:ℚ)⁻¹^n = 1 := by rw [← mul_pow, mul_inv_cancel₀ hb', one_pow]
    field_simp [div_pow]
    linear_combination -(a:ℚ)*(a:ℚ)^n * hc

theorem exp_bound_C (C : ℕ) : Real.exp (C:ℝ) ≤ (2:ℝ)^(2*C) := by
  calc
    _ = (Real.exp 1)^C := by rw [← Real.exp_nat_mul, mul_one]
    _ ≤ (4:ℝ)^C := pow_le_pow_left₀ (Real.exp_pos _).le (by linarith [Real.exp_one_lt_three]) _
    _ = _ := by rw [show (4:ℝ)=2^2 by norm_num, ← pow_mul]

private noncomputable def term (x : ℝ) (n : ℕ) : ℝ := |x|^n / n.factorial

private theorem term_succ (x : ℝ) (n : ℕ) : term x (n+1) = term x n * (|x|/(n+1)) := by
  unfold term
  rw [pow_succ, Nat.factorial_succ, Nat.cast_mul, Nat.cast_succ]
  field_simp

/-- The factorial makes every successive absolute term at most half as large
from index 2C onwards. -/
theorem term_tail {x : ℝ} (C k : ℕ) (hx : |x| ≤ C) :
    |x|^(2*C+k)/(2*C+k).factorial ≤ Real.exp C / (2:ℝ)^k := by
  change term x (2*C+k) ≤ _
  induction k with
  | zero =>
    simpa [term] using (Real.pow_div_factorial_le_exp |x| (abs_nonneg _) (2*C)).trans
      (Real.exp_le_exp.mpr hx)
  | succ k ih =>
    rw [show 2*C+(k+1) = (2*C+k)+1 by omega, term_succ]
    have hr : |x|/((2*C+k:ℕ)+1:ℝ) ≤ 1/2 := by
      apply (div_le_iff₀ (by positivity)).mpr
      push_cast
      linarith
    calc
      _ ≤ (Real.exp C / (2:ℝ)^k)*(1/2) :=
        mul_le_mul ih hr (by positivity) (by positivity)
      _ = _ := by rw [pow_succ]; ring

def degree (C r : ℕ) : ℕ := 2*C + (r+2*C+4)

private theorem real_exp_tail {x : ℝ} (n : ℕ) (h : |x|/(n+1) ≤ 1/2) :
    |Real.exp x - ∑ j ∈ Finset.range n, x^j/j.factorial| ≤ |x|^n/n.factorial*2 := by
  have hc : ‖(x : ℂ)‖ / (n.succ:ℝ) ≤ 1/2 := by simpa using h
  convert Complex.exp_bound' hc using 1 <;> norm_cast

theorem polynomial_error (x : ℝ) (C r : ℕ) (hx : |x| ≤ C) :
    |Real.exp x - ∑ j ∈ Finset.range (degree C r+1), x^j/j.factorial| ≤ 1/2^(r+3) := by
  let k := r+2*C+5
  have hn : degree C r+1 = 2*C+k := by dsimp [degree,k]; omega
  have hcut : |x| / ((degree C r+1:ℕ)+1:ℝ) ≤ 1/2 := by
    apply (div_le_iff₀ (by positivity)).mpr
    simp only [degree, Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat]
    linarith
  have h1 := real_exp_tail (degree C r+1) hcut
  have h2 := term_tail C k hx
  rw [← hn] at h2
  refine h1.trans <| (mul_le_mul_of_nonneg_right h2 (by norm_num)).trans ?_
  calc
    _ ≤ ((2:ℝ)^(2*C)/(2:ℝ)^k)*2 := by gcongr; exact exp_bound_C C
    _ ≤ _ := by
      dsimp only [k]
      simp only [pow_add, pow_succ]
      field_simp
      nlinarith [show (0:ℝ) ≤ (2:ℝ)^r * (2:ℝ)^(2*C) by positivity]

/-- A score perturbation of 2^-(r+2C+3) contributes at most 2^-(r+3)
to the exponential, by the derivative bound on the whole segment. -/
theorem score_perturbation {x y : ℝ} (C r : ℕ) (hx : x ≤ C) (hy : y ≤ C)
    (hxy : |x-y| ≤ 1/2^(r+2*C+3)) :
    |Real.exp x-Real.exp y| ≤ 1/2^(r+3) := by
  have h := (convex_Iic (C:ℝ)).norm_image_sub_le_of_norm_deriv_le
    (f := Real.exp) (C := (2:ℝ)^(2*C)) (fun z _ => Real.differentiableAt_exp)
    (fun z hz => by rw [Real.deriv_exp, Real.norm_of_nonneg (Real.exp_pos _).le]
                    exact (Real.exp_le_exp.mpr hz).trans (exp_bound_C C)) hy hx
  simp only [Real.norm_eq_abs] at h
  refine h.trans <| (mul_le_mul_of_nonneg_left hxy (by positivity)).trans_eq ?_
  simp only [pow_add]
  field_simp

end KVReads.SharedMarks.ChargedExp
