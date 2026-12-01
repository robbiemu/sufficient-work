module

public import KVReads.Moments.Parity.History
public import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-! At `h = log(2)/2`, integer weights compute the same softmax output exactly. -/

@[expose] public section

namespace KVReads.Moments.Parity

open scoped BigOperators

def rationalWeight {r : ℕ} (i : Row r) : ℕ := 2 ^ level i

def rationalNumerator (r : ℕ) : ℤ := ∑ i : Row r, (rationalWeight i : ℤ) * valueInteger i

def rationalDenominator (r : ℕ) : ℕ := ∑ i : Row r, rationalWeight i

def rationalOutput (r : ℕ) : ℚ := (rationalNumerator r : ℚ) / (rationalDenominator r : ℚ)

theorem rationalNumerator_eq (r : ℕ) : rationalNumerator r = 2 ^ (6 - r) := by
  unfold rationalNumerator rationalWeight valueInteger
  simp only [Nat.cast_pow, Nat.cast_ofNat]
  rw [sum_by_level r (fun j ↦ (2 : ℤ)^j * (-1)^(r+1-j))]
  have binomial := (add_pow (2 : ℤ) (-1) (r+1)).symm
  rw [show ∑ j ∈ Finset.range (r+2), ((r+1).choose j : ℤ) * (2^j * (-1)^(r+1-j)) =
      (2 + (-1) : ℤ)^(r+1) by simpa only [mul_comm ((r+1).choose _ : ℤ)] using binomial]
  norm_num

theorem rationalDenominator_eq (r : ℕ) :
    rationalDenominator r = 2 ^ (6 - r) * 3 ^ (r + 1) := by
  unfold rationalDenominator rationalWeight
  rw [sum_by_level r (fun j ↦ 2 ^ j)]
  congr 1
  simpa [mul_comm] using (add_pow (2 : ℕ) 1 (r+1)).symm

theorem rationalOutput_eq (r : ℕ) : rationalOutput r = (1 : ℚ) / 3 ^ (r+1) := by
  unfold rationalOutput
  rw [rationalNumerator_eq, rationalDenominator_eq]
  push_cast
  field_simp

noncomputable section

def rationalStep : ℝ := Real.log 2 / 2

theorem rationalStep_nonneg : 0 ≤ rationalStep :=
  div_nonneg (Real.log_nonneg (by norm_num)) (by norm_num)

theorem exp_rationalWeight {r : ℕ} (i : Row r) :
    Real.exp ((keyInteger i : ℝ) * rationalStep) =
      Real.exp (-((r+1 : ℕ) : ℝ) * rationalStep) * (rationalWeight i : ℝ) := by
  have score : (keyInteger i : ℝ) * rationalStep =
      -((r+1 : ℕ) : ℝ) * rationalStep + (level i : ℝ) * Real.log 2 := by
    simp only [keyInteger, Int.cast_sub, Int.cast_mul, Int.cast_ofNat, Int.cast_natCast, rationalStep]
    ring
  rw [score, Real.exp_add, Real.exp_nat_mul, Real.exp_log (by norm_num)]
  simp [rationalWeight]

theorem tanh_rationalStep : Real.tanh rationalStep = 1 / 3 := by
  have he : Real.exp rationalStep = 2 * Real.exp (-rationalStep) := by
    calc
      _ = Real.exp (Real.log 2 + (-rationalStep)) := by congr 1; unfold rationalStep; ring
      _ = _ := by rw [Real.exp_add, Real.exp_log (by norm_num)]
  rw [Real.tanh_eq, div_eq_iff (by positivity)]
  linarith

/-- The rational computation on the rows realizes the real-valued attention output. -/
theorem history_rationalOutput {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (r : ℕ) (e : E) :
    (history r rationalStep rationalStep_nonneg e).output = (rationalOutput r : ℝ) • e := by
  rw [history_output, tanh_rationalStep, rationalOutput_eq]
  simp

end
end KVReads.Moments.Parity
