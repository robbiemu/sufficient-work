module

public import Mathlib.Analysis.Complex.Exponential
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic

/-!
Appendix A bounds the exponential by taking 60 terms beyond the constant term.
Here we first divide the exponent by 8, bringing it into [0, 1]. Mathlib bounds
the tail after degree 8 by (10/9) times the first omitted term. Raising the
endpoints to the eighth power undoes the division. Six decimal places for
√128 suffice to recover all the integer intervals in the appendix.
-/

@[expose] public section

namespace KVReads.RefineKV.Feedback.Enclosure

def taylor8 (x : ℚ) : ℚ :=
  ∑ k ∈ Finset.range 9, x ^ k / k.factorial

def expLower (a : ℚ) : ℚ :=
  taylor8 (a / (11313709 / 1000000) / 8) ^ 8

def expUpper (a : ℚ) : ℚ :=
  let x := a / (11313708 / 1000000) / 8
  (taylor8 x + x ^ 9 * 10 / (Nat.factorial 9 * 9)) ^ 8

private theorem one_le_taylor8 {x : ℚ} (hx : 0 ≤ x) : 1 ≤ taylor8 x := by
  simpa [taylor8] using
    Finset.single_le_sum (f := fun k : ℕ ↦ x ^ k / k.factorial)
      (fun k _ ↦ by positivity) (show 0 ∈ Finset.range 9 by decide)

private theorem exp_eighth (x : ℝ) : Real.exp x = Real.exp (x / 8) ^ 8 := by
  rw [← Real.exp_nat_mul]
  congr 1
  ring

/-- Exact rational enclosures of the exponential at the normalized logit. -/
theorem exp_bounds (a : ℚ) (ha : 0 ≤ a) (ha' : a ≤ 64) :
    1 ≤ (expLower a : ℝ) ∧
      (expLower a : ℝ) ≤ Real.exp ((a : ℝ) / Real.sqrt 128) ∧
      Real.exp ((a : ℝ) / Real.sqrt 128) ≤ (expUpper a : ℝ) := by
  have hs : (11313708 : ℝ) / 1000000 ≤ Real.sqrt 128 :=
    (Real.le_sqrt (by norm_num) (by norm_num)).2 (by norm_num)
  have hs' : Real.sqrt 128 ≤ (11313709 : ℝ) / 1000000 :=
    Real.sqrt_le_iff.2 (by norm_num)
  have ha0 : 0 ≤ (a : ℝ) := by exact_mod_cast ha
  have ha64 : (a : ℝ) ≤ 64 := by exact_mod_cast ha'
  have hlo := one_le_taylor8 (x := a / (11313709 / 1000000) / 8) (by positivity)
  refine ⟨?_, ?_, ?_⟩
  · exact_mod_cast (show 1 ≤ expLower a from one_le_pow₀ hlo)
  · calc
      (expLower a : ℝ) ≤ Real.exp ((a : ℝ) / (11313709 / 1000000)) := by
        rw [exp_eighth, expLower, Rat.cast_pow]
        apply pow_le_pow_left₀ (by exact_mod_cast (le_trans zero_le_one hlo))
        unfold taylor8
        push_cast
        exact Real.sum_le_exp_of_nonneg (by positivity) 9
      _ ≤ Real.exp ((a : ℝ) / Real.sqrt 128) := by gcongr
  · calc
      Real.exp ((a : ℝ) / Real.sqrt 128) ≤
          Real.exp ((a : ℝ) / (11313708 / 1000000)) := by gcongr
      _ ≤ (expUpper a : ℝ) := by
        rw [exp_eighth, expUpper]
        unfold taylor8
        push_cast
        apply pow_le_pow_left₀ (by positivity)
        have h := Real.exp_bound' (x := (a : ℝ) / (11313708 / 1000000) / 8)
          (by positivity) (by linarith) (n := 9) (by decide)
        simpa only [Nat.cast_ofNat, show (9 : ℝ) + 1 = 10 by norm_num] using h

end KVReads.RefineKV.Feedback.Enclosure
