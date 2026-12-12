module

public import KVReads.Halfspace.Sampling.Run

/-! The rare exhaustive pass is priced on the same finite tape as the
ordinary attempts. Its expected number of tests is at most 1/m. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

open scoped BigOperators

variable {m s : ℕ} (hm : 0 < m) (hs : s ≤ sampleSize) (check : Draw m s → Bool)
    (hcheck : chance (fun ω => check ω = false) ≤ 1/2)

/-- A deterministic bound for every tape. -/
theorem bill_le (a b : ℕ) (t : Tape m s) :
    bill a b (run hm check t) ≤ bitBudget m s + roundCap m s * a + m^s * b := by
  have h := fallback_tests_le hm check t
  apply Nat.add_le_add_left
  exact Nat.mul_le_mul_right _ (h.trans (by split <;> simp))

include hs hcheck

theorem chance_fallback :
    chance (fun t => (run hm check t).fallback = true) ≤ 1 / (m:ℝ)^(s+1) :=
  (chance_congr (run_fallback_iff hm check)).le.trans (chance_all_fail hm hs check hcheck)

theorem expected_fallback_tests :
    (𝔼 t, ((run hm check t).fallbackTests : ℝ)) ≤ 1 / (m:ℝ) := by
  let P := fun t => (run hm check t).fallback = true
  calc
    _ ≤ 𝔼 t, (if P t then (1:ℝ) else 0) * (m:ℝ)^s := by
      refine Finset.expect_le_expect fun t _ => ?_
      have h := fallback_tests_le hm check t
      by_cases hf : P t
      · rw [ite_eq_left hf, one_mul]
        rw [ite_eq_left hf] at h
        exact_mod_cast h
      · rw [ite_eq_right hf, zero_mul]
        rw [ite_eq_right hf] at h
        exact_mod_cast h
    _ = chance P * (m:ℝ)^s := by rw [← Finset.expect_mul, ← chance_eq_expect]
    _ ≤ (1 / (m:ℝ)^(s+1)) * (m:ℝ)^s := mul_le_mul_of_nonneg_right
      (chance_fallback hm hs check hcheck) (by positivity)
    _ = _ := by rw [pow_succ]; field_simp

/-- Reserve all randomized attempts and charge the exact count of tuple
tests in the fallback branch. Expectations are uniform over the whole tape. -/
theorem expected_bill (a b : ℕ) :
    (𝔼 t, (bill a b (run hm check t) : ℝ)) ≤
      bitBudget m s + (roundCap m s : ℝ) * a + (b:ℝ) / m := by
  simp only [bill, Nat.cast_add, Nat.cast_mul, Finset.expect_add_distrib,
    ← Finset.expect_mul, Fintype.expect_const]
  have h := mul_le_mul_of_nonneg_right (expected_fallback_tests hm hs check hcheck)
    (Nat.cast_nonneg b)
  rw [one_div, inv_mul_eq_div] at h
  exact add_le_add_right h _

/-- A tuple charge linear in the node size leaves its per-row allowance
as the entire expected extra cost of the exhaustive fallback. -/
theorem expected_bill_linear (a b : ℕ) :
    (𝔼 t, (bill (m*a) (m*b) (run hm check t) : ℝ)) ≤
      ((bitBudget m s + roundCap m s * (m*a) + b : ℕ) : ℝ) := by
  refine (expected_bill hm hs check hcheck _ _).trans ?_
  push_cast
  rw [mul_div_cancel_left₀ _ (by positivity : (m:ℝ) ≠ 0)]

end KVReads.Halfspace.Sampling
