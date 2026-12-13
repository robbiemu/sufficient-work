module

public import KVReads.Li.Cost.Asymptotic.Factors

/-!
# The paid one-level bound at n = m³

The number of tests H and the explicit window bound W are fixed. The
constants below are independent of the history, the queries and the
declared width. Only the last two results require a width schedule.
-/

@[expose] public section

namespace KVReads.Li.Cost

open Filter Asymptotics

noncomputable def paidFactor (H W : ℕ) : ℝ :=
  Index.queryConstant H + setupFactor H * (W+2+sampleFactor H)

theorem paidFactor_nonneg (H W : ℕ) : 0 ≤ paidFactor H W := by
  have := sampleFactor_nonneg H
  exact add_nonneg (Index.queryConstant_nonneg H)
    (mul_nonneg (setupFactor_nonneg H) (by positivity))

theorem paid_power_le (H W m b : ℕ) (hm : 1 ≤ m) :
    paidLimit (m^2) m H b W ≤ powerBound (paidFactor H W) m b 20 := by
  refine (add_le_add (index_power H m b) (extra_power H W m b hm)).trans_eq ?_
  rw [← add_mul, ← add_mul]
  rfl

theorem paid_power (H W : ℕ) :
    ∃ C : ℝ, 0 ≤ C ∧ ∀ m b : ℕ, 1 ≤ m →
      paidLimit (m^2) m H b W ≤ powerBound C m b 20 :=
  ⟨paidFactor H W, paidFactor_nonneg H W, paid_power_le H W⟩

private theorem cubic_nonneg (H W m b : ℕ) (hm : 1 ≤ m) :
    0 ≤ paidLimit (m^2) m H b W := by
  have hc := Index.queryConstant_nonneg H
  have hs := (support_power H W m b hm).1
  exact add_nonneg (mul_nonneg (Nat.cast_nonneg _) (by unfold Index.queryLimit; positivity))
    (mul_nonneg (Nat.cast_nonneg _) hs)

variable {schedule : ℕ → ℕ}

private theorem paid_comparison (H W : ℕ) (schedule : ℕ → ℕ) :
    (fun m => paidLimit (m^2) m H (schedule m) W) =O[atTop]
      fun m => powerBound (paidFactor H W) m (schedule m) 20 := by
  refine IsBigO.of_bound' ?_
  filter_upwards [eventually_ge_atTop 1] with m hm
  have h := paid_power_le H W m (schedule m) hm
  have hn := cubic_nonneg H W m (schedule m) hm
  rw [Real.norm_of_nonneg hn, Real.norm_of_nonneg (hn.trans h)]
  exact h

theorem paid_sublinear (H W : ℕ) (hb : Halfspace.Polylog schedule) :
    (fun m => paidLimit (m^2) m H (schedule m) W) =o[atTop]
      (fun m : ℕ => (m:ℝ)^3) :=
  (paid_comparison H W schedule).trans_isLittleO (power_sublinear _ _ hb)

theorem paid_bigO (H W : ℕ) (hb : Halfspace.Polylog schedule) :
    ∃ a : ℝ, (fun m => paidLimit (m^2) m H (schedule m) W) =O[atTop]
      fun m : ℕ => ((m:ℝ)^3)^(1 - 1 / 1500000 : ℝ) * (Real.log (m:ℝ))^a := by
  obtain ⟨a, ha⟩ := power_bigO (paidFactor H W) 20 hb
  exact ⟨a, (paid_comparison H W schedule).trans ha⟩

end KVReads.Li.Cost
