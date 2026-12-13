module

public import KVReads.Halfspace.Growth

/-!
# Growth at full blocks

There are m² blocks of m rows. Summing the integer reader's charge gives
a power of m with exponent 2 + α. The gap to the cubic input length
absorbs any fixed polynomial in a polylogarithmic width schedule.
-/

@[expose] public section

namespace KVReads.Li.Cost

open Filter Asymptotics

noncomputable def powerBound (C : ℝ) (m b : ℕ) (d : ℕ) : ℝ :=
  C * (m:ℝ)^(2 + Halfspace.alpha) * ((b + m.size + 1 : ℕ):ℝ)^d

theorem square_mul_alpha (m : ℕ) :
    (m:ℝ)^2 * (m:ℝ)^Halfspace.alpha = (m:ℝ)^(2 + Halfspace.alpha) := by
  rw [Real.rpow_add_of_nonneg (Nat.cast_nonneg m) (by norm_num) Halfspace.alpha_pos.le,
    Real.rpow_two]

theorem square_le_power {m : ℕ} (hm : 1 ≤ m) :
    (m:ℝ)^2 ≤ (m:ℝ)^(2 + Halfspace.alpha) := by
  rw [← square_mul_alpha]
  exact le_mul_of_one_le_right (by positivity) (Halfspace.one_le_potential hm)

theorem cubic_power (m : ℕ) :
    (m:ℝ)^(2 + Halfspace.alpha) = ((m:ℝ)^3)^(1 - 1 / 1500000 : ℝ) := by
  rw [← Real.rpow_natCast_mul (Nat.cast_nonneg m)]
  congr 1
  norm_num [Halfspace.alpha]

variable {schedule : ℕ → ℕ}

theorem power_bigO (C : ℝ) (d : ℕ) (hb : Halfspace.Polylog schedule) :
    ∃ a : ℝ, (fun m => powerBound C m (schedule m) d) =O[atTop]
      fun m : ℕ => ((m:ℝ)^3)^(1 - 1 / 1500000 : ℝ) * (Real.log (m:ℝ))^a := by
  obtain ⟨a, hw⟩ := hb.power d
  have h := (isBigO_refl (fun m : ℕ => (m:ℝ)^(2 + Halfspace.alpha)) atTop).mul hw
  refine ⟨a, (h.const_mul_left C).congr' (Eventually.of_forall fun m => ?_)
    (Eventually.of_forall fun m => ?_)⟩
  · exact (mul_assoc _ _ _).symm
  · exact congrArg (fun x : ℝ => x * (Real.log (m:ℝ))^a) (cubic_power m)

theorem power_sublinear (C : ℝ) (d : ℕ) (hb : Halfspace.Polylog schedule) :
    (fun m => powerBound C m (schedule m) d) =o[atTop] (fun m : ℕ => (m:ℝ)^3) := by
  obtain ⟨a, hw⟩ := hb.power d
  have hlog : (fun m : ℕ => (Real.log (m:ℝ))^a) =o[atTop]
      (fun m => (m:ℝ)^(1 - Halfspace.alpha)) :=
    (isLittleO_log_rpow_rpow_atTop a (sub_pos.mpr Halfspace.alpha_lt_one)).comp_tendsto
      tendsto_natCast_atTop_atTop
  have h := (hw.trans_isLittleO hlog).mul_isBigO
    (isBigO_refl (fun m : ℕ => (m:ℝ)^(2 + Halfspace.alpha)) atTop)
  refine (h.const_mul_left C).congr' (Eventually.of_forall fun m => ?_) ?_
  · unfold powerBound
    ring
  · filter_upwards [eventually_ge_atTop 1] with m hm
    have hm' : (0:ℝ) < m := by exact_mod_cast hm
    rw [← Real.rpow_add hm',
      show 1 - Halfspace.alpha + (2 + Halfspace.alpha) = ((3:ℕ):ℝ) by push_cast; ring,
      Real.rpow_natCast]

end KVReads.Li.Cost
