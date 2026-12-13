module

public import KVReads.Halfspace.Call
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics

/-!
# Uniform growth in the prefix length and input precision

Widths are measured in bits. A single schedule bounds the input lengths,
not the score spread, the query strategy or the writer's tape. Its exponent
can be any fixed real number. All logarithms here are natural.
-/

@[expose] public section

namespace KVReads.Halfspace

open Filter Asymptotics

/-- The schedule may start after an arbitrary finite prefix. -/
def Polylog (B : ℕ → ℕ) : Prop :=
  ∃ C c : ℝ, 0 ≤ C ∧ ∀ᶠ n : ℕ in atTop, (B n:ℝ) ≤ C * (1 + Real.log (n+1))^c

theorem polylog_fixed (k : ℕ) : Polylog (fun _ => k) :=
  ⟨k, 0, by positivity, Eventually.of_forall fun _ => by simp⟩

private theorem size_log {n : ℕ} (hn : 0 < n) : (n.size:ℝ) ≤ 1 + 2 * Real.log n := by
  have hs := Nat.size_pos.mpr hn
  have hp : (2:ℝ)^(n.size-1) ≤ n := by
    exact_mod_cast Nat.lt_size.mp (show n.size-1 < n.size by omega)
  have hl := Real.log_le_log (by positivity) hp
  rw [Real.log_pow, Nat.cast_sub hs, Nat.cast_one] at hl
  have hu : (1:ℝ) ≤ n.size := by exact_mod_cast hs
  have h2 : 1/2 ≤ Real.log 2 := by linarith [Real.log_two_gt_d9]
  nlinarith [mul_le_mul_of_nonneg_left h2 (sub_nonneg.mpr hu)]

private theorem log_step {x : ℝ} (h : 2 ≤ x) (hl : 1 ≤ Real.log x) :
    1 + Real.log (x+1) ≤ 3 * Real.log x := by
  have h' : x+1 ≤ x^2 := by nlinarith
  have ht := Real.log_le_log (by linarith) h'
  rw [Real.log_pow] at ht
  norm_num at ht
  linarith

variable {B : ℕ → ℕ}

/-- The width factor that actually occurs in all three bills. -/
theorem Polylog.width (hb : Polylog B) :
    ∃ a : ℝ, (fun n => ((B n + n.size + 1 : ℕ):ℝ)) =O[atTop]
      fun n => (Real.log (n:ℝ))^a := by
  obtain ⟨C, c, hc, hb⟩ := hb
  let a := max c 1
  have ha : 1 ≤ a := le_max_right _ _
  refine ⟨a, IsBigO.of_bound (C * 3^a + 4) ?_⟩
  have tend : Tendsto (fun n : ℕ => Real.log n) atTop atTop :=
    Real.tendsto_log_atTop.comp tendsto_natCast_atTop_atTop
  filter_upwards [hb, eventually_ge_atTop 2, tend.eventually (eventually_ge_atTop 1)]
    with n h hn hl
  have hn' : (2:ℝ) ≤ n := by exact_mod_cast hn
  have hy : 1 ≤ 1 + Real.log (n+1) := by
    have := Real.log_nonneg (show 1 ≤ (n:ℝ)+1 by linarith)
    linarith
  have hL : 0 ≤ Real.log n := by linarith
  have hu : (B n:ℝ) ≤ C * (3^a * (Real.log n)^a) := by
    rw [← Real.mul_rpow (by norm_num) hL]
    exact h.trans (mul_le_mul_of_nonneg_left
      ((Real.rpow_le_rpow_of_exponent_le hy (le_max_left c 1)).trans
        (Real.rpow_le_rpow (by linarith) (log_step hn' hl) (by linarith))) hc)
  have hx : Real.log n ≤ Real.log n ^ a := by
    simpa only [Real.rpow_one] using Real.rpow_le_rpow_of_exponent_le hl ha
  rw [Real.norm_of_nonneg (by positivity), Real.norm_of_nonneg (Real.rpow_nonneg hL _)]
  push_cast
  linarith [size_log (show 0 < n by omega)]

theorem Polylog.power (hb : Polylog B) (k : ℕ) :
    ∃ a : ℝ, (fun n => ((B n + n.size + 1 : ℕ):ℝ)^k) =O[atTop]
      fun n => (Real.log (n:ℝ))^a := by
  obtain ⟨a, hw⟩ := hb.width
  refine ⟨a * (k:ℝ), (hw.pow k).congr' EventuallyEq.rfl ?_⟩
  filter_upwards [eventually_ge_atTop 1] with n hn
  have hl := Real.log_nonneg (show (1:ℝ) ≤ (n:ℝ) by exact_mod_cast hn)
  exact (Real.rpow_mul_natCast hl a k).symm

/-- A uniform sublinear majorant, independent of all queries and all
construction tapes, at each fixed number of heads. -/
theorem call_sublinear (H : ℕ) (hb : Polylog B) :
    (fun n => callLimit H n (B n)) =o[atTop] (fun n : ℕ => (n:ℝ)) := by
  obtain ⟨a, hw⟩ := hb.power 6
  have hlog : (fun n : ℕ => (Real.log (n:ℝ))^a) =o[atTop]
      (fun n => (n:ℝ)^(1-alpha)) :=
    (isLittleO_log_rpow_rpow_atTop a (sub_pos.mpr alpha_lt_one)).comp_tendsto
      tendsto_natCast_atTop_atTop
  have h := (hw.trans_isLittleO hlog).mul_isBigO
    (isBigO_refl (fun n : ℕ => (n:ℝ)^alpha) atTop)
  refine (h.const_mul_left (callConstant H)).congr' (Eventually.of_forall fun n => ?_) ?_
  · unfold callLimit
    ring
  · filter_upwards [eventually_ge_atTop 1] with n hn
    have hn' : (0:ℝ) < n := by exact_mod_cast hn
    rw [← Real.rpow_add hn', sub_add_cancel, Real.rpow_one]

end KVReads.Halfspace
