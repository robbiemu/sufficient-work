module

public import FixedGridQuantization.Determinant
public import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The constant-row-sum floor written in the normalized form used in the fixed-grid manuscript. -/

@[expose] public section

open scoped BigOperators Matrix

namespace FixedGridQuantization

variable {n : Type*} [Fintype n] [DecidableEq n] [Nonempty n]

/-- Any common lower bound on the exact positive channel products is bounded by
the determinant expression, so the same estimate holds for their supremum. -/
theorem constantRows_channel_bound (X Y : Matrix n n ℝ) (hsize : 2 ≤ Fintype.card n)
    (hX : Above X 0) (hY : Above Y 0) {t m : ℝ} (ht : 0 ≤ t) (hm : 0 < m)
    (hfloor : ∀ i j l, t ≤ X i j * Y j l) (hrows : ∀ i, ∑ j, (X * Y) i j = m) :
    let k : ℝ := Fintype.card n
    let normDet := |(m⁻¹ • (X * Y)).det|
    t ≤ (m / k ^ 2) * (1 - normDet ^ ((2 * (Fintype.card n - 1) : ℕ) : ℝ)⁻¹) ^ 2 := by
  let k : ℝ := Fintype.card n
  let p : ℕ := 2 * (Fintype.card n - 1)
  let normDet := |(m⁻¹ • (X * Y)).det|
  change t ≤ (m / k ^ 2) * (1 - normDet ^ (p : ℝ)⁻¹) ^ 2
  have hk : 0 < k := by dsimp [k]; exact_mod_cast Fintype.card_pos
  have hp : 0 < (p : ℝ) := by exact_mod_cast (show 0 < p by dsimp [p]; omega)
  let B : Matrix n n ℝ := m⁻¹ • Y
  have hB : Above B 0 := fun j l ↦ mul_pos (inv_pos.mpr hm) (hY j l)
  have hBfloor (i j l : n) : t / m ≤ X i j * B j l := by
    change t / m ≤ X i j * (m⁻¹ * Y j l)
    have h := div_le_div_of_nonneg_right (hfloor i j l) hm.le
    simpa only [div_eq_mul_inv, mul_assoc, mul_comm (Y j l) m⁻¹] using h
  have hXY : X * B = m⁻¹ • (X * Y) := Matrix.mul_smul _ _ _
  have hrows' (i : n) : ∑ j, (X * B) i j = 1 := by
    rw [hXY]
    simp only [Matrix.smul_apply, smul_eq_mul, ← Finset.mul_sum, hrows, inv_mul_cancel₀ hm.ne']
  have hbound := constantRows_det_bound X B hX hB (div_nonneg ht hm.le) hBfloor hrows'
  rw [hXY, Real.sqrt_one, one_mul] at hbound
  have hcap : k * √(t / m) ≤ 1 := hbound.1
  have hdet : normDet ≤ (1 - k * √(t / m)) ^ p := hbound.2
  have hdroot := Real.rpow_le_rpow (abs_nonneg _) hdet (inv_nonneg.mpr hp.le)
  rw [← Real.rpow_natCast, ← Real.rpow_mul (sub_nonneg.mpr hcap), mul_inv_cancel₀ hp.ne',
    Real.rpow_one] at hdroot
  have hdiv : √(t / m) ≤ (1 - normDet ^ (p : ℝ)⁻¹) / k := by
    apply (le_div_iff₀ hk).mpr
    linarith [mul_comm k (√(t / m))]
  have hsq := pow_le_pow_left₀ (Real.sqrt_nonneg _) hdiv 2
  rw [Real.sq_sqrt (div_nonneg ht hm.le), div_pow] at hsq
  have h := (div_le_iff₀ hm).mp hsq
  exact h.trans_eq (by ring)

end FixedGridQuantization
