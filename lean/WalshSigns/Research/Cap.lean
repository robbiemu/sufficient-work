module

public import Mathlib.Analysis.Convex.Mul
public import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Order.Ring.Pow
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! A polynomial charge for block energies in the scan-plus-bank selector.
Only the indicated interval is used. The polynomial need not be a cap outside it. -/

@[expose] public section
noncomputable section

namespace WalshSigns.CappedEnergy

/-- The charge has slope one at zero and saturates at height `η` on its interval. -/
structure Cap where
  η : ℝ
  N : ℕ
  pos : 0 < η
  degree : 0 < N

namespace Cap

variable (p : Cap)

def limit : ℝ := p.N * p.η

theorem limit_pos : 0 < p.limit := mul_pos (by exact_mod_cast p.degree) p.pos

def F (v : ℝ) : ℝ := p.η * (1 - (1 - v / p.limit) ^ p.N)

def f (z : ℝ) : ℝ := p.F (z ^ 2)

@[simp] theorem F_zero : p.F 0 = 0 := by simp [F]

@[simp] theorem f_neg (z : ℝ) : p.f (-z) = p.f z := by simp [f]

theorem bounds {v : ℝ} (hv : 0 ≤ v) (hv' : v ≤ p.limit) :
    0 ≤ p.F v ∧ p.F v ≤ p.η ∧ p.F v ≤ v := by
  have ht : 0 ≤ v / p.limit := div_nonneg hv p.limit_pos.le
  have ht' : v / p.limit ≤ 1 := (div_le_one p.limit_pos).mpr hv'
  have hs := sub_nonneg.mpr ht'
  refine ⟨mul_nonneg p.pos.le (sub_nonneg.mpr (pow_le_one₀ hs (by linarith))), ?_, ?_⟩
  · exact mul_le_of_le_one_right p.pos.le (sub_le_self _ (pow_nonneg hs _))
  · have h := one_add_mul_le_pow (a := -(v / p.limit)) (by linarith) p.N
    rw [← sub_eq_add_neg] at h
    calc
      p.F v ≤ p.η * (p.N * (v / p.limit)) := mul_le_mul_of_nonneg_left (by linarith) p.pos.le
      _ = p.limit * (v / p.limit) := by unfold limit; ring
      _ = v := mul_div_cancel₀ _ p.limit_pos.ne'

/-- The cap detects a large square even at the threshold. -/
theorem half_le {v : ℝ} (hv : p.η ≤ v) (hv' : v ≤ p.limit) : p.η / 2 ≤ p.F v := by
  let t := v / p.limit
  have ht : 0 ≤ t := div_nonneg (p.pos.le.trans hv) p.limit_pos.le
  have ht' : t ≤ 1 := (div_le_one p.limit_pos).mpr hv'
  have hN : 1 ≤ p.N * t := by
    rw [show t = v / p.limit from rfl, ← mul_div_assoc, one_le_div p.limit_pos]
    exact mul_le_mul_of_nonneg_left hv (Nat.cast_nonneg _)
  have h₂ : 2 ≤ (1 + t) ^ p.N :=
    le_trans (by linarith) (one_add_mul_le_pow (a := t) (by linarith) p.N)
  have hprod : (1 - t) ^ p.N * 2 ≤ 1 := by
    calc
      _ ≤ (1 - t) ^ p.N * (1 + t) ^ p.N :=
        mul_le_mul_of_nonneg_left h₂ (pow_nonneg (sub_nonneg.mpr ht') _)
      _ ≤ 1 := by
        rw [← mul_pow]
        exact pow_le_one₀ (mul_nonneg (by linarith) (by linarith)) (by nlinarith)
  rw [F, show p.η / 2 = p.η * (1 / 2) by ring]
  exact mul_le_mul_of_nonneg_left (by change (1 : ℝ) / 2 ≤ 1 - (1 - t) ^ p.N; linarith) p.pos.le

/-- Concavity on the working interval, with arbitrary barycentric weights. -/
theorem concave {v w a b : ℝ} (hv : v ≤ p.limit) (hw : w ≤ p.limit)
    (ha : 0 ≤ a) (hb : 0 ≤ b) (hab : a + b = 1) :
    a * p.F v + b * p.F w ≤ p.F (a * v + b * w) := by
  have hv' := sub_nonneg.mpr ((div_le_one p.limit_pos).mpr hv)
  have hw' := sub_nonneg.mpr ((div_le_one p.limit_pos).mpr hw)
  have h := (convexOn_pow (𝕜 := ℝ) p.N).2
    (Set.mem_Ici.mpr hv') (Set.mem_Ici.mpr hw') ha hb hab
  simp only [smul_eq_mul] at h
  rw [show a * (1 - v / p.limit) + b * (1 - w / p.limit) =
      1 - (a * v + b * w) / p.limit by
    calc
      _ = a + b - (a * v + b * w) / p.limit := by ring
      _ = _ := by rw [hab]] at h
  unfold F
  linarith only [mul_le_mul_of_nonneg_left h p.pos.le, congrArg (p.η * ·) hab]

theorem subadd {v w : ℝ} (hv : 0 ≤ v) (hw : 0 ≤ w) (hvw : v + w ≤ p.limit) :
    p.F (v + w) ≤ p.F v + p.F w := by
  rcases (add_nonneg hv hw).eq_or_lt with hzero | hpos
  · have : v = 0 := by linarith
    simp [this]
  have a := div_nonneg hv hpos.le
  have b := div_nonneg hw hpos.le
  have ab : v / (v + w) + w / (v + w) = 1 := by rw [← add_div, div_self hpos.ne']
  have h₁ := p.concave hvw p.limit_pos.le a b ab
  have h₂ := p.concave hvw p.limit_pos.le b a ((add_comm _ _).trans ab)
  simp only [F_zero, mul_zero, add_zero, div_mul_cancel₀ _ hpos.ne'] at h₁ h₂
  calc
    _ = (v / (v + w) + w / (v + w)) * p.F (v + w) := by rw [ab, one_mul]
    _ ≤ _ := by rw [add_mul]; exact add_le_add h₁ h₂

/-- Both possible parents must be in range. The signs of the children are arbitrary. -/
theorem pair_mean (x y : ℝ) (hp : (x + y) ^ 2 ≤ p.limit) (hm : (x - y) ^ 2 ≤ p.limit) :
    (p.f (x + y) + p.f (x - y)) / 2 ≤ p.f x + p.f y := by
  have h := p.concave hp hm (a := 1 / 2) (b := 1 / 2) (by linarith)
    (by linarith) (by linarith)
  rw [show 1 / 2 * (x + y) ^ 2 + 1 / 2 * (x - y) ^ 2 = x ^ 2 + y ^ 2 by ring] at h
  unfold f
  exact le_trans (by linarith) (p.subadd (sq_nonneg x) (sq_nonneg y) (by linarith))

end Cap
end WalshSigns.CappedEnergy
