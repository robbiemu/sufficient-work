module

public import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity

/-! The longer row length and the optimized private-axis charge on the plane. -/

@[expose] public section

noncomputable section

namespace SharedAxes.Plane

open Real Set

/-- Length of the longer row for the nearest-axis angle `x`. -/
def c (a b x : ℝ) : ℝ := sqrt (a ^ 2 * cos x ^ 2 + b ^ 2 * sin x ^ 2)

/-- Entrywise charge after aligning the longer row with a private axis. -/
def fee (a b x : ℝ) : ℝ :=
  c a b x + (a * b + (a ^ 2 - b ^ 2) * sin x * cos x) / c a b x

/-- The expected squared error subtracts the fixed squared Frobenius norm. -/
def d (a b x : ℝ) : ℝ := fee a b x - a ^ 2 - b ^ 2

namespace Cost

theorem arc_subset : Icc (0 : ℝ) (π / 4) ⊆ Ioo (-(π / 2)) (π / 2) := by
  intro x hx
  constructor <;> linarith [hx.1, hx.2, pi_pos]

theorem cos_pos {x : ℝ} (hx : x ∈ Icc 0 (π / 4)) : 0 < cos x :=
  cos_pos_of_mem_Ioo (arc_subset hx)

theorem tan_increasing : StrictMonoOn tan (Icc 0 (π / 4)) :=
  strictMonoOn_tan.mono arc_subset

theorem tan_mem {x : ℝ} (hx : x ∈ Icc 0 (π / 4)) : tan x ∈ Icc (0 : ℝ) 1 := by
  have hπ : 0 ≤ π / 4 := by linarith [pi_pos]
  constructor
  · simpa only [tan_zero] using tan_increasing.monotoneOn (left_mem_Icc.mpr hπ) hx hx.1
  · simpa only [tan_pi_div_four] using tan_increasing.monotoneOn hx (right_mem_Icc.mpr hπ) hx.2

theorem tan_lt_one {x : ℝ} (hx : x ∈ Ioo 0 (π / 4)) : tan x < 1 := by
  have hπ : 0 ≤ π / 4 := hx.1.le.trans hx.2.le
  simpa only [tan_pi_div_four] using
    tan_increasing (Ioo_subset_Icc_self hx) (right_mem_Icc.mpr hπ) hx.2

end Cost

theorem c_sq (a b x : ℝ) : c a b x ^ 2 = a ^ 2 * cos x ^ 2 + b ^ 2 * sin x ^ 2 :=
  Real.sq_sqrt (by positivity)

theorem c_pos {a b x : ℝ} (hb : 0 ≤ b) (hba : b < a) (hx : x ∈ Icc 0 (π / 4)) :
    0 < c a b x := by
  have ha := hb.trans_lt hba
  have hx' := Cost.cos_pos hx
  exact Real.sqrt_pos.2 (by positivity)

theorem d_zero {a b : ℝ} (hb : 0 ≤ b) (hba : b < a) :
    d a b 0 = a + b - a ^ 2 - b ^ 2 := by
  have ha := hb.trans_lt hba
  simp [d, fee, c, Real.sqrt_sq ha.le, ha.ne', mul_comm a b]

theorem d_continuous {a b : ℝ} (hb : 0 ≤ b) (hba : b < a) :
    ContinuousOn (d a b) (Icc 0 (π / 4)) := by
  have hc : Continuous (c a b) := by unfold c; fun_prop
  have hn : Continuous (fun x : ℝ ↦ a * b + (a ^ 2 - b ^ 2) * sin x * cos x) := by
    fun_prop
  exact ((hc.continuousOn.add (hn.continuousOn.div hc.continuousOn
    (fun x hx ↦ (c_pos hb hba hx).ne'))).sub continuousOn_const).sub continuousOn_const

end SharedAxes.Plane
