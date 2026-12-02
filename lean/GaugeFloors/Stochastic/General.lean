module

public import GaugeFloors.Stochastic.Shape
public import Mathlib.Analysis.Real.Sqrt
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The radical lower bound for all 0 < δ < 1, including outside the exact-infimum interval. -/

@[expose] public section

namespace GaugeFloors.Stochastic

noncomputable def contrastLimit (δ : ℝ) : ℝ :=
  let C := 1/δ-1
  ((√(4+6*C)-2)/C)^2

private theorem radicalLimit {C z : ℝ} (hC : 0 < C) (hz : 0 ≤ z)
    (h : C*z+4*√z ≤ 6) : z ≤ ((√(4+6*C)-2)/C)^2 := by
  let r := (√(4+6*C)-2)/C
  have hsq := Real.sq_sqrt (by linarith : 0 ≤ 4+6*C)
  have hroot := Real.sqrt_nonneg (4+6*C)
  have gt : 2 < √(4+6*C) := by
    by_contra! h'
    nlinarith only [hsq,hC,(sq_le_sq₀ hroot (by norm_num : (0:ℝ)≤2)).mpr h']
  have hr : 0 < r := div_pos (sub_pos.mpr gt) hC
  have eq : C*r^2+4*r=6 := by
    dsimp [r]
    field_simp [hC.ne']
    linarith only [show √(4+C*6)^2=4+C*6 by simpa only [mul_comm 6 C] using hsq]
  have bound : √z ≤ r := by
    by_contra! hn
    have hh := mul_lt_mul_of_pos_left ((sq_lt_sq₀ hr.le (Real.sqrt_nonneg z)).2 hn) hC
    rw [Real.sq_sqrt hz] at hh
    linarith only [h,hh,eq,hn]
  simpa [Real.sq_sqrt hz] using (sq_le_sq₀ (Real.sqrt_nonneg z) hr.le).mpr bound

theorem Certificate.general {δ R : ℝ} {c k : Channel} (h : Certificate δ R c k)
    (hδ : 0 < δ) (hδ' : δ < 1) : 1+δ^2-δ*contrastLimit δ ≤ R := by
  let z₀ := 4*δ/(1+δ)
  let C := 1/δ-1
  have den : 0 < 1+δ := by linarith
  have hC : 0 < C := by dsimp [C]; linarith [(lt_div_iff₀ hδ).2 (by linarith : 1*δ<1)]
  have hCz : (C+2)*z₀=4 := by dsimp [C,z₀]; field_simp; ring
  have hCδ : δ*(C+1)=1 := by dsimp [C]; field
  have hz : 0 < z₀ := div_pos (by positivity) den
  have hzraw : 2*δ < z₀ := (lt_div_iff₀ den).mpr (by
    nlinarith only [mul_pos hδ (sub_pos.mpr hδ')])
  have hzH : z₀ ≤ contrastLimit δ := by
    apply radicalLimit hC hz.le
    nlinarith only [hCz,Real.sq_sqrt hz.le,sq_nonneg (√z₀-1)]
  by_contra! hrisk
  have must {a b : Channel} (hh : Certificate δ R a b) :
      contrastLimit δ < a.clipped.contrast+b.clipped.contrast := by
    by_contra! hx
    linarith only [hh.risk,hrisk,mul_le_mul_of_nonneg_left hx hδ.le]
  obtain ⟨s⟩ := normalize h hδ hCδ hz hzraw (fun hh ↦ hzH.trans (must hh).le)
  have zpos := mul_nonneg s.u_lo.le s.w_lo.le
  have sumsq : 0 ≤ s.u+s.w := by linarith [s.u_lo,s.w_lo]
  have amgm : 2*√(s.u*s.w) ≤ s.u+s.w := by
    apply (sq_le_sq₀ (by positivity) sumsq).mp
    nlinarith only [Real.sq_sqrt zpos,sq_nonneg (s.u-s.w)]
  have bound : s.u*s.w ≤ contrastLimit δ :=
    radicalLimit hC zpos (by linarith only [s.rectangle hC.le hCz,amgm])
  linarith only [s.contrast,s.other,must s.certificate,bound]

end GaugeFloors.Stochastic
