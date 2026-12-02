module

public import GaugeFloors.Stochastic.Law
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Quantitative rigidity of a nearly extremal positive contrast on δ ∈ [1/4,1/3]. -/

@[expose] public section

namespace GaugeFloors.Stochastic

/-- The clipped image of an interval inside [-1,1] cannot have length greater
than its original length or greater than the distance from either opposite endpoint. -/
theorem intervalLimits (p d : ℝ) (hd : 0 ≤ d) (hu : 0 < clip (p+d)-clip (p-d)) :
    clip (p+d)-clip (p-d) ≤ 2*d ∧ |p| ≤ 1+d-(clip (p+d)-clip (p-d)) := by
  simp only [clip, min_def, max_def] at hu ⊢
  split_ifs at * <;> rw [abs_le] <;> exact ⟨by linarith, by constructor <;> linarith⟩

/-- A rational form of the AM-GM estimate used twice below. -/
private theorem sum_gt {u w z : ℝ} (hz : 4/5 ≤ z) (hz' : z ≤ 1)
    (hu : 0 ≤ u) (hw : 0 ≤ w) (hp : z ≤ u*w) : 1+z-1/80 < u+w := by
  have hsq : (1-z)^2 ≤ (1/5:ℝ)^2 :=
    (sq_le_sq₀ (by linarith) (by norm_num)).2 (by linarith)
  by_contra! h
  have bound := (sq_le_sq₀ (add_nonneg hu hw) (by linarith : 0 ≤ 1+z-1/80)).2 h
  nlinarith only [bound,sq_nonneg (u-w),hp,hsq,hz]

/-- The rectangle of possible half-lengths for a single channel. The determinant
identity bounds the product of the two center offsets. -/
structure IntervalData (C z₀ u w d b P Q : ℝ) : Prop where
  C_lo : 2 ≤ C
  z_lo : 4/5 ≤ z₀
  z_hi : z₀ ≤ 1
  parameter : (C+2)*z₀=4
  u_lo : 0 ≤ u
  w_lo : 0 ≤ w
  u_hi : u ≤ 2
  w_hi : w ≤ 2
  z_large : z₀ ≤ u*w
  d_lo : u/2 ≤ d
  b_lo : w/2 ≤ b
  p_lo : 0 ≤ P
  q_lo : 0 ≤ Q
  p_hi : P ≤ 1+d-u
  q_hi : Q ≤ 1+b-w
  determinant : (C+1)*d*b = 1/2+P*Q

theorem IntervalData.rigidity {C z₀ u w d b P Q : ℝ} (h : IntervalData C z₀ u w d b P Q) :
    u*w < z₀+1/160 ∧
    (79/80 < P+d ∧ P+d < 81/80) ∧ (-1/80 < P-d ∧ P-d ≤ 1-z₀) ∧
    (79/80 < Q+b ∧ Q+b < 81/80) ∧ (-1/80 < Q-b ∧ Q-b ≤ 1-z₀) := by
  obtain ⟨hC,hlo,hhi,hpar,hu,hw,hu',hw',hz,hd,hb,hP,hQ,hP',hQ',hdet⟩ := h
  have huθ : z₀/2 ≤ u := by nlinarith [mul_le_mul_of_nonneg_left hw' hu]
  have hwθ : z₀/2 ≤ w := by nlinarith [mul_le_mul_of_nonneg_right hu' hw]
  let F := C*d*b-(1-w)*d-(1-u)*b-(1-u)*(1-w)-1/2
  let F₀ := (C*(u*w)+2*(u+w)-6)/4
  let D := d-u/2
  let B := b-w/2
  have hD : 0 ≤ D := sub_nonneg.mpr hd
  have hB : 0 ≤ B := sub_nonneg.mpr hb
  have hC' : 0 ≤ C := by linarith
  have hF : F ≤ 0 := by
    have hm := mul_le_mul hP' hQ' hQ (hP.trans hP')
    dsimp [F]
    linarith only [hm,hdet]
  have expand : F = F₀+D*((C/2+1)*w-1)+B*((C/2+1)*u-1)+C*D*B := by
    dsimp [F,F₀,D,B]
    ring
  have slope (v : ℝ) (hv : z₀/2 ≤ v) : 0 ≤ (C/2+1)*v-1 := by
    nlinarith only [hpar,mul_nonneg (by linarith : 0 ≤ C+2) (sub_nonneg.mpr hv)]
  have hDB := mul_nonneg (mul_nonneg hC' hD) hB
  have hF₀ : F₀ ≤ F := by
    linarith only [expand,mul_nonneg hD (slope w hwθ),mul_nonneg hB (slope u huθ),hDB]
  have hsum : u+w ≤ 1+z₀ := by
    dsimp [F₀] at hF₀
    nlinarith only [hF,hF₀,hpar,mul_le_mul_of_nonneg_left hz hC']
  have hpair : 0 ≤ (u-1)*(w-1) := by nlinarith only [hsum,hz]
  have u1 : u ≤ 1 := by
    by_contra! hh
    have wh : 1 ≤ w := by
      by_contra! h'
      exact (not_lt_of_ge hpair) (mul_neg_of_pos_of_neg (by linarith) (by linarith))
    linarith
  have w1 : w ≤ 1 := by
    by_contra! hh
    have uh : 1 ≤ u := by
      by_contra! h'
      exact (not_lt_of_ge hpair) (mul_neg_of_neg_of_pos (by linarith) (by linarith))
    linarith
  have uz : z₀ ≤ u := by nlinarith only [hz,mul_le_mul_of_nonneg_left w1 hu]
  have wz : z₀ ≤ w := by nlinarith only [hz,mul_le_mul_of_nonneg_right u1 hw]
  have z1 : u*w ≤ 1 := by nlinarith only [mul_le_mul u1 w1 hw zero_le_one]
  have Fsmall : -(1/160:ℝ) < F₀ := by
    dsimp [F₀]
    linarith only [sum_gt hlo hhi hu hw hz,mul_le_mul_of_nonneg_left hz hC',hpar]
  have zsmall : u*w < z₀+1/160 := by
    have hs := sum_gt (hlo.trans hz) z1 hu hw (le_refl (u*w))
    dsimp [F₀] at hF₀
    nlinarith only [hs,hF,hF₀,hpar,mul_nonneg (sub_nonneg.mpr hC) (sub_nonneg.mpr hz)]
  have slope' (v : ℝ) (hv : z₀ ≤ v) : 1 ≤ (C/2+1)*v-1 := by
    nlinarith only [hpar,mul_nonneg (by linarith : 0 ≤ C+2) (sub_nonneg.mpr hv)]
  have dsmall := mul_le_mul_of_nonneg_left (slope' w wz) hD
  have bsmall := mul_le_mul_of_nonneg_left (slope' u uz) hB
  have small : D+B < 1/160 := by linarith only [expand,Fsmall,hF,hDB,dsmall,bsmall]
  have gap : (1+d-u)*(1+b-w)-P*Q = -F := by dsimp [F]; linarith only [hdet]
  have pgap : 1+d-u-P < 1/80 := by
    have h₁ := mul_nonneg hP (sub_nonneg.mpr hQ')
    have h₂ := mul_nonneg (sub_nonneg.mpr hP') (by linarith only [hb,w1] : 0 ≤ 1+b-w-1/2)
    nlinarith only [h₁,h₂,gap,Fsmall,hF₀]
  have qgap : 1+b-w-Q < 1/80 := by
    have h₁ := mul_nonneg hQ (sub_nonneg.mpr hP')
    have h₂ := mul_nonneg (sub_nonneg.mpr hQ') (by linarith only [hd,u1] : 0 ≤ 1+d-u-1/2)
    nlinarith only [h₁,h₂,gap,Fsmall,hF₀]
  dsimp [D,B] at hD hB small
  exact ⟨zsmall, ⟨by linarith,by linarith⟩, ⟨by linarith,by linarith⟩,
    ⟨by linarith,by linarith⟩, ⟨by linarith,by linarith⟩⟩

end GaugeFloors.Stochastic
