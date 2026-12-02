module

public import GaugeFloors.Stochastic.Shape
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Strict excess for every finite fixed-axis gauge on the closed manuscript interval. -/

@[expose] public section

namespace GaugeFloors.Stochastic

private theorem clip_pos_bounds {x : ℝ} (hx : 0 < x) :
    0 < clip x ∧ clip x ≤ x ∧ clip x ≤ 1 := by
  simp only [clip, max_eq_right (by linarith : -1 ≤ x)]
  exact ⟨lt_min zero_lt_one hx,min_le_right _ _,min_le_left _ _⟩

private theorem clip_above {x : ℝ} (hx : 79/80 < x) : 79/80 < clip x := by
  exact lt_min (by norm_num) (hx.trans_le (le_max_right _ _))

/-- Once the nearly extremal channel is oriented, the complementary channel
either leaves negative integer slack or has a strictly negative contrast. -/
private theorem complementary {δ R z₀ : ℝ} {c k : Channel} (h : Certificate δ R c k)
    (hδ : 1/4 ≤ δ) (hδ' : δ ≤ 1/3) (hzlo : 4/5 ≤ z₀) (hzhi : z₀ ≤ 1)
    (hzp : (1+δ)*z₀=4*δ)
    (hz : c.clipped.contrast < z₀+1/160) (hk : k.clipped.contrast ≤ 0)
    (hT : 79/80 < c.x₀ ∧ c.x₀ < 81/80)
    (hL : -1/80 < c.x₁ ∧ c.x₁ ≤ 1-z₀)
    (hW : 79/80 < -c.y₁ ∧ -c.y₁ < 81/80)
    (hM : -1/80 < -c.y₀ ∧ -c.y₀ ≤ 1-z₀) :
    1+δ^2-δ*z₀ < R := by
  have hδpos : 0 < δ := by linarith
  have diag (a b : ℝ) (ha : 79/80 < a ∧ a < 81/80)
      (hb : -1/80 < b ∧ b ≤ 1-z₀) :
      0 < (1+δ)/2+a*b ∧ (1+δ)/2+a*b ≤ 331/400 := by
    have lower := mul_nonneg (by linarith : 0 ≤ a) (by linarith : 0 ≤ b+1/80)
    have upper := mul_le_mul_of_nonneg_left hb.2 (by linarith : 0 ≤ a)
    have upper' := mul_le_mul_of_nonneg_right ha.2.le (sub_nonneg.mpr hzhi)
    have hDz := mul_nonneg (sub_nonneg.mpr hzlo) (sub_nonneg.mpr hδ')
    constructor <;> nlinarith only [lower,upper,upper',hδ,ha.2,hzp,hDz]
  have d₀ := diag _ _ hT hM
  have d₁ := diag _ _ hW hL
  have d₀eq := h.diag₀
  have d₁eq := h.diag₁
  have dr : 0 < k.x₀*k.y₁ := by
    nlinarith only [h.off₀₁, hδ', mul_pos (by linarith : 0 < c.x₀) (by linarith : 0 < -c.y₁)]
  have dl : 0 < k.x₀*k.y₀ := by linarith only [d₀.1,d₀eq]
  have dh : 0 < k.x₁*k.y₁ := by linarith only [d₁.1,d₁eq]
  have orient : ∃ k' : Channel, Certificate δ R c k' ∧ k'.clipped.contrast ≤ 0 ∧
      0 < k'.x₀ ∧ 0 < k'.x₁ ∧ 0 < k'.y₀ ∧ 0 < k'.y₁ := by
    rcases (mul_pos_iff.mp dr) with h' | h'
    · refine ⟨k,h,hk,h'.1,pos_of_mul_pos_left dh h'.2.le, pos_of_mul_pos_right dl h'.1.le,h'.2⟩
    · refine ⟨k.neg,h.exchange.negLeft.exchange,by simpa using hk,?_,?_,?_,?_⟩
      all_goals dsimp [Channel.neg]
      · linarith [h'.1]
      · linarith [neg_of_mul_pos_left dh h'.2.le]
      · linarith [neg_of_mul_pos_right dl h'.1.le]
      · linarith [h'.2]
  obtain ⟨l,hl,hlc,hA,ha,hb,hB⟩ := orient
  obtain ⟨hA₀,hAraw,hA₁⟩ := clip_pos_bounds hA
  obtain ⟨hB₀,hBraw,hB₁⟩ := clip_pos_bounds hB
  have hsl := hl.slack₀₁
  have hδz := mul_lt_mul_of_pos_left hz hδpos
  by_cases hπ : clip l.x₀ * clip l.y₁ ≤ 24/25
  · have harm := mul_lt_mul_of_pos_left (clip_above hW.1)
      ((by linarith [clip_above hT.1]) : 0 < clip c.x₀)
    have harm' := mul_lt_mul_of_pos_right (clip_above hT.1) (by norm_num : (0:ℝ)<79/80)
    rw [Channel.clip_neg] at harm
    have loss := mul_nonpos_of_nonneg_of_nonpos hδpos.le hlc
    linarith only [hsl,hδz,harm,harm',hπ,hδ',loss]
  · have hAl : 24/25 < clip l.x₀ := by
      nlinarith only [lt_of_not_ge hπ,mul_le_mul_of_nonneg_left hB₁ hA₀.le]
    have hBl : 24/25 < clip l.y₁ := by
      nlinarith only [lt_of_not_ge hπ,mul_le_mul_of_nonneg_right hA₁ hB₀.le]
    have small (x y : ℝ) (ypos : 0 < y) (hx : 24/25 < x) (hp : x*y ≤ 331/400) :
        clip y < 7/8 := by
      have hy := (clip_pos_bounds ypos).2.1
      have hm := mul_lt_mul_of_pos_right hx ypos
      linarith
    have hbl := small _ _ hb (hAl.trans_le hAraw)
      (by linarith only [d₀.2,hl.diag₀])
    have hal := small _ _ ha (hBl.trans_le hBraw)
      (by linarith only [d₁.2,hl.diag₁])
    have hx : 17/200 < clip l.x₀-clip l.x₁ := by linarith
    have hy : 17/200 < clip l.y₁-clip l.y₀ := by linarith
    have weaken := mul_lt_mul_of_pos_right hx (by linarith : 0 < clip l.y₁-clip l.y₀)
    have weaken' := mul_lt_mul_of_pos_left hy (by norm_num : (0:ℝ) < 17/200)
    have hc : l.clipped.contrast < -(1/160) := by
      dsimp [Channel.contrast,Channel.clipped]
      linarith only [weaken,weaken']
    have hh := mul_lt_mul_of_pos_left hc hδpos
    linarith only [hh,hl.risk,hδz]

theorem Certificate.strict {δ R : ℝ} {c k : Channel} (h : Certificate δ R c k)
    (hlo : 1/4 ≤ δ) (hhi : δ ≤ 1/3) : 1+δ^2-δ*(4*δ/(1+δ)) < R := by
  let z₀ := 4*δ/(1+δ)
  let C := 1/δ-1
  have hδ : 0 < δ := by linarith
  have den : 0 < 1+δ := by linarith
  have hzlo : 4/5 ≤ z₀ := (le_div_iff₀ den).mpr (by linarith)
  have hzhi : z₀ ≤ 1 := (div_le_iff₀ den).mpr (by linarith)
  have hpz : (1+δ)*z₀=4*δ := by dsimp [z₀]; field
  have hC : 2 ≤ C := by dsimp [C]; linarith [(le_div_iff₀ hδ).2 (by linarith : 3*δ≤1)]
  have hCz : (C+2)*z₀=4 := by dsimp [C,z₀]; field_simp; ring
  have hCδ : δ*(C+1)=1 := by dsimp [C]; field
  have hzraw : 2*δ < z₀ := (lt_div_iff₀ den).mpr (by
    nlinarith only [mul_pos hδ (by linarith : 0 < 1-δ)])
  change 1+δ^2-δ*z₀ < R
  by_contra! hrisk
  have must {a b : Channel} (hh : Certificate δ R a b) :
      z₀ ≤ a.clipped.contrast+b.clipped.contrast := by
    by_contra! hx
    linarith only [hh.risk, hrisk,mul_lt_mul_of_pos_left hx hδ]
  obtain ⟨s⟩ := normalize h hδ hCδ (by linarith) hzraw (fun hh ↦ must hh)
  have data : IntervalData C z₀ s.u s.w s.d s.e s.p s.q :=
    ⟨hC,hzlo,hzhi,hCz,s.u_lo.le,s.w_lo.le,s.u_hi,s.w_hi,s.large,s.d_lo,s.e_lo,
      s.p_lo.le,s.q_lo.le,s.p_hi,s.q_hi,s.det⟩
  obtain ⟨hsmall,hT,hL,hW,hM⟩ := data.rigidity
  rw [s.x₀] at hT
  rw [s.x₁] at hL
  rw [← s.contrast] at hsmall
  have hW' : 79/80 < -s.left.y₁ ∧ -s.left.y₁ < 81/80 := by constructor <;> linarith only [s.y₁,hW]
  have hM' : -1/80 < -s.left.y₀ ∧ -s.left.y₀ ≤ 1-z₀ := by constructor <;> linarith only [s.y₀,hM]
  exact (not_lt_of_ge hrisk)
    (complementary s.certificate hlo hhi hzlo hzhi hpz hsmall s.other hT hL hW' hM')

end GaugeFloors.Stochastic
