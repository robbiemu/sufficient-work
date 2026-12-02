module

public import GaugeFloors.Stochastic.Contrast
public import GaugeFloors.Stochastic.Interval
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! Normalize the channel with the larger raw contrast. The resulting interval
bounds feed both the full-ray estimate and its strict refinement. -/

@[expose] public section

namespace GaugeFloors.Stochastic

/-- The determinant identity selects opposite nonzero centers. Joint sign changes,
common axis interchange, and exchanging channels preserve every certificate. -/
private theorem orientPositive {δ R : ℝ} {c k : Channel} (h : Certificate δ R c k)
    (hδ : 0 < δ) (hc : 2*δ < c.contrast) :
    ∃ a b : Channel, Certificate δ R a b ∧ 2*δ < a.contrast ∧
      0 < a.x₀+a.x₁ ∧ a.y₀+a.y₁ < 0 ∧ a.x₁ < a.x₀ ∧ a.y₁ < a.y₀ := by
  have hdet := h.determinantIdentity
  have prod : (c.x₀+c.x₁)*(c.y₀+c.y₁) < 0 := by
    unfold Channel.contrast at hc
    by_contra! hn
    nlinarith only [hdet,hc,mul_nonneg hδ.le hn]
  have sign : ∃ a : Channel, Certificate δ R a k ∧ 2*δ < a.contrast ∧
      0 < a.x₀+a.x₁ ∧ a.y₀+a.y₁ < 0 := by
    rcases mul_neg_iff.mp prod with hp | hp
    · exact ⟨c,h,hc,hp.1,hp.2⟩
    · exact ⟨c.neg,h.negLeft,by simpa using hc,by dsimp [Channel.neg]; linarith [hp.1],
        by dsimp [Channel.neg]; linarith [hp.2]⟩
  obtain ⟨a,hh,ha,hp,hq⟩ := sign
  have hdiff : 0 < (a.x₀-a.x₁)*(a.y₀-a.y₁) := by change 0 < a.contrast; linarith
  rcases mul_pos_iff.mp hdiff with hpos | hneg
  · exact ⟨a,k,hh,ha,hp,hq,by linarith [hpos.1],by linarith [hpos.2]⟩
  · refine ⟨a.swap,k.swap,hh.swap,by simpa using ha,?_,?_,?_,?_⟩
    all_goals dsimp [Channel.swap]; linarith [hneg.1,hneg.2]

/-- Opposite centers and like-signed differences of the oriented channel. -/
structure Shape (δ R C z₀ : ℝ) where
  left : Channel
  right : Channel
  certificate : Certificate δ R left right
  other : right.clipped.contrast ≤ 0
  u : ℝ
  w : ℝ
  d : ℝ
  e : ℝ
  p : ℝ
  q : ℝ
  contrast : left.clipped.contrast = u*w
  large : z₀ ≤ u*w
  u_lo : 0 < u
  w_lo : 0 < w
  u_hi : u ≤ 2
  w_hi : w ≤ 2
  d_lo : u/2 ≤ d
  e_lo : w/2 ≤ e
  p_lo : 0 < p
  q_lo : 0 < q
  p_hi : p ≤ 1+d-u
  q_hi : q ≤ 1+e-w
  det : (C+1)*d*e=1/2+p*q
  x₀ : p+d=left.x₀
  x₁ : p-d=left.x₁
  y₀ : -q+e=left.y₀
  y₁ : -q-e=left.y₁

theorem normalize {δ R C z₀ : ℝ} {c k : Channel} (h : Certificate δ R c k)
    (hδ : 0 < δ) (hCδ : δ*(C+1)=1) (hzpos : 0 < z₀) (hzraw : 2*δ < z₀)
    (must : ∀ {a b : Channel}, Certificate δ R a b → z₀ ≤ a.clipped.contrast+b.clipped.contrast) :
    Nonempty (Shape δ R C z₀) := by
  have big : 2*δ < c.contrast ∨ 2*δ < k.contrast := by
    by_contra! hn
    have bc := c.contrast_between
    have bk := k.contrast_between
    have hc : 0 ≤ c.contrast := by linarith [h.contrasts,hn.2]
    have hk : 0 ≤ k.contrast := by linarith [h.contrasts,hn.1]
    rw [max_eq_right hc] at bc
    rw [max_eq_right hk] at bk
    linarith only [bc.2,bk.2,must h,h.contrasts,hzraw]
  have oriented := big.elim (orientPositive h hδ) (orientPositive h.exchange hδ)
  obtain ⟨a,b,hh,ha,hP,hQ,hx,hy⟩ := oriented
  have hb : b.contrast < 0 := by linarith [hh.contrasts]
  have hbc := b.contrast_between
  rw [max_eq_left hb.le] at hbc
  let u := clip a.x₀-clip a.x₁
  let w := clip a.y₀-clip a.y₁
  let p := (a.x₀+a.x₁)/2
  let q := -(a.y₀+a.y₁)/2
  let d := (a.x₀-a.x₁)/2
  let e := (a.y₀-a.y₁)/2
  have huv := Channel.clip_diff hx.le
  have hwv := Channel.clip_diff hy.le
  have hz : z₀ ≤ u*w := by
    change z₀ ≤ a.clipped.contrast
    linarith only [must hh,hbc.2]
  have up : 0 < u := by
    by_contra! h'
    have hm := mul_nonpos_of_nonpos_of_nonneg h' hwv.1
    linarith only [hz,hzpos,hm]
  have wp : 0 < w := by
    by_contra! h'
    have hm := mul_nonpos_of_nonneg_of_nonpos up.le h'
    linarith only [hz,hzpos,hm]
  have pd : p+d=a.x₀ := by dsimp [p,d]; ring
  have pl : p-d=a.x₁ := by dsimp [p,d]; ring
  have qm : -q+e=a.y₀ := by dsimp [q,e]; ring
  have qw : -q-e=a.y₁ := by dsimp [q,e]; ring
  have ppos : 0 < p := by dsimp [p]; linarith
  have qpos : 0 < q := by dsimp [q]; linarith
  have phd := intervalLimits p d (by dsimp [d]; linarith) (by rwa [pd,pl])
  have qhe := intervalLimits (-q) e (by dsimp [e]; linarith) (by rwa [qm,qw])
  rw [pd,pl,abs_of_pos ppos] at phd
  rw [qm,qw,abs_neg,abs_of_pos qpos] at qhe
  have det : (C+1)*d*e=1/2+p*q := by
    apply (mul_right_inj' hδ.ne').mp
    have eq : 2*(δ*p*(-q)+d*e)=δ := by
      dsimp [p,q,d,e]
      linarith only [hh.determinantIdentity]
    have hs := congrArg (fun r : ℝ ↦ (d*e)*r) hCδ
    linarith only [eq,hs]
  exact ⟨⟨a,b,hh,hbc.2,u,w,d,e,p,q,rfl,hz,up,wp,huv.2.2,hwv.2.2,
    by dsimp [u]; linarith only [phd.1], by dsimp [w]; linarith only [qhe.1],ppos,qpos,
    phd.2,qhe.2,det,pd,pl,qm,qw⟩⟩

/-- The determinant inequality evaluated at the minimal admissible raw half-widths. -/
theorem Shape.rectangle {δ R C z₀ : ℝ} (s : Shape δ R C z₀)
    (hC : 0 ≤ C) (hparam : (C+2)*z₀=4) :
    C*(s.u*s.w)+2*(s.u+s.w) ≤ 6 := by
  have θu : z₀/2 ≤ s.u := by
    nlinarith only [s.large,mul_le_mul_of_nonneg_left s.w_hi s.u_lo.le]
  have θw : z₀/2 ≤ s.w := by
    nlinarith only [s.large,mul_le_mul_of_nonneg_right s.u_hi s.w_lo.le]
  have slope (v : ℝ) (hv : z₀/2 ≤ v) : 0 ≤ (C/2+1)*v-1 := by
    nlinarith only [hparam,mul_nonneg (by linarith : 0 ≤ C+2) (sub_nonneg.mpr hv)]
  have hD := sub_nonneg.mpr s.d_lo
  have hB := sub_nonneg.mpr s.e_lo
  have bound := mul_le_mul s.p_hi s.q_hi s.q_lo.le (s.p_lo.le.trans s.p_hi)
  linarith only [s.det,bound,mul_nonneg hD (slope s.w θw),mul_nonneg hB (slope s.u θu),
    mul_nonneg (mul_nonneg hC hD) hB]

end GaugeFloors.Stochastic
