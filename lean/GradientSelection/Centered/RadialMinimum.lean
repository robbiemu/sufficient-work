module

public import GradientSelection.Centered
import Mathlib.Order.Interval.Set.ProjIcc
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The scalar projection and minimizer in the closed formula for the centered dot. -/

@[expose] public section

namespace GradientSelection.Centered

open Set

def clipRadius (l u z : ℝ) : ℝ := max l (min u z)

def radiusGap (l u z : ℝ) : ℝ := max (l - z) (max 0 (z - u))

def radialCost (t b l u q : ℝ) : ℝ := t ^ 2 * q ^ 2 + radiusGap l u (b*q) ^ 2

theorem clipRadius_mem {l u : ℝ} (h : l ≤ u) (z : ℝ) :
    clipRadius l u z ∈ Icc l u :=
  (projIcc l u h z).property

theorem radiusGap_at_clip {l u : ℝ} (h : l ≤ u) (z : ℝ) :
    |z - clipRadius l u z| = radiusGap l u z := by
  by_cases hl : z ≤ l
  · have hu := hl.trans h
    rw [clipRadius, min_eq_right hu, max_eq_left hl, abs_of_nonpos (sub_nonpos.mpr hl),
      radiusGap, max_eq_left (sub_nonpos.mpr hu), max_eq_left (sub_nonneg.mpr hl)]
    ring
  · by_cases hu : z ≤ u
    · rw [clipRadius, min_eq_right hu, max_eq_right (le_of_not_ge hl), sub_self, abs_zero,
        radiusGap, max_eq_left (sub_nonpos.mpr hu), max_eq_right (sub_nonpos.mpr (le_of_not_ge hl))]
    · have hu' := le_of_not_ge hu
      rw [clipRadius, min_eq_left hu', max_eq_right h, abs_of_nonneg (sub_nonneg.mpr hu'),
        radiusGap, max_eq_right (sub_nonneg.mpr hu'), max_eq_right (by linarith)]

theorem radiusGap_le_abs {l u z r : ℝ} (hr : r ∈ Icc l u) :
    radiusGap l u z ≤ |z-r| := by
  apply max_le
  · exact (sub_le_sub_right hr.1 z).trans ((le_abs_self (r-z)).trans_eq (abs_sub_comm r z))
  · refine max_le (abs_nonneg _) ((sub_le_sub_left hr.2 z).trans (le_abs_self _))

theorem radiusGap_nonneg (l u z : ℝ) : 0 ≤ radiusGap l u z :=
  (le_max_left _ _).trans (le_max_right _ _)

private theorem radialCost_below {t b l u q : ℝ} (hlu : l ≤ u) (hq : b*q ≤ l) :
    radialCost t b l u q = t^2*q^2+(l-b*q)^2 := by
  rw [radialCost, radiusGap, max_eq_left (sub_nonpos.mpr (hq.trans hlu)),
    max_eq_left (sub_nonneg.mpr hq)]

private theorem radialCost_above {t b l u q : ℝ} (hq : l ≤ b*q) :
    radialCost t b l u q = t^2*q^2+max 0 (b*q-u)^2 := by
  rw [radialCost, radiusGap, max_eq_right ((sub_nonpos.mpr hq).trans (le_max_left _ _))]

/-- The point in the triangle interval closest to the unconstrained quadratic
minimizer minimizes the piecewise squared-distance objective. -/
theorem radialCost_at_clip {t b l u lo hi q : ℝ} (ht : 0 < t) (hb : 0 ≤ b)
    (hl : 0 ≤ l) (hlu : l ≤ u) (hq : q ∈ Icc lo hi) :
    radialCost t b l u (clipRadius lo hi (b*l/(t^2+b^2))) ≤ radialCost t b l u q := by
  let d := t^2+b^2
  have hd : 0 < d := by dsimp [d]; positivity
  let opt := b*l/d
  have hopt : 0 ≤ opt := div_nonneg (mul_nonneg hb hl) hd.le
  have ho : d*opt = b*l := by dsimp [opt]; field_simp
  have hbl : b*opt ≤ l := by
    apply (le_of_mul_le_mul_right ?_ hd)
    calc
      b*opt*d = b*(d*opt) := by ring
      _ = b*(b*l) := by rw [ho]
      _ ≤ l*d := by dsimp [d]; nlinarith [mul_nonneg hl (sq_nonneg t)]
  have quad {v w : ℝ} :
      (t^2*w^2+(l-b*w)^2) - (t^2*v^2+(l-b*v)^2) =
        d*(w-v)*(w+v-2*opt) := by
    calc
      _ = d*(w-v)*(w+v) - 2*(b*l)*(w-v) := by dsimp [d]; ring
      _ = _ := by rw [← ho]; ring
  have down {v w : ℝ} (hvw : v ≤ w) (hw : w ≤ opt) :
      radialCost t b l u w ≤ radialCost t b l u v := by
    have hbelow : b*w ≤ l := (mul_le_mul_of_nonneg_left hw hb).trans hbl
    rw [radialCost_below hlu hbelow,
      radialCost_below hlu ((mul_le_mul_of_nonneg_left hvw hb).trans hbelow)]
    have hsign : d*(w-v)*(w+v-2*opt) ≤ 0 :=
      mul_nonpos_of_nonneg_of_nonpos (mul_nonneg hd.le (sub_nonneg.mpr hvw)) (by linarith)
    linarith [quad (v := v) (w := w)]
  have upBelow {v w : ℝ} (hv : opt ≤ v) (hvw : v ≤ w) (hw : b*w ≤ l) :
      radialCost t b l u v ≤ radialCost t b l u w := by
    rw [radialCost_below hlu hw,
      radialCost_below hlu ((mul_le_mul_of_nonneg_left hvw hb).trans hw)]
    have hsign : 0 ≤ d*(w-v)*(w+v-2*opt) :=
      mul_nonneg (mul_nonneg hd.le (sub_nonneg.mpr hvw)) (by linarith)
    linarith [quad (v := v) (w := w)]
  have upAbove {v w : ℝ} (hv0 : 0 ≤ v) (hvw : v ≤ w) (hv : l ≤ b*v) :
      radialCost t b l u v ≤ radialCost t b l u w := by
    rw [radialCost_above hv, radialCost_above (hv.trans (mul_le_mul_of_nonneg_left hvw hb))]
    have h1 := pow_le_pow_left₀ hv0 hvw 2
    have h2 : max 0 (b*v-u) ≤ max 0 (b*w-u) :=
      max_le_max le_rfl (sub_le_sub_right (mul_le_mul_of_nonneg_left hvw hb) _)
    exact add_le_add (mul_le_mul_of_nonneg_left h1 (sq_nonneg _))
      (pow_le_pow_left₀ (le_max_left _ _) h2 2)
  have up {v w : ℝ} (hv : opt ≤ v) (hvw : v ≤ w) :
      radialCost t b l u v ≤ radialCost t b l u w := by
    by_cases hw : b*w ≤ l
    · exact upBelow hv hvw hw
    · by_cases hv' : l ≤ b*v
      · exact upAbove (hopt.trans hv) hvw hv'
      · have hb' : 0 < b := by
          by_contra! he
          have hz : b = 0 := le_antisymm he hb
          simp [hz, not_lt.mpr hl] at hw
        let r := l/b
        have hvR : v ≤ r := (le_div_iff₀ hb').mpr (by rw [mul_comm]; exact le_of_not_ge hv')
        have hRw : r ≤ w := (div_le_iff₀ hb').mpr (by rw [mul_comm]; exact le_of_not_ge hw)
        have hr : b*r = l := by dsimp [r]; field_simp
        exact (upBelow hv hvR hr.le).trans (upAbove (div_nonneg hl hb) hRw hr.ge)
  change radialCost t b l u (clipRadius lo hi opt) ≤ _
  have hhi : lo ≤ hi := hq.1.trans hq.2
  rcases le_or_gt q (clipRadius lo hi opt) with h | h
  · by_cases hor : lo ≤ opt
    · exact down h (max_le hor (min_le_right _ _))
    · have he : clipRadius lo hi opt = lo := max_eq_left ((min_le_right _ _).trans (le_of_not_ge hor))
      rw [he] at h ⊢
      exact (le_antisymm h hq.1) ▸ le_rfl
  · apply up ?_ h.le
    unfold clipRadius at h ⊢
    have hor : opt ≤ hi := by
      by_contra! hn
      simp [min_eq_left hn.le, max_eq_right hhi] at h
      exact (not_lt_of_ge hq.2) h
    rw [min_eq_right hor]
    exact le_max_right _ _

end GradientSelection.Centered
