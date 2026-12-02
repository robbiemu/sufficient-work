module

public import GradientSelection.Centered.Boundary
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! The attained exact centered-dot minimum on independent residual annuli. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Centered

open Set Module
open scoped InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

private theorem unreadDot_parallelogram (t c : ℝ) (X Y Z : E) :
    unreadDot t c X Y Z =
      t^2*‖X+Y‖^2+‖c • (X+Y)+Z‖^2-2*t^2*(‖X‖^2+‖Y‖^2) := by
  unfold unreadDot
  have h : ‖X-Y‖^2 = 2*(‖X‖^2+‖Y‖^2)-‖X+Y‖^2 := by
    linarith [parallelogram_law_with_norm ℝ X Y]
  rw [h]
  ring

omit [InnerProductSpace ℝ E] in
private theorem sum_norm_interval (X Y : E) :
    ‖X+Y‖ ∈ Icc |‖X‖-‖Y‖| (‖X‖+‖Y‖) := by
  refine ⟨?_, norm_add_le ..⟩
  simpa only [norm_neg, sub_neg_eq_add] using abs_norm_sub_norm_le X (-Y)

private theorem unreadDot_radial_bound (t c : ℝ) {l u : ℝ} (X Y Z : E)
    (hz : ‖Z‖ ∈ Icc l u) :
    radialCost t |c| l u ‖X+Y‖-2*t^2*(‖X‖^2+‖Y‖^2) ≤ unreadDot t c X Y Z := by
  have hb : radiusGap l u (|c| * ‖X+Y‖) ≤ ‖c • (X+Y) + Z‖ := by
    apply (radiusGap_le_abs hz).trans
    simpa only [norm_smul, Real.norm_eq_abs, norm_neg, sub_neg_eq_add] using
      abs_norm_sub_norm_le (c • (X+Y)) (-Z)
  have hp := pow_le_pow_left₀ (radiusGap_nonneg _ _ _) hb 2
  rw [unreadDot_parallelogram, radialCost]
  linarith

private theorem choose_closest_common {l u q : ℝ} (h : l ≤ u)
    (c : ℝ) (e : E) (he : ‖e‖ = 1)
    (hl : 0 ≤ l) :
    ∃ Z : E, ‖Z‖ ∈ Icc l u ∧ ‖c • (q • e)+Z‖ = radiusGap l u (|c| * q) := by
  let r := clipRadius l u (|c| * q)
  have hr := clipRadius_mem h (|c| * q)
  have hr0 : 0 ≤ r := hl.trans hr.1
  have hg : abs (|c| * q - r) = radiusGap l u (|c| * q) := radiusGap_at_clip h _
  by_cases hc : 0 ≤ c
  · refine ⟨(-r) • e, ?_, ?_⟩
    · simpa only [norm_smul, Real.norm_eq_abs, he, mul_one, abs_neg, abs_of_nonneg hr0] using hr
    · rw [smul_smul, ← add_smul, norm_smul, Real.norm_eq_abs, he, mul_one, ← hg,
        abs_of_nonneg hc, sub_eq_add_neg]
  · have hc' : c ≤ 0 := le_of_not_ge hc
    refine ⟨r • e, ?_, ?_⟩
    · simpa only [norm_smul, Real.norm_eq_abs, he, mul_one, abs_of_nonneg hr0] using hr
    · rw [smul_smul, ← add_smul, norm_smul, Real.norm_eq_abs, he, mul_one, ← hg,
        abs_of_nonpos hc']
      rw [show -c*q-r = -(c*q+r) by ring, abs_neg]

def optimalAnnularQ (t c x y l : ℝ) : ℝ :=
  clipRadius |x-y| (x+y) (|c| * l/(t^2+c^2))

def annularDotMinimum (t c x y l u : ℝ) : ℝ :=
  radialCost t |c| l u (optimalAnnularQ t c x y l) - 2*t^2*(x^2+y^2)

/-- Sharp unread dot on the three independent aggregate annuli, including empty
or zero aggregates. The exchange lower radii do not enter the optimum. -/
theorem least_unreadDot_annuli [FiniteDimensional ℝ E] (hd : 2 ≤ finrank ℝ E)
    {t c lx x ly y l u : ℝ} (ht : 0 < t) (hct : c^2 ≤ t^2)
    (hlx : 0 ≤ lx) (hly : 0 ≤ ly) (hlx' : lx ≤ x) (hly' : ly ≤ y)
    (hl : 0 ≤ l) (hlu : l ≤ u) :
    IsLeast {v : ℝ | ∃ X Y Z : E, ‖X‖ ∈ Icc lx x ∧ ‖Y‖ ∈ Icc ly y ∧ ‖Z‖ ∈ Icc l u ∧
      unreadDot t c X Y Z = v} (annularDotMinimum t c x y l u) := by
  have hx := hlx.trans hlx'
  have hy := hly.trans hly'
  let iso : Plane →ₗᵢ[ℝ] E := Conditioned.isometryOfFinrankLE (by simpa using hd)
  let axis : E := iso (EuclideanSpace.single 0 1)
  have he : ‖axis‖ = 1 := by simp [axis, EuclideanSpace.single]
  let q := optimalAnnularQ t c x y l
  have hxy : |x-y| ≤ x+y := abs_le.mpr ⟨by linarith, by linarith⟩
  have hq : q ∈ Icc |x-y| (x+y) := by
    dsimp [q, optimalAnnularQ]
    exact clipRadius_mem hxy _
  have hq0 := (abs_nonneg _).trans hq.1
  constructor
  · have hn : ‖q • axis‖ = q := by simp [norm_smul, Real.norm_eq_abs, he, abs_of_nonneg hq0]
    obtain ⟨X, Y, hX, hY, hsum⟩ := two_lengths_with_sum hd (q • axis) hx hy
      (by rw [hn]; exact (le_abs_self (x-y)).trans hq.1)
      (by rw [hn]; exact (show y-x ≤ |x-y| by linarith [neg_le_abs (x-y)]).trans hq.1)
      (by rw [hn]; exact hq.2)
    obtain ⟨Z, hZ, hz⟩ := choose_closest_common (q := q) hlu c axis he hl
    refine ⟨X, Y, Z, ⟨hX ▸ hlx', hX.le⟩, ⟨hY ▸ hly', hY.le⟩, hZ, ?_⟩
    rw [unreadDot_parallelogram, hX, hY, hsum, hn, hz]
    rw [annularDotMinimum, radialCost]
  · rintro v ⟨X, Y, Z, hX, hY, hZ, rfl⟩
    obtain ⟨X', Y', hX', hY', hnext⟩ := unreadDot_outer_exchanges hct axis X Y Z he hX.2 hY.2
    refine le_trans ?_ hnext
    have hInterval := sum_norm_interval X' Y'
    rw [hX', hY'] at hInterval
    have hMin : radialCost t |c| l u q ≤ radialCost t |c| l u ‖X'+Y'‖ := by
      simpa only [q, optimalAnnularQ, sq_abs] using
        radialCost_at_clip ht (abs_nonneg c) hl hlu hInterval
    have hBound := unreadDot_radial_bound t c X' Y' Z hZ
    rw [hX', hY'] at hBound
    exact (sub_le_sub_right hMin _).trans hBound

end GradientSelection.Centered
