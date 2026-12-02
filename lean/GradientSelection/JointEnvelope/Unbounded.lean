module

public import GradientSelection.JointEnvelope
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-! Removing the radius constraint gives an exact supremum, including the open endpoint cases. -/

@[expose] public section

open Set

namespace GradientSelection

noncomputable def unboundedEnvelope (a h β : ℝ) : ℝ :=
  √((max a 0 / h) ^ 2 + β ^ 2)

private theorem sqrt_radius_ge {h r : ℝ} (hr : 0 ≤ r) : r ≤ √(h ^ 2 + r ^ 2) := by
  apply (sq_le_sq₀ hr (Real.sqrt_nonneg _)).mp
  rw [Real.sq_sqrt (by positivity)]
  nlinarith [sq_nonneg h]

private theorem sqrt_radius_le_sum {h r : ℝ} (hh : 0 ≤ h) (hr : 0 ≤ r) :
    √(h ^ 2 + r ^ 2) ≤ h + r := by
  apply (sq_le_sq₀ (Real.sqrt_nonneg _) (add_nonneg hh hr)).mp
  rw [Real.sq_sqrt (by positivity)]
  nlinarith [mul_nonneg hh hr]

private theorem radialScore_stationary {a h β : ℝ} (ha : 0 < a) (hh : 0 < h) :
    radialScore a h β (β * h ^ 2 / a) = √((a / h) ^ 2 + β ^ 2) := by
  let d := a / h
  let u := √(d ^ 2 + β ^ 2)
  let r := β * h ^ 2 / a
  have hd : 0 < d := div_pos ha hh
  have hu : 0 < u := Real.sqrt_pos.mpr (by positivity)
  have hu2 : u ^ 2 = d ^ 2 + β ^ 2 := Real.sq_sqrt (by positivity)
  have hr : r = (h / d) * β := by
    dsimp [r, d]
    field_simp [ha.ne', hh.ne']
  have hnorm : √(h ^ 2 + r ^ 2) = (h / d) * u := by
    apply (sq_eq_sq₀ (Real.sqrt_nonneg _) (by positivity)).mp
    rw [Real.sq_sqrt (by positivity), hr, mul_pow, mul_pow, hu2]
    field_simp [hd.ne']
  have ha' : a = (h / d) * d ^ 2 := by
    dsimp [d]
    field_simp [ha.ne', hh.ne']
  unfold radialScore
  change (a + β * r) / √(h ^ 2 + r ^ 2) = u
  rw [hnorm, hr, ha']
  apply (div_eq_iff (mul_ne_zero (div_pos hh hd).ne' hu.ne')).mpr
  calc
    _ = (h / d) * (d ^ 2 + β ^ 2) := by ring
    _ = _ := by rw [← hu2]; ring

theorem unbounded_radial_isLUB {a h β : ℝ} (hh : 0 < h) (hβ : 0 ≤ β) :
    IsLUB (radialScore a h β '' Ici 0) (unboundedEnvelope a h β) := by
  by_cases ha : 0 < a
  · have hU : unboundedEnvelope a h β = radialScore a h β (β * h ^ 2 / a) := by
      rw [unboundedEnvelope, max_eq_left ha.le, radialScore_stationary ha hh]
    let s := β * h ^ 2 / a
    have hs : 0 ≤ s := div_nonneg (by positivity) ha.le
    rw [hU]
    refine ⟨?_, fun _ hx ↦ hx ⟨s, hs, rfl⟩⟩
    rintro _ ⟨r, hr, rfl⟩
    let R := max r s
    have hr' : r ∈ Icc 0 R := ⟨hr, le_max_left _ _⟩
    have hR : 0 ≤ R := hr.trans (le_max_left _ _)
    have hmax := radialScore_le_envelope (a := a) hh hβ hR hr'
    have hsR : β * h ^ 2 / a ≤ R := le_max_right _ _
    simpa [envelope, bestRadius, not_le.mpr ha, min_eq_right hsR] using hmax
  · have ha0 : a ≤ 0 := le_of_not_gt ha
    have hU : unboundedEnvelope a h β = β := by
      simp [unboundedEnvelope, max_eq_right ha0, Real.sqrt_sq hβ]
    rw [hU]
    refine ⟨?_, ?_⟩
    · rintro _ ⟨r, hr, rfl⟩
      apply (div_le_iff₀ (Real.sqrt_pos.mpr (by positivity))).mpr
      have hrad := mul_le_mul_of_nonneg_left (sqrt_radius_ge (h := h) hr) hβ
      linarith
    · intro b hb
      by_contra! hlt
      let c := β * h - a
      have hc : 0 ≤ c := sub_nonneg.mpr (ha0.trans (mul_nonneg hβ hh.le))
      let r := c / (β - b) + 1
      have hr : 0 ≤ r := by dsimp [r]; positivity
      have hprod : c < (β - b) * r := by
        have hp : 0 < β - b := sub_pos.mpr hlt
        dsimp [r]
        rw [mul_add, mul_div_cancel₀ _ hp.ne', mul_one]
        linarith
      have hrd : r ≤ √(h ^ 2 + r ^ 2) := sqrt_radius_ge hr
      have hds : √(h ^ 2 + r ^ 2) ≤ h + r := sqrt_radius_le_sum hh.le hr
      have hprod' := hprod.trans_le (mul_le_mul_of_nonneg_left hrd (sub_nonneg.mpr hlt.le))
      have hden : 0 < √(h ^ 2 + r ^ 2) := Real.sqrt_pos.mpr (by positivity)
      have hstrict : b < radialScore a h β r := by
        apply (lt_div_iff₀ hden).2
        have hβd := mul_le_mul_of_nonneg_left hds hβ
        dsimp [c] at hprod'
        linarith
      exact (not_lt_of_ge (hb (show radialScore a h β r ∈ _ from ⟨r, hr, rfl⟩))) hstrict


open scoped InnerProductSpace

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- The unbounded-radius supremum for the exact score of an actual unread vector. -/
theorem sharpUnboundedJointEnvelope (S : Submodule ℝ E) [S.HasOrthogonalProjection]
    (p m : E) (hp : p ≠ 0) (horth : ∀ z : S, ⟪p, (z : E)⟫_ℝ = 0)
    (hspace : ∃ w : S, w ≠ 0) :
    IsLUB (Set.range (fun z : S ↦ ⟪p + (z : E), m⟫_ℝ / ‖p + (z : E)‖))
      (unboundedEnvelope ⟪p, m⟫_ℝ ‖p‖ ‖S.orthogonalProjectionOnto m‖) := by
  let a := ⟪p, m⟫_ℝ
  let v := S.orthogonalProjectionOnto m
  let h := ‖p‖
  have hh : 0 < h := norm_pos_iff.mpr hp
  have hlu := unbounded_radial_isLUB (a := a) hh (norm_nonneg v)
  refine ⟨?_, ?_⟩
  · rintro _ ⟨z, rfl⟩
    change ⟪p + (z : E), m⟫_ℝ / ‖p + (z : E)‖ ≤ unboundedEnvelope a h ‖v‖
    rw [projectedScore_eq S p m horth z]
    change (a + ⟪z, v⟫_ℝ) / √(h ^ 2 + ‖z‖ ^ 2) ≤ _
    have hdot : a + ⟪z, v⟫_ℝ ≤ a + ‖v‖ * ‖z‖ := by
      linarith [real_inner_le_norm z v, mul_comm ‖v‖ ‖z‖]
    have hden : 0 ≤ √(h ^ 2 + ‖z‖ ^ 2) := by positivity
    have hle := hlu.1 (show radialScore a h ‖v‖ ‖z‖ ∈ _ from ⟨‖z‖, norm_nonneg _, rfl⟩)
    exact (div_le_div_of_nonneg_right hdot hden).trans hle
  · intro b hb
    apply hlu.2
    rintro _ ⟨r, hr, rfl⟩
    obtain ⟨z, hz, hdot⟩ := radiusWithMaximalDot v hr (Or.inr hspace)
    have hmem : radialScore a h ‖v‖ r ∈
        Set.range (fun z : S ↦ ⟪p + (z : E), m⟫_ℝ / ‖p + (z : E)‖) := by
      refine ⟨z, ?_⟩
      change ⟪p + (z : E), m⟫_ℝ / ‖p + (z : E)‖ = _
      rw [projectedScore_eq S p m horth z]
      change (a + ⟪z, v⟫_ℝ) / √(h ^ 2 + ‖z‖ ^ 2) = _
      rw [hdot, hz]
      rfl
    exact hb hmem

/-- When the visible vector is zero and a nonzero residual is permitted,
its two score extrema are the signed norm of the projected direction. -/
theorem sharpZeroHeadEnvelope (S : Submodule ℝ E) [S.HasOrthogonalProjection]
    (m : E) {R : ℝ} (hR : 0 < R) (hspace : ∃ w : S, w ≠ 0) :
    let v := S.orthogonalProjectionOnto m
    let score (z : S) := ⟪(z : E), m⟫_ℝ / ‖z‖
    (∀ z : S, -‖v‖ ≤ score z ∧ score z ≤ ‖v‖) ∧
    (∃ z : S, ‖z‖ ≤ R ∧ score z = ‖v‖) ∧
    (∃ z : S, ‖z‖ ≤ R ∧ score z = -‖v‖) := by
  dsimp only
  let v := S.orthogonalProjectionOnto m
  have hd (z : S) : ⟪(z : E), m⟫_ℝ = ⟪z, v⟫_ℝ :=
    (S.inner_orthogonalProjectionOnto_eq_of_mem_left z m).symm
  refine ⟨?_, ?_, ?_⟩
  · intro z
    by_cases hz : z = 0
    · simp [hz]
    have hzn := norm_pos_iff.mpr hz
    have hbound := abs_le.mp (abs_real_inner_le_norm z v)
    rw [hd]
    exact ⟨(le_div_iff₀ hzn).2 (by linarith [hbound.1, mul_comm ‖z‖ ‖v‖]),
      (div_le_iff₀ hzn).2 (by linarith [hbound.2, mul_comm ‖z‖ ‖v‖])⟩
  · obtain ⟨z, hz, hp⟩ := radiusWithMaximalDot v hR.le (Or.inr hspace)
    exact ⟨z, hz.le, by rw [hd, hp, hz, mul_div_cancel_right₀ _ hR.ne']⟩
  · obtain ⟨z, hz, hp⟩ := radiusWithMaximalDot v hR.le (Or.inr hspace)
    refine ⟨-z, by simp [hz], ?_⟩
    rw [hd, inner_neg_left, norm_neg, hp, hz, neg_div, mul_div_cancel_right₀ _ hR.ne']

end GradientSelection
