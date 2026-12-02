module

public import GradientSelection.Pairwise.Angles

/-! Simultaneous radial growth up to the first cap, and monotonicity of the raw-dot support. -/

@[expose] public section

noncomputable section

namespace GradientSelection.Forest

open scoped InnerProductSpace

/-- Full norm when the visible and unread parts are orthogonal. -/
def fullNorm (h r : ℝ) : ℝ := √(h ^ 2 + r ^ 2)

theorem fullNorm_pos {h : ℝ} (hh : 0 < h) (r : ℝ) : 0 < fullNorm h r :=
  Real.sqrt_pos.mpr (add_pos_of_pos_of_nonneg (sq_pos_of_pos hh) (sq_nonneg r))

private theorem fullNorm_sq (h r : ℝ) : fullNorm h r ^ 2 = h ^ 2 + r ^ 2 :=
  Real.sq_sqrt (add_nonneg (sq_nonneg _) (sq_nonneg _))

private theorem fullNorm_mono (h : ℝ) {r R : ℝ} (hr : 0 ≤ r) (hrR : r ≤ R) :
    fullNorm h r ≤ fullNorm h R :=
  Real.sqrt_le_sqrt (add_le_add_right (pow_le_pow_left₀ hr hrR 2) _)

private theorem radius_at_scale {h r R t : ℝ} (hh : 0 < h) (hr : 0 ≤ r)
    (hrR : r ≤ R) (ht : 1 ≤ t) (htR : t ≤ fullNorm h R / fullNorm h r) :
    ∃ r', r ≤ r' ∧ r' ≤ R ∧ fullNorm h r' = t * fullNorm h r ∧
      (t = fullNorm h R / fullNorm h r → r' = R) := by
  let d := fullNorm h r
  have hd : 0 < d := fullNorm_pos hh _
  have htd : d ≤ t * d := le_mul_of_one_le_left hd.le ht
  have hcap : t*d ≤ fullNorm h R := (le_div_iff₀ hd).mp htR
  have hmt := pow_le_pow_left₀ hd.le htd 2
  have hct := pow_le_pow_left₀ (hd.le.trans htd) hcap 2
  have hrad : 0 ≤ (t*d)^2 - h^2 := by nlinarith only [hmt, fullNorm_sq h r, sq_nonneg r, show d = fullNorm h r from rfl]
  let r' := √((t*d)^2 - h^2)
  have hr' : 0 ≤ r' := Real.sqrt_nonneg _
  have hs : r'^2 = (t*d)^2 - h^2 := Real.sq_sqrt hrad
  have hs₀ : d^2 = h^2 + r^2 := fullNorm_sq _ _
  have hf : fullNorm h r' = t * d :=
    (sq_eq_sq₀ (fullNorm_pos hh _).le (hd.le.trans htd)).mp (by linarith [fullNorm_sq h r'])
  refine ⟨r', (sq_le_sq₀ hr hr').mp (by linarith), ?_, hf, ?_⟩
  · exact (sq_le_sq₀ hr' (hr.trans hrR)).mp (by linarith [fullNorm_sq h R])
  · intro ht'
    have he : t*d = fullNorm h R := (eq_div_iff hd.ne').mp ht'
    apply (sq_eq_sq₀ hr' (hr.trans hrR)).mp
    rw [he, fullNorm_sq] at hs
    linarith

/-- Increase both full norms by a common factor until one cap is reached. -/
theorem exists_boundary_radii {h k r s R S : ℝ} (hh : 0 < h) (hk : 0 < k)
    (hr : 0 ≤ r) (hs : 0 ≤ s) (hrR : r ≤ R) (hsS : s ≤ S) :
    ∃ t r' s', 1 ≤ t ∧ r ≤ r' ∧ r' ≤ R ∧ s ≤ s' ∧ s' ≤ S ∧
      fullNorm h r' = t * fullNorm h r ∧ fullNorm k s' = t * fullNorm k s ∧
      (r' = R ∨ s' = S) := by
  let t := min (fullNorm h R / fullNorm h r) (fullNorm k S / fullNorm k s)
  have ht : 1 ≤ t := le_min
    ((one_le_div (fullNorm_pos hh r)).mpr (fullNorm_mono h hr hrR))
    ((one_le_div (fullNorm_pos hk s)).mpr (fullNorm_mono k hs hsS))
  obtain ⟨r', h₁, h₂, h₃, h₄⟩ := radius_at_scale hh hr hrR ht (min_le_left _ _)
  obtain ⟨s', k₁, k₂, k₃, k₄⟩ := radius_at_scale hk hs hsS ht (min_le_right _ _)
  exact ⟨t, r', s', ht, h₁, h₂, k₁, k₂, h₃, k₃,
    (le_total _ _).elim (fun h => Or.inl (h₄ (min_eq_left h)))
      (fun h => Or.inr (k₄ (min_eq_right h)))⟩

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- At fixed pair dot, increasing both residual norms increases the
rank-two support for any fixed pullbacks. -/
theorem rawSupport_mono {x y x' y' : V} (hx : ‖x‖ ≤ ‖x'‖) (hy : ‖y‖ ≤ ‖y'‖)
    (hb : ⟪x', y'⟫_ℝ = ⟪x, y⟫_ℝ) (v w : V) :
    Pairwise.rawSupport x y v w ≤ Pairwise.rawSupport x' y' v w := by
  have hx₂ := pow_le_pow_left₀ (norm_nonneg x) hx 2
  have hy₂ := pow_le_pow_left₀ (norm_nonneg y) hy 2
  have harea : Pairwise.gramArea x y ≤ Pairwise.gramArea x' y' := by
    unfold Pairwise.gramArea
    rw [hb]
    exact Real.sqrt_le_sqrt (sub_le_sub_right (mul_le_mul hx₂ hy₂ (sq_nonneg _) (sq_nonneg _)) _)
  unfold Pairwise.rawSupport
  rw [hb]
  apply Real.sqrt_le_sqrt
  linarith only [mul_le_mul_of_nonneg_right hx₂ (sq_nonneg ‖v‖),
    mul_le_mul_of_nonneg_right hy₂ (sq_nonneg ‖w‖),
    mul_le_mul_of_nonneg_right harea (Pairwise.gramArea_nonneg v w)]

end GradientSelection.Forest
