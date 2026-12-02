module

public import GradientSelection.Pairwise.Rotation

/-!
# Sharp two-vector support in raw-dot coordinates

A single Gram–Schmidt step puts an arbitrary pair of latent rows into a frame.
Its Gram area is the product of the first length and the orthogonal residual length.
The same factor multiplies the pullback Gram area in the two coefficient vectors.
This gives the manuscript's rank-two support formula, including both rank-one cases.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Pairwise

open scoped InnerProductSpace

variable {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- Unread contribution to a fixed-normalizer gap. Scaling either member of each inner
product incorporates its fixed normalizer. -/
def unreadGap (x y v w : V) (Q : V ≃ₗᵢ[ℝ] V) : ℝ := ⟪Q x, v⟫_ℝ - ⟪Q y, w⟫_ℝ

/-- The square root of the Frobenius norm squared plus twice the product of the two Gram areas. -/
def rawSupport (x y v w : V) : ℝ :=
  √(‖x‖ ^ 2 * ‖v‖ ^ 2 + ‖y‖ ^ 2 * ‖w‖ ^ 2 - 2 * ⟪x, y⟫_ℝ * ⟪v, w⟫_ℝ +
    2 * gramArea x y * gramArea v w)

private theorem single_support (x v : V) :
    IsGreatest (Set.range (fun Q : V ≃ₗᵢ[ℝ] V => ⟪Q x, v⟫_ℝ)) (‖x‖ * ‖v‖) := by
  constructor
  · by_cases hx : x = 0
    · exact ⟨.refl ℝ V, by simp [hx]⟩
    obtain ⟨Q, hQ⟩ := exists_align_unit (norm_unitDirection hx) v
    refine ⟨Q, ?_⟩
    calc ⟪Q x, v⟫_ℝ = ⟪Q (‖x‖ • unitDirection x), v⟫_ℝ := by rw [norm_smul_unitDirection]
         _ = ‖x‖ * ‖v‖ := by rw [map_smul, real_inner_smul_left, hQ]
  · rintro _ ⟨Q, rfl⟩
    simpa only [Q.norm_map] using real_inner_le_norm (Q x) v

private theorem area_triangular (v w : V) (r s t : ℝ) (hr : 0 ≤ r) (ht : 0 ≤ t) :
    gramArea (blend r (-s) v w) ((-t) • w) = r*t*gramArea v w := by
  have h : ‖blend r (-s) v w‖ ^ 2 * ‖(-t) • w‖ ^ 2 -
      ⟪blend r (-s) v w, (-t) • w⟫_ℝ ^ 2 =
      (r*t) ^ 2 * (‖v‖ ^ 2 * ‖w‖ ^ 2 - ⟪v, w⟫_ℝ ^ 2) := by
    rw [norm_blend_sq, norm_smul_sq]
    simp only [blend, inner_add_left, real_inner_smul_left, real_inner_smul_right,
      real_inner_self_eq_norm_sq]
    ring
  rw [gramArea, h, Real.sqrt_mul (sq_nonneg _), Real.sqrt_sq (mul_nonneg hr ht)]
  rfl

private theorem coordinates_radius {e z : V} (he : ‖e‖ = 1) (hez : ⟪e, z⟫_ℝ = 0)
    (r s : ℝ) (hr : 0 ≤ r) (v w : V) :
    rawSupport (r • e) (s • e + z) v w =
      √(‖blend r (-s) v w‖ ^ 2 + ‖(-‖z‖) • w‖ ^ 2 +
        2 * gramArea (blend r (-s) v w) ((-‖z‖) • w)) := by
  have hx : ‖r • e‖ ^ 2 = r ^ 2 := by simp [norm_smul_sq, he]
  have hy : ‖s • e + z‖ ^ 2 = s ^ 2 + ‖z‖ ^ 2 := by
    simp [norm_add_sq_real, norm_smul_sq, real_inner_smul_left, he, hez]
  have hxy : ⟪r • e, s • e + z⟫_ℝ = r*s := by
    simp [inner_add_right, real_inner_smul_left, real_inner_smul_right, he, hez, mul_comm]
  have ha : gramArea (r • e) (s • e + z) = r*‖z‖ := by
    rw [gramArea, hx, hy, hxy,
      show r ^ 2 * (s ^ 2 + ‖z‖ ^ 2) - (r*s) ^ 2 = (r*‖z‖) ^ 2 by ring,
      Real.sqrt_sq (mul_nonneg hr (norm_nonneg z))]
  rw [rawSupport, hx, hy, hxy, ha, area_triangular _ _ _ _ _ hr (norm_nonneg z),
    norm_blend_sq, norm_smul_sq]
  congr 1
  ring

private theorem coordinates_objective (e z v w : V) (r s : ℝ) (Q : V ≃ₗᵢ[ℝ] V) :
    unreadGap (r • e) (s • e + z) v w Q =
      ⟪Q e, blend r (-s) v w⟫_ℝ - ⟪Q z, w⟫_ℝ := by
  simp only [unreadGap, blend, map_smul, map_add, inner_add_left, inner_add_right,
    real_inner_smul_left, real_inner_smul_right]
  ring

private theorem coordinates_maximum {e z : V} (he : ‖e‖ = 1) (hez : ⟪e, z⟫_ℝ = 0)
    (r s : ℝ) (hr : 0 ≤ r) (v w : V) :
    IsGreatest (Set.range (unreadGap (r • e) (s • e + z) v w))
      (rawSupport (r • e) (s • e + z) v w) := by
  rw [coordinates_radius he hez r s hr]
  by_cases hz : z = 0
  · subst z
    have ho : unreadGap (r • e) (s • e + (0 : V)) v w = fun Q => ⟪Q e, blend r (-s) v w⟫_ℝ := by
      funext Q
      rw [coordinates_objective]
      simp
    rw [ho]
    simpa [gramArea, Real.sqrt_sq (norm_nonneg _), he] using single_support e (blend r (-s) v w)
  let f := unitDirection z
  have hf : ‖f‖ = 1 := norm_unitDirection hz
  have hef : ⟪e, f⟫_ℝ = 0 := by simp [f, NormedSpace.normalize, real_inner_smul_right, hez]
  have ho : unreadGap (r • e) (s • e + z) v w = fun Q : V ≃ₗᵢ[ℝ] V =>
      ⟪Q e, blend r (-s) v w⟫_ℝ + ⟪Q f, (-‖z‖) • w⟫_ℝ := by
    funext Q
    rw [coordinates_objective, real_inner_smul_right, neg_mul, ← sub_eq_add_neg,
      ← real_inner_smul_left, ← map_smul, norm_smul_unitDirection]
  rw [ho]
  exact orthonormal_support he hf hef _ _

/-- The Procrustes maximum, for arbitrary latent rows and independent left and right pullbacks.
There is no nonvanishing or independence condition on either ordered pair. -/
theorem procrustes_maximum (x y v w : V) :
    IsGreatest (Set.range (unreadGap x y v w)) (rawSupport x y v w) := by
  by_cases hx : x = 0
  · subst x
    have hr : rawSupport (0 : V) y v w = ‖y‖ * ‖w‖ := by
      simp [rawSupport, gramArea, ← mul_pow, Real.sqrt_sq (by positivity : 0 ≤ ‖y‖ * ‖w‖)]
    have ho : unreadGap 0 y v w = fun Q => ⟪Q y, -w⟫_ℝ := by funext Q; simp [unreadGap]
    rw [ho, hr]
    simpa only [norm_neg] using single_support y (-w)
  let e := unitDirection x
  let s := ⟪e, y⟫_ℝ
  let z := y - s • e
  have he : ‖e‖ = 1 := norm_unitDirection hx
  have hez : ⟪e, z⟫_ℝ = 0 := by
    simp [z, real_inner_smul_right, inner_sub_right, he, s]
  have h := coordinates_maximum he hez ‖x‖ s (norm_nonneg x) v w
  simpa only [e, z, norm_smul_unitDirection, add_sub_cancel] using h

/-- Negating the common orthogonal map realizes the lower endpoint. -/
theorem procrustes_minimum (x y v w : V) :
    IsLeast (Set.range (unreadGap x y v w)) (-rawSupport x y v w) := by
  have h := procrustes_maximum x y v w
  have hn (Q : V ≃ₗᵢ[ℝ] V) :
      unreadGap x y v w (Q.trans (.neg ℝ)) = -unreadGap x y v w Q := by
    simp [unreadGap, LinearIsometryEquiv.trans_apply]
    ring
  constructor
  · obtain ⟨Q, hQ⟩ := h.1
    exact ⟨_, (hn Q).trans (congrArg Neg.neg hQ)⟩
  · rintro _ ⟨Q, rfl⟩
    have hu := h.2 (Set.mem_range_self (Q.trans (.neg ℝ)))
    rw [hn] at hu
    exact neg_le.mp hu

end GradientSelection.Pairwise
