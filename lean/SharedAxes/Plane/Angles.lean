module

public import SharedAxes.Plane.Angles.Coordinates

/-! The common plane axes in Theorem 6. Their gaps to the two preferred frames
obey a triangle inequality, and every split of the shortest arc is attained. -/

@[expose] public section

namespace SharedAxes.Plane

open Matrix Real Angles

theorem gap_mem (P Q : Axes 2) : gap P Q ∈ Set.Icc 0 (π / 4) :=
  fold_mem ⟨arccos_nonneg _, arccos_le_pi_div_two.mpr (abs_nonneg _)⟩

theorem gap_symm (P Q : Axes 2) : gap P Q = gap Q P := by
  have he : (P.valᵀ * Q.val) 0 0 = (Q.valᵀ * P.val) 0 0 := by
    simp only [Matrix.mul_apply, transpose_apply, mul_comm]
  rw [gap, gap, angle, angle, he]

theorem gap_triangle (P U V : Axes 2) : gap U V ≤ gap P U + gap P V := by
  obtain ⟨p, hp⟩ := exists_direction P
  obtain ⟨u, hu⟩ := exists_direction U
  obtain ⟨v, hv⟩ := exists_direction V
  rw [gap_symm P U, gap_eq_arc hu hv, gap_eq_arc hu hp, gap_eq_arc hp hv]
  simpa only [sub_add_sub_cancel] using arc_add (u - p) (p - v)

/-- The first column of the constructed frame lies on a shortest arc between
the two unordered frames. The construction also includes the endpoints. -/
theorem gap_split (U V : Axes 2) {x : ℝ} (hx : x ∈ Set.Icc 0 (gap U V)) :
    ∃ P : Axes 2, gap P U = gap U V - x ∧ gap P V = x := by
  obtain ⟨u, hu⟩ := exists_direction U
  obtain ⟨v, hv⟩ := exists_direction V
  rw [gap_eq_arc hu hv] at hx ⊢
  obtain ⟨p, hpu, hpv⟩ := arc_split u v hx
  obtain ⟨P, hp⟩ := exists_axes p
  exact ⟨P, (gap_eq_arc hp hu).trans hpu, (gap_eq_arc hp hv).trans hpv⟩

end SharedAxes.Plane
