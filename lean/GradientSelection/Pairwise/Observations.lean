module

public import GradientSelection.Pairwise.Angles

/-!
# Fixed observations and common orthogonal actions

The specified pair has known lengths and dot. Additional observed dots are indexed
by an arbitrary binary relation on the entire cohort. Taking this relation to be
true for all indices fixes the full latent Gram matrix.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Pairwise

open scoped InnerProductSpace

variable {ι V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]

/-- Realizations agreeing with a feasible reference family on the specified data. -/
def Compatible (X : ι → V) (observed : ι → ι → Prop) (i j : ι) (Y : ι → V) : Prop :=
  ‖Y i‖ = ‖X i‖ ∧ ‖Y j‖ = ‖X j‖ ∧ ⟪Y i, Y j⟫_ℝ = ⟪X i, X j⟫_ℝ ∧
  ∀ u v, observed u v → ⟪Y u, Y v⟫_ℝ = ⟪X u, X v⟫_ℝ

def gapValues (X : ι → V) (observed : ι → ι → Prop) (i j : ι) (gap : V → V → ℝ) : Set ℝ :=
  {a | ∃ Y, Compatible X observed i j Y ∧ gap (Y i) (Y j) = a}

/-- Any feasible pair can be obtained by rotating the reference pair. Conversely,
rotating the *entire family* preserves every supplied dot simultaneously. -/
theorem gapValues_eq_common_orbit (X : ι → V) (observed : ι → ι → Prop) (i j : ι)
    (gap : V → V → ℝ) :
    gapValues X observed i j gap = Set.range
      (fun Q : V ≃ₗᵢ[ℝ] V => gap (Q (X i)) (Q (X j))) := by
  ext t
  constructor
  · rintro ⟨Y, ⟨hi, hj, hij, _⟩, rfl⟩
    obtain ⟨Q, hQi, hQj⟩ := exists_isometry_of_pair_gram hi.symm hj.symm hij.symm
    exact ⟨Q, by simp only [hQi, hQj]⟩
  · rintro ⟨Q, rfl⟩
    exact ⟨fun k => Q (X k), ⟨Q.norm_map _, Q.norm_map _, Q.inner_map_map _ _,
      fun u v _ => Q.inner_map_map (X u) (X v)⟩, rfl⟩

/-- The gap with fixed known contributions and fixed normalizers. -/
def fixedGap (a b d e : ℝ) (v w x y : V) : ℝ :=
  (a + ⟪x, v⟫_ℝ) / d - (b + ⟪y, w⟫_ℝ) / e

/-- The correction as printed in the manuscript, with two distinct pullbacks. -/
def correction (x y v w : V) (d e : ℝ) : ℝ :=
  angularSupport (‖v‖ * ‖x‖ / d) (‖w‖ * ‖y‖ / e) (normalizedDot x y) (normalizedDot v w)

theorem rawSupport_fixed_normalizers (x y v w : V) {d e : ℝ} (hd : 0 < d) (he : 0 < e) :
    rawSupport (d⁻¹ • x) (e⁻¹ • y) v w = correction x y v w d e := by
  rw [rawSupport_eq_angularSupport _ _ _ _ (inv_nonneg.mpr hd.le) (inv_nonneg.mpr he.le),
    correction]
  congr 1 <;> ring

private theorem translated_extrema {A : Type*} (F : A → ℝ) {r : ℝ}
    (hl : IsLeast (Set.range F) (-r)) (hu : IsGreatest (Set.range F) r) (k : ℝ) :
    IsLeast (Set.range fun z => k + F z) (k - r) ∧
    IsGreatest (Set.range fun z => k + F z) (k + r) := by
  obtain ⟨lo, hlo⟩ := hl.1
  obtain ⟨hi, hhi⟩ := hu.1
  refine ⟨⟨⟨lo, by simp [hlo, sub_eq_add_neg]⟩, ?_⟩, ⟨⟨hi, by simp [hhi]⟩, ?_⟩⟩
  · rintro _ ⟨z, rfl⟩
    simpa only [sub_eq_add_neg] using add_le_add (le_refl k) (hl.2 (Set.mem_range_self z))
  · rintro _ ⟨z, rfl⟩
    exact add_le_add (le_refl k) (hu.2 (Set.mem_range_self z))

/-- Both extrema with arbitrary fixed positive normalizers and any compatible
additional Gram observations. -/
theorem fixed_normalizer_gap (X : ι → V) (observed : ι → ι → Prop) (i j : ι)
    (a b d e : ℝ) (hd : 0 < d) (he : 0 < e) (v w : V) :
    let values := gapValues X observed i j (fixedGap a b d e v w)
    let center := a/d - b/e
    let radius := correction (X i) (X j) v w d e
    IsLeast values (center - radius) ∧ IsGreatest values (center + radius) := by
  dsimp only
  rw [gapValues_eq_common_orbit]
  let x := X i
  let y := X j
  let F := unreadGap (d⁻¹ • x) (e⁻¹ • y) v w
  have hF : (fun Q : V ≃ₗᵢ[ℝ] V => fixedGap a b d e v w (Q x) (Q y)) =
      fun Q => (a/d - b/e) + F Q := by
    funext Q
    simp only [fixedGap, F, unreadGap, map_smul, real_inner_smul_left]
    ring
  rw [hF, ← rawSupport_fixed_normalizers _ _ _ _ hd he]
  exact translated_extrema F (procrustes_minimum _ _ _ _) (procrustes_maximum _ _ _ _) _

end GradientSelection.Pairwise
