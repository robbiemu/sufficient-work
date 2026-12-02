module

public import GradientSelection.Forest.PathInterval
public import GradientSelection.Forest.Realization
public import GradientSelection.Forest.BoundaryRadii
public import GradientSelection.Pairwise

/-!
# Cap boundary for a nonnegative margin

For any two distinct rows the universal weak and strict margin tests can be
restricted to the union of two cap families. The measurement sets may be
closed intervals or singletons, since the witness preserves the actual dots.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Forest

open scoped InnerProductSpace
open GradientSelection.Pairwise

variable {ι V H : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V]
  [NormedAddCommGroup H] [InnerProductSpace ℝ H]

/-- The row caps and allowed raw edge dots at the observed instance. -/
def Admissible (G : SimpleGraph ι) (allowed : ι → ι → Set ℝ)
    (R : ι → ℝ) (X : ι → V) : Prop :=
  (∀ u, ‖X u‖ ≤ R u) ∧ ∀ u v, G.Adj u v → ⟪X u, X v⟫_ℝ ∈ allowed u v

/-- All other rows are at their caps and at least one of the pair is at its cap. -/
def OnCapBoundary (R : ι → ℝ) (i j : ι) (X : ι → V) : Prop :=
  (∀ u, u ≠ i → u ≠ j → ‖X u‖ = R u) ∧ (‖X i‖ = R i ∨ ‖X j‖ = R j)

def cosineGap (L M : AffineRow V H) (m : H) (x y : V) : ℝ :=
  normalizedDot (L.gradient x) m - normalizedDot (M.gradient y) m

variable [FiniteDimensional ℝ V] [CompleteSpace H]

private theorem scaled_gap (L M : AffineRow V H) (m : H) (hm : ‖m‖ = 1)
    (hL : 0 < ‖L.visible‖) (hM : 0 < ‖M.visible‖)
    (x y : V) (Q : V ≃ₗᵢ[ℝ] V) (q δ : ℝ) (hq : q * L.normalizer x = M.normalizer y) :
    M.normalizer y * (cosineGap L M m (Q x) (Q y) - δ) =
      q * ⟪L.visible, m⟫_ℝ - ⟪M.visible, m⟫_ℝ +
        unreadGap x y (q • L.pullback m) (M.pullback m) Q - δ * M.normalizer y := by
  rw [cosineGap, L.score_at_radius m hm x _ (Q.norm_map x),
    M.score_at_radius m hm y _ (Q.norm_map y)]
  have hleft (a : ℝ) : M.normalizer y * (a / L.normalizer x) = q * a := by
    rw [← hq]
    field_simp [(L.normalizer_pos hL x).ne']
  rw [mul_sub, mul_sub, hleft, mul_div_cancel₀ _ (M.normalizer_pos hM y).ne',
    unreadGap, real_inner_smul_right]
  ring

/-- Every completion has a boundary witness preserving the sign of either kind
of margin violation. The positive weighting by the second full norm is the
one in the manuscript's raw support calculation. -/
theorem exists_boundary_witness [Finite ι] (hd : 3 ≤ Module.finrank ℝ V)
    (G : SimpleGraph ι) (hG : G.IsAcyclic) (allowed : ι → ι → Set ℝ) (R : ι → ℝ)
    {i j : ι} (hij : i ≠ j) (L M : AffineRow V H) (m : H) (hm : ‖m‖ = 1)
    (hL : 0 < ‖L.visible‖) (hM : 0 < ‖M.visible‖)
    (δ : ℝ) (hδ : 0 ≤ δ) {X : ι → V} (hX : Admissible G allowed R X) :
    ∃ Z : ι → V, Admissible G allowed R Z ∧ OnCapBoundary R i j Z ∧
      M.normalizer (Z j) * (cosineGap L M m (Z i) (Z j) - δ) ≤
      M.normalizer (X j) * (cosineGap L M m (X i) (X j) - δ) := by
  classical
  obtain ⟨t, r, s, ht, hr, hrR, hs, hsR, hdi, hdj, hcap⟩ :=
    exists_boundary_radii hL hM (norm_nonneg (X i)) (norm_nonneg (X j)) (hX.1 i) (hX.1 j)
  let radii := Function.update (Function.update R j s) i r
  have hri : radii i = r := by simp [radii]
  have hrj : radii j = s := by simp [radii, hij.symm]
  have hother {u : ι} (hui : u ≠ i) (huj : u ≠ j) : radii u = R u := by simp [radii, hui, huj]
  have hradii (u : ι) : ‖X u‖ ≤ radii u ∧ radii u ≤ R u := by
    by_cases hi : u = i
    · simpa [hi, hri] using And.intro hr hrR
    by_cases hj : u = j
    · simpa [hj, hrj] using And.intro hs hsR
    simpa [hother hi hj] using hX.1 u
  obtain ⟨Y, hY, he, hpair⟩ := enlarge_forest_preserving_pair hd G hG X radii
    (fun u => (hradii u).1) i
  have hLi : L.normalizer (Y i) = t * L.normalizer (X i) := by
    simpa only [AffineRow.normalizer, hY, hri, fullNorm] using hdi
  have hMj : M.normalizer (Y j) = t * M.normalizer (X j) := by
    simpa only [AffineRow.normalizer, hY, hrj, fullNorm] using hdj
  let q := M.normalizer (X j) / L.normalizer (X i)
  have hqX : q * L.normalizer (X i) = M.normalizer (X j) :=
    div_mul_cancel₀ _ (L.normalizer_pos hL _).ne'
  have hqY : q * L.normalizer (Y i) = M.normalizer (Y j) := by rw [hLi, hMj, mul_left_comm, hqX]
  let v := q • L.pullback m
  let w := M.pullback m
  have hsup := rawSupport_mono ((hradii i).1.trans_eq (hY i).symm)
    ((hradii j).1.trans_eq (hY j).symm) (hpair j hij) v w
  obtain ⟨Q, hQ⟩ := (procrustes_minimum (Y i) (Y j) v w).1
  have horig := (procrustes_minimum (X i) (X j) v w).2
    (Set.mem_range_self (LinearIsometryEquiv.refl ℝ V))
  have hres : unreadGap (Y i) (Y j) v w Q ≤
      unreadGap (X i) (X j) v w (.refl ℝ V) := by
    rw [hQ]
    exact (neg_le_neg hsup).trans horig
  let Z (u : ι) := Q (Y u)
  have hZ (u : ι) : ‖Z u‖ = radii u := (Q.norm_map _).trans (hY u)
  refine ⟨Z, ⟨fun u => (hZ u).le.trans (hradii u).2, fun u v huv => ?_⟩,
    ⟨fun u hui huj => (hZ u).trans (hother hui huj), ?_⟩, ?_⟩
  · simpa only [Z, Q.inner_map_map, he u v huv] using hX.2 u v huv
  · simpa only [hZ, hri, hrj] using hcap
  · have hzj : M.normalizer (Z j) = M.normalizer (Y j) := by simp [Z, AffineRow.normalizer]
    rw [hzj]
    change M.normalizer (Y j) * (cosineGap L M m (Q (Y i)) (Q (Y j)) - δ) ≤ _
    rw [scaled_gap L M m hm hL hM _ _ Q q δ hqY]
    have hor := scaled_gap L M m hm hL hM (X i) (X j) (.refl ℝ V) q δ hqX
    change M.normalizer (X j) * (cosineGap L M m (X i) (X j) - δ) = _ at hor
    rw [hor]
    have heInc : M.normalizer (X j) ≤ M.normalizer (Y j) := by
      rw [hMj]
      exact le_mul_of_one_le_left (M.normalizer_pos hM _).le ht
    change _ + unreadGap (Y i) (Y j) v w Q - _ ≤ _ + unreadGap (X i) (X j) v w _ - _
    linarith only [hres, mul_le_mul_of_nonneg_left heInc hδ]

/-- Both the weak and strict universal margin decisions, including threshold zero. -/
theorem cap_boundary_iff [Finite ι] (hd : 3 ≤ Module.finrank ℝ V)
    (G : SimpleGraph ι) (hG : G.IsAcyclic) (allowed : ι → ι → Set ℝ) (R : ι → ℝ)
    {i j : ι} (hij : i ≠ j) (L M : AffineRow V H) (m : H) (hm : ‖m‖ = 1)
    (hL : 0 < ‖L.visible‖) (hM : 0 < ‖M.visible‖) (δ : ℝ) (hδ : 0 ≤ δ) :
    let gap := fun X : ι → V => cosineGap L M m (X i) (X j)
    ((∀ X, Admissible G allowed R X → δ ≤ gap X) ↔
      ∀ X, Admissible G allowed R X → OnCapBoundary R i j X → δ ≤ gap X) ∧
    ((∀ X, Admissible G allowed R X → δ < gap X) ↔
      ∀ X, Admissible G allowed R X → OnCapBoundary R i j X → δ < gap X) := by
  dsimp only
  constructor <;> constructor
  · exact fun h X hX _ => h X hX
  · intro h X hX
    obtain ⟨Z, hZ, hcap, hw⟩ := exists_boundary_witness hd G hG allowed R hij L M m hm hL hM δ hδ hX
    have hnon := mul_nonneg (M.normalizer_pos hM (Z j)).le (sub_nonneg.mpr (h Z hZ hcap))
    exact sub_nonneg.mp ((mul_nonneg_iff_of_pos_left (M.normalizer_pos hM _)).mp (hnon.trans hw))
  · exact fun h X hX _ => h X hX
  · intro h X hX
    obtain ⟨Z, hZ, hcap, hw⟩ := exists_boundary_witness hd G hG allowed R hij L M m hm hL hM δ hδ hX
    have hpos := mul_pos (M.normalizer_pos hM (Z j)) (sub_pos.mpr (h Z hZ hcap))
    exact sub_pos.mp ((mul_pos_iff_of_pos_left (M.normalizer_pos hM _)).mp (hpos.trans_le hw))

end GradientSelection.Forest
