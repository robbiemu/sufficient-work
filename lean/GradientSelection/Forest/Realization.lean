module

public import GradientSelection.Forest.Radius
public import Mathlib.Combinatorics.SimpleGraph.Acyclic

/-!
# Enlarging a forest while fixing a comparison dot

As in the manuscript, we retain witnessed values of interval observations.
We use an equivalent placement order: keep a common anchor during leaf
induction. Each restored leaf has at most one forest neighbor already placed.
Together with the anchor, this gives two constraints, so the triangle
construction also preserves all dots to that anchor.
-/

@[expose] public section

noncomputable section

namespace GradientSelection.Forest

open scoped InnerProductSpace

variable {ι V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] [FiniteDimensional ℝ V]

/-- In a nonempty finite induced forest there is a vertex with at most one neighbor.
A spanning tree of the complete graph containing the forest supplies a leaf. -/
private theorem exists_removable (G : SimpleGraph ι) (hG : G.IsAcyclic)
    (s : Finset ι) (hs : s.Nonempty) :
    ∃ u ∈ s, ∀ v ∈ s, ∀ w ∈ s, G.Adj u v → G.Adj u w → v = w := by
  classical
  let H := G.induce (s : Set ι)
  have : Nonempty ↥s := ⟨⟨hs.choose, hs.choose_spec⟩⟩
  rcases subsingleton_or_nontrivial ↥s with hsub | hnt
  · obtain ⟨u, hu⟩ := hs
    exact ⟨u, hu, fun v hv w hw _ _ =>
      congrArg Subtype.val (hsub.elim (⟨v, hv⟩ : ↥s) ⟨w, hw⟩)⟩
  obtain ⟨T, hHT, _, hT⟩ := SimpleGraph.connected_top.exists_isTree_le_of_le_of_isAcyclic
    (G := (⊤ : SimpleGraph ↥s)) (H := H) le_top (hG.induce _)
  obtain ⟨u, hu⟩ := hT.exists_vert_degree_one_of_nontrivial
  obtain ⟨p, _, hp⟩ := SimpleGraph.degree_eq_one_iff_existsUnique_adj.mp hu
  refine ⟨u, u.property, fun v hv w hw hv' hw' => ?_⟩
  have hvp := hp (⟨v, hv⟩ : ↥s) (hHT (show H.Adj u ⟨v, hv⟩ from hv'))
  have hwp := hp (⟨w, hw⟩ : ↥s) (hHT (show H.Adj u ⟨w, hw⟩ from hw'))
  exact congrArg Subtype.val (hvp.trans hwp.symm)

private theorem place_with_anchor (hd : 3 ≤ Module.finrank ℝ V)
    (G : SimpleGraph ι) (hG : G.IsAcyclic) (X : ι → V) (R : ι → ℝ)
    (hR : ∀ u, ‖X u‖ ≤ R u) {a A : V} (ha : ‖a‖ ≤ ‖A‖) (s : Finset ι) :
    ∃ Y : ι → V, (∀ u ∈ s, ‖Y u‖ = R u ∧ ⟪A, Y u⟫_ℝ = ⟪a, X u⟫_ℝ) ∧
      ∀ u ∈ s, ∀ v ∈ s, G.Adj u v → ⟪Y u, Y v⟫_ℝ = ⟪X u, X v⟫_ℝ := by
  classical
  refine s.strongInductionOn fun s ih => ?_
  ·
    rcases s.eq_empty_or_nonempty with rfl | hs
    · exact ⟨X, by simp⟩
    obtain ⟨u, hu, hunique⟩ := exists_removable G hG s hs
    obtain ⟨Y, hY, hedges⟩ := ih (s.erase u) (Finset.erase_ssubset hu)
    have place : ∃ y, ‖y‖ = R u ∧ ⟪A, y⟫_ℝ = ⟪a, X u⟫_ℝ ∧
        ∀ v ∈ s, G.Adj u v → ⟪Y v, y⟫_ℝ = ⟪X v, X u⟫_ℝ := by
      by_cases hn : ∃ v ∈ s, G.Adj u v
      · obtain ⟨p, hp, hup⟩ := hn
        obtain ⟨hpR, hap⟩ := hY p (Finset.mem_erase.mpr ⟨hup.ne', hp⟩)
        obtain ⟨y, hy, hay, hpy⟩ := attach_two_anchors hd ha
          ((hR p).trans_eq hpR.symm) hap.symm (X u) (R u) (hR u)
        exact ⟨y, hy, hay, fun v hv huv => hunique v hv p hp huv hup ▸ hpy⟩
      · obtain ⟨y, hy, hay, _⟩ := attach_two_anchors hd ha (b := (0 : V)) (B := 0)
          le_rfl (by simp) (X u) (R u) (hR u)
        exact ⟨y, hy, hay, fun v hv huv => (hn ⟨v, hv, huv⟩).elim⟩
    obtain ⟨y, hy, hay, hny⟩ := place
    refine ⟨Function.update Y u y, ?_, ?_⟩
    · intro v hv
      by_cases hvu : v = u
      · simpa [hvu] using And.intro hy hay
      · simpa [hvu] using hY v (Finset.mem_erase.mpr ⟨hvu, hv⟩)
    · intro v hv w hw hvw
      by_cases hvu : v = u
      · subst v
        simpa only [Function.update_self, Function.update_of_ne hvw.ne',
          real_inner_comm (Y w) y, real_inner_comm (X w) (X u)] using hny w hw hvw
      by_cases hwu : w = u
      · subst w
        simpa [hvu] using hny v hv hvw.symm
      simpa [hvu, hwu] using hedges v (Finset.mem_erase.mpr ⟨hvu, hv⟩)
        w (Finset.mem_erase.mpr ⟨hwu, hw⟩) hvw

/-- Raise every row to any prescribed larger radius while retaining every forest
dot and every off-diagonal dot with the chosen row. In particular the virtual
comparison edge is fixed for connected and disconnected endpoints alike. -/
theorem enlarge_forest_preserving_pair [Finite ι] (hd : 3 ≤ Module.finrank ℝ V)
    (G : SimpleGraph ι) (hG : G.IsAcyclic) (X : ι → V) (R : ι → ℝ)
    (hR : ∀ u, ‖X u‖ ≤ R u) (i : ι) :
    ∃ Y : ι → V, (∀ u, ‖Y u‖ = R u) ∧
      (∀ u v, G.Adj u v → ⟪Y u, Y v⟫_ℝ = ⟪X u, X v⟫_ℝ) ∧
      ∀ j, i ≠ j → ⟪Y i, Y j⟫_ℝ = ⟪X i, X j⟫_ℝ := by
  classical
  let := Fintype.ofFinite ι
  obtain ⟨A, hA, _, _⟩ := enlarge_two_dots hd 0 0 (X i) (R i) (hR i)
  obtain ⟨Y, hY, he⟩ := place_with_anchor hd G hG X R hR
    ((hR i).trans_eq hA.symm) Finset.univ
  refine ⟨Function.update Y i A, ?_, ?_, ?_⟩
  · intro u
    by_cases h : u = i
    · simpa [h] using hA
    · simpa [h] using (hY u (Finset.mem_univ _)).1
  · intro u v huv
    by_cases hu : u = i
    · subst u
      simpa [huv.ne'] using (hY v (Finset.mem_univ _)).2
    by_cases hv : v = i
    · subst v
      simpa only [Function.update_of_ne hu, Function.update_self,
        real_inner_comm (Y u) A, real_inner_comm (X u) (X i)] using (hY u (Finset.mem_univ _)).2
    simpa [hu, hv] using he u (Finset.mem_univ _) v (Finset.mem_univ _) huv
  · intro j hij
    simpa [hij.symm] using (hY j (Finset.mem_univ _)).2

end GradientSelection.Forest
