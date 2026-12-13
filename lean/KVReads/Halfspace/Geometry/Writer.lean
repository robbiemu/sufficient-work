module

public import KVReads.Halfspace.Geometry.Signs
public import KVReads.Halfspace.Geometry.Corners

/-!
# From a sample to a query-independent header

Enumerate all intersections of the cube facets and sampled zero planes.
For a live query, orienting the latter selects the closed sample cell.
Changing the orientation preserves both the zero plane and its homogeneous
kernel. Every corner of this particular cell was therefore published.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset Plane

variable {d n : ℕ}

def upper (i : Fin n) : Plane n := ⟨Pi.single i 1, 1⟩

def lower (i : Fin n) : Plane n := ⟨Pi.single i (-1), 1⟩

def facets (n : ℕ) : List (Plane n) := List.ofFn upper ++ List.ofFn lower

@[simp] theorem facets_length (n : ℕ) : (facets n).length = 2 * n := by
  simp [facets, two_mul]

theorem mem_facets {p : Plane n} :
    p ∈ facets n ↔ (∃ i, upper i = p) ∨ ∃ i, lower i = p := by
  simp [facets, List.mem_ofFn]

def zeroPlane (k : Key d) : Plane (d+1) := ⟨normal k, 0⟩

def planes (s : List (Key d)) := s.map zeroPlane ++ facets (d+1)

/-- The published data depend on the sample and the dimension only. -/
def publish (s : List (Key d)) : Header d := ⟨s, vertices (planes s)⟩

theorem publish_nodup (s : List (Key d)) : (publish s).vertices.Nodup :=
  vertices_nodup _

theorem publish_length (s : List (Key d)) :
    (publish s).vertices.length ≤ (s.length + 2 * (d+1)) ^ (d+1) := by
  simpa only [publish, planes, List.length_append, List.length_map, facets_length] using
    vertices_length (planes s)

def orient (z : Point d) (k : Key d) : Plane (d+1) :=
  if 0 < form k z then ⟨-normal k, 0⟩ else zeroPlane k

def region (s : List (Key d)) (z : Point d) : Finset (Plane (d+1)) :=
  (s.map (orient z) ++ facets (d+1)).toFinset

variable {s : List (Key d)} {z x : Point d}

theorem mem_region {p : Plane (d+1)} :
    p ∈ region s z ↔ (∃ k ∈ s, orient z k = p) ∨ p ∈ facets (d+1) := by
  simp only [region, List.mem_toFinset, List.mem_append, List.mem_map]

theorem region_bounded (s : List (Key d)) (z : Point d) : Bounded (region s z) := by
  intro v hv
  obtain ⟨i, hi⟩ := Function.ne_iff.mp hv
  change v i ≠ 0 at hi
  rcases hi.lt_or_gt with h | h
  · refine ⟨lower i, mem_region.mpr (.inr (mem_facets.mpr (.inr ⟨i, rfl⟩))), ?_⟩
    simpa [lower, single_dotProduct] using h
  · refine ⟨upper i, mem_region.mpr (.inr (mem_facets.mpr (.inl ⟨i, rfl⟩))), ?_⟩
    simpa [upper, single_dotProduct] using h

theorem feasible_self (s : List (Key d)) (hc : ∀ i, |z i| ≤ 1) :
    Feasible (region s z) z := by
  intro p hp
  rcases mem_region.mp hp with ⟨k, _, rfl⟩ | hf
  · unfold orient
    split
    · rename_i h
      simpa [neg_dotProduct, form] using h.le
    · rename_i h
      exact le_of_not_gt h
  rcases mem_facets.mp hf with ⟨i, rfl⟩ | ⟨i, rfl⟩
  · simpa [upper, single_dotProduct] using (abs_le.mp (hc i)).2
  · simpa [lower, single_dotProduct, neg_le] using (abs_le.mp (hc i)).1

theorem cube_of_feasible (hx : Feasible (region s z) x) (i : Fin (d+1)) : |x i| ≤ 1 := by
  have hl := hx (lower i) (mem_region.mpr (.inr (mem_facets.mpr (.inr ⟨i, rfl⟩))))
  have hu := hx (upper i) (mem_region.mpr (.inr (mem_facets.mpr (.inl ⟨i, rfl⟩))))
  simp only [upper, lower, single_dotProduct, one_mul, neg_one_mul] at hu hl
  exact abs_le.mpr ⟨neg_le.mp hl, hu⟩

theorem compatible_of_feasible (hx : Feasible (region s z) x) : compatible s x z := by
  intro k hk
  have h := hx (orient z k) (mem_region.mpr (.inl ⟨k, hk, rfl⟩))
  unfold orient at h
  split at h
  · rename_i hpos
    apply mul_nonneg _ hpos.le
    simpa [form, neg_dotProduct] using h
  · rename_i hnonpos
    exact mul_nonneg_of_nonpos_of_nonpos h (le_of_not_gt hnonpos)

theorem spans_unoriented (hc : Spans (active (region s z) x)) :
    Spans (active (planes s).toFinset x) := by
  intro v hv
  apply hc v
  intro p hp
  obtain ⟨hmem, he⟩ := mem_filter.mp hp
  rcases mem_region.mp hmem with ⟨k, hk, rfl⟩ | hf
  · have hzero : zeroPlane k ∈ (planes s).toFinset :=
      List.mem_toFinset.mpr (List.mem_append.mpr (.inl (List.mem_map.mpr ⟨k, hk, rfl⟩)))
    unfold orient at he ⊢
    split at he
    · rename_i hpos
      have ha : (zeroPlane k).a ⬝ᵥ x = (zeroPlane k).b := by
        simpa [zeroPlane, neg_dotProduct] using he
      have hd := hv _ (mem_filter.mpr ⟨hzero, ha⟩)
      simpa [hpos, zeroPlane, neg_dotProduct] using hd
    · rename_i hnonpos
      rw [ite_eq_right hnonpos]
      exact hv _ (mem_filter.mpr ⟨hzero, he⟩)
  · exact hv _ (mem_filter.mpr
      ⟨List.mem_toFinset.mpr (List.mem_append.mpr (.inr hf)), he⟩)

/-- The query belongs to the convex hull of the cell-filtered vertices,
even on a face of the cube or for a sample with repeated indices. -/
theorem cell_hull (s : List (Key d)) (hc : ∀ i, |z i| ≤ 1) :
    z ∈ convexHull ℚ {x | x ∈ cell (publish s) z} := by
  apply Plane.hull (region_bounded s z) (convex_convexHull ℚ _) _ (feasible_self s hc)
  intro x hx hcorner
  apply subset_convexHull ℚ _
  exact mem_cell.mpr ⟨corner_mem (cube_of_feasible hx) (spans_unoriented hcorner),
    compatible_of_feasible hx⟩

end KVReads.Halfspace.Geometry
