module

public import KVReads.Halfspace.Geometry.Dual
public import Mathlib.Analysis.Convex.Hull
public import Mathlib.Data.Finset.Powerset

/-!
# Published signs and the writer's pair test

Vertices in `Header` are in a fixed traversal order. Two subsets of those
vertices encode a ternary signature, with both bits clear for a zero. Thus
classification uses only finite data, with no reference to the original keys.
The sets refer to the vertex values themselves, rather than their offsets.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

structure Header (d : ℕ) where
  sample : List (Key d)
  vertices : List (Point d)

structure Label (d : ℕ) where
  pos : Finset (Point d)
  neg : Finset (Point d)
  deriving DecidableEq

variable {d : ℕ}

def signature (h : Header d) (k : Key d) : Label d where
  pos := h.vertices.toFinset.filter fun u => 0 < form k u
  neg := h.vertices.toFinset.filter fun u => form k u < 0

/-- Two zeros, or one zero and a strict sign, are compatible. -/
def compatible (sample : List (Key d)) (u v : Point d) : Prop :=
  ∀ k ∈ sample, 0 ≤ form k u * form k v

instance (s : List (Key d)) (u v : Point d) : Decidable (compatible s u v) := by
  unfold compatible
  infer_instance

def cell (h : Header d) (z : Point d) : List (Point d) :=
  h.vertices.filter (fun u => decide (compatible h.sample u z))

@[simp] theorem mem_cell {h : Header d} {u z : Point d} :
    u ∈ cell h z ↔ u ∈ h.vertices ∧ compatible h.sample u z := by
  simp [cell]

def classify (S : Finset (Point d)) (l : Label d) : Decision :=
  if Disjoint S l.neg then .accept
  else if Disjoint S l.pos then .reject
  else .recurse

/-- A rational support in the closed sample cell. The reader will construct
it from the sample and vertex records. -/
structure Supports (h : Header d) (z : Point d) (S : Finset (Point d)) : Prop where
  inside : ∀ u ∈ S, u ∈ cell h z
  size : S.card ≤ d + 2
  hull : z ∈ convexHull ℚ (S : Set (Point d))

/-- There are `D + 1 = d + 2` support positions and at most this many pairs. -/
def pairCount (d : ℕ) : ℕ := (d + 2).choose 2

variable {R : Type}

def separators (K : R → Key d) (rows : Finset R) (u v : Point d) : Finset R :=
  rows.filter fun i => form (K i) u * form (K i) v < 0

def PairCheck (K : R → Key d) (rows : Finset R) (h : Header d) : Prop :=
  ∀ u ∈ h.vertices, ∀ v ∈ h.vertices, compatible h.sample u v →
    (separators K rows u v).card ≤ rows.card / (2 * pairCount d)

instance (K : R → Key d) (rows : Finset R) (h : Header d) :
    Decidable (PairCheck K rows h) := by
  unfold PairCheck
  infer_instance

namespace Supports

variable {Q : Key d} {T : ℤ} {h : Header d} {S : Finset (Point d)}
    (support : Supports h (query Q T) S)

include support

theorem vertex {u : Point d} (hu : u ∈ S) : u ∈ h.vertices :=
  (mem_cell.mp (support.inside u hu)).1

theorem pair {u v : Point d} (hu : u ∈ S) (hv : v ∈ S) :
    compatible h.sample u v := by
  intro k hk
  have ha := (mem_cell.mp (support.inside u hu)).2 k hk
  have hb := (mem_cell.mp (support.inside v hv)).2 k hk
  apply nonneg_of_mul_nonneg_left _ (sq_pos_of_ne_zero (query_ne_zero Q k T))
  rw [sq, mul_mul_mul_comm]
  exact mul_nonneg ha hb

omit support in
theorem form_linear (k : Key d) : IsLinearMap ℚ (form k) where
  map_add := dotProduct_add _
  map_smul a x := dotProduct_smul a _ x

theorem accept {k : Key d} (hc : classify S (signature h k) = .accept) : T ≤ dot Q k := by
  have hdis : Disjoint S (signature h k).neg := by
    unfold classify at hc
    split_ifs at hc
    assumption
  have hs : (S : Set (Point d)) ⊆ {u | 0 ≤ form k u} := by
    intro u hu
    exact le_of_not_gt fun hneg => disjoint_left.mp hdis hu
      (mem_filter.mpr ⟨List.mem_toFinset.mpr (support.vertex hu), hneg⟩)
  have hq : 0 ≤ form k (query Q T) :=
    convexHull_min hs (convex_halfSpace_ge (form_linear k) 0) support.hull
  exact (query_pos_iff Q k T).mp (hq.lt_of_ne (query_ne_zero Q k T).symm)

theorem reject {k : Key d} (hc : classify S (signature h k) = .reject) : dot Q k < T := by
  have hdis : Disjoint S (signature h k).pos := by
    unfold classify at hc
    split_ifs at hc
    assumption
  have hs : (S : Set (Point d)) ⊆ {u | form k u ≤ 0} := by
    intro u hu
    exact le_of_not_gt fun hpos => disjoint_left.mp hdis hu
      (mem_filter.mpr ⟨List.mem_toFinset.mpr (support.vertex hu), hpos⟩)
  have hq : form k (query Q T) ≤ 0 :=
    convexHull_min hs (convex_halfSpace_le (form_linear k) 0) support.hull
  exact lt_of_not_ge fun hle => (query_pos_iff Q k T).mpr hle |>.not_ge hq

omit support in
theorem recurse {k : Key d} (hc : classify S (signature h k) = .recurse) :
    ∃ u ∈ S, ∃ v ∈ S, form k u * form k v < 0 := by
  unfold classify at hc
  split_ifs at hc with hn hp
  obtain ⟨u, hu, hneg⟩ := not_disjoint_iff.mp hn
  obtain ⟨v, hv, hpos⟩ := not_disjoint_iff.mp hp
  exact ⟨u, hu, v, hv,
    mul_neg_of_neg_of_pos (mem_filter.mp hneg).2 (mem_filter.mp hpos).2⟩

end Supports

end KVReads.Halfspace.Geometry
