module

public import KVReads.Halfspace.Geometry.Writer
public import KVReads.Halfspace.Sampling.Check

/-!
# Correspondence with the sampling experiment

The union bound is over pairs of lists of defining positions. The executed
writer checks pairs of distinct vertex values, after dropping singular
systems, outside intersections and duplicates. These predicates coincide.
Reindexing by row ID keeps repeated numerical keys as separate draws.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

variable {m s d n : ℕ}

def facetAt (i : Fin (2 * n)) : Plane n :=
  (facets n).get (i.cast (facets_length n).symm)

theorem mem_facets_iff_index {p : Plane n} :
    p ∈ facets n ↔ ∃ i, facetAt i = p := by
  constructor
  · intro hp
    obtain ⟨j, rfl⟩ := List.mem_iff_get.mp hp
    exact ⟨j.cast (facets_length n), rfl⟩
  · rintro ⟨i, rfl⟩
    exact List.get_mem _ _

def drawKeys (K : Fin m → Key d) (ω : Sampling.Draw m s) : List (Key d) :=
  List.ofFn (K ∘ ω)

def planeAt (K : Fin m → Key d) : Fin m ⊕ Fin (2 * (d+1)) → Plane (d+1)
  | .inl i => zeroPlane (K i)
  | .inr j => facetAt j

def intersection (K : Fin m → Key d) (ℓ : Sampling.Basis (d+1) m) : Option (Point d) :=
  Plane.intersect (planeAt K ∘ ℓ)

def separates (K : Fin m → Key d) (u v : Point d) (i : Fin m) : Bool :=
  decide (form (K i) u * form (K i) v < 0)

variable (K : Fin m → Key d) (ω : Sampling.Draw m s)

theorem mem_planes_iff_index (p : Plane (d+1)) :
    p ∈ planes (drawKeys K ω) ↔
      ∃ j : Fin s ⊕ Fin (2 * (d+1)), planeAt K (Sum.map ω id j) = p := by
  simp only [planes, List.mem_append, List.mem_map, drawKeys, List.mem_ofFn,
    mem_facets_iff_index]
  constructor
  · rintro (⟨k, ⟨i, rfl⟩, rfl⟩ | ⟨j, rfl⟩)
    · exact ⟨.inl i, rfl⟩
    · exact ⟨.inr j, rfl⟩
  · rintro ⟨i | j, rfl⟩
    · exact .inl ⟨_, ⟨i, rfl⟩, rfl⟩
    · exact .inr ⟨j, rfl⟩

theorem mem_vertices_iff_realize (u : Point d) :
    u ∈ (publish (drawKeys K ω)).vertices ↔
      ∃ x : Sampling.Basis (d+1) s, Sampling.realize (intersection K) ω x = some u := by
  rw [publish, Plane.mem_vertices]
  constructor
  · rintro ⟨f, hm, he⟩
    choose x hx using fun i => (mem_planes_iff_index K ω (f i)).mp (hm i)
    refine ⟨x, ?_⟩
    exact (congrArg Plane.intersect (funext hx)).trans he
  · rintro ⟨x, he⟩
    exact ⟨_, fun i => (mem_planes_iff_index K ω _).mpr ⟨x i, rfl⟩, he⟩

theorem compatible_iff_missed (u v : Point d) :
    compatible (drawKeys K ω) u v ↔ ∀ i, separates K u v (ω i) = false := by
  simp [compatible, drawKeys, List.mem_ofFn, separates]

theorem passes_iff_pairCheck :
    Sampling.passes (intersection K) (separates K) ω = true ↔
      PairCheck K univ (publish (drawKeys K ω)) := by
  rw [Sampling.passes_iff]
  have hcard (u v : Point d) :
      (univ.filter fun i => separates K u v i = true).card ≤
        m / (2 * (d + 1 + 1).choose 2) ↔
      (separators K univ u v).card ≤ (univ : Finset (Fin m)).card / (2 * pairCount d) := by
    simp [separates, separators, pairCount]
  constructor
  · intro ok u hu v hv hm
    obtain ⟨x, hx⟩ := (mem_vertices_iff_realize K ω u).mp hu
    obtain ⟨y, hy⟩ := (mem_vertices_iff_realize K ω v).mp hv
    exact (hcard u v).mp (ok x y u v hx hy ((compatible_iff_missed K ω u v).mp hm))
  · intro ok x y u v hx hy hm
    exact (hcard u v).mpr (ok u ((mem_vertices_iff_realize K ω u).mpr ⟨x, hx⟩)
      v ((mem_vertices_iff_realize K ω v).mpr ⟨y, hy⟩) ((compatible_iff_missed K ω u v).mpr hm))

/-- A finite node may be numbered in any order. The correspondence does
not identify indices whose keys happen to agree. -/
theorem pairCheck_reindex {R : Type} [DecidableEq R] (keys : R → Key d)
    (rows : Finset R) (e : Fin rows.card ≃ rows) (h : Header d) :
    PairCheck (fun i => keys (e i)) univ h ↔ PairCheck keys rows h := by
  let f : Fin rows.card → R := fun i => e i
  have hi : Function.Injective f := Subtype.val_injective.comp e.injective
  have hr : univ.image f = rows := by
    ext i
    simp only [mem_image, mem_univ, true_and]
    exact ⟨by rintro ⟨j, rfl⟩; exact (e j).property,
      fun h => ⟨e.symm ⟨i, h⟩, congrArg Subtype.val (e.apply_symm_apply ⟨i, h⟩)⟩⟩
  have hcard (u v : Point d) : (separators keys rows u v).card =
      (separators (fun i => keys (e i)) univ u v).card := by
    calc
      _ = (separators keys (univ.image f) u v).card := by rw [hr]
      _ = _ := by rw [separators, filter_image, card_image_of_injective _ hi]; rfl
  simp only [PairCheck, hcard, card_univ, Fintype.card_fin]

variable {R : Type} [DecidableEq R] (keys : R → Key d) (rows : Finset R)
  (e : Fin rows.card ≃ rows)

/-- Realize a successful experiment as an ordered list of original row IDs. -/
theorem exists_sample_of_passes
    (ok : ∃ tape : Sampling.Draw rows.card s,
      Sampling.passes (intersection fun i => keys (e i)) (separates fun i => keys (e i))
        tape = true) :
    ∃ ids : List R, ids.length = s ∧ (∀ i ∈ ids, i ∈ rows) ∧
      PairCheck keys rows (publish (ids.map keys)) := by
  obtain ⟨tape, ht⟩ := ok
  refine ⟨List.ofFn fun i => (e (tape i)).val, List.length_ofFn, ?_, ?_⟩
  · intro i hi
    obtain ⟨j, rfl⟩ := List.mem_ofFn.mp hi
    exact (e (tape j)).property
  · rw [← pairCheck_reindex keys rows e, List.map_ofFn]
    exact (passes_iff_pairCheck _ tape).mp ht

end KVReads.Halfspace.Geometry
