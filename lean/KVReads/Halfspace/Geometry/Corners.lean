module

public import KVReads.Halfspace.Geometry.Polytope
public import KVReads.Halfspace.Geometry.Pack
public import Mathlib.Data.List.Dedup
public import Mathlib.LinearAlgebra.Matrix.Rank

/-!
# Enumerating the intersections

At a corner the active normals span the ambient space. Extract a square
independent subfamily; the tuple enumerator includes this subfamily, so
the exact solver recovers the corner. No general position is needed.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry.Plane

open Matrix Finset

variable {n : ℕ}

def system (f : Fin n → Plane n) : Matrix (Fin n) (Fin n) ℚ :=
  of fun i => (f i).a

/-- Extract `n` independent equations, including when some active planes
coincide. -/
theorem Spans.square {P : Finset (Plane n)} (hp : Spans P) :
    ∃ f : Fin n → Plane n, (∀ i, f i ∈ P) ∧ (system f).det ≠ 0 := by
  let A : Matrix P (Fin n) ℚ := of fun i => i.val.a
  have inj : Function.Injective A.mulVec := by
    intro u v h
    have hzero : A *ᵥ (u - v) = 0 := by rw [mulVec_sub, h, sub_self]
    apply sub_eq_zero.mp
    exact hp _ (fun p hmem => congrFun hzero ⟨p, hmem⟩)
  have hA : A.rank = n := by
    have hli : LinearIndependent ℚ Aᵀ.row :=
      row_transpose A ▸ (mulVec_injective_iff.mp inj)
    rw [← rank_transpose, hli.rank_matrix, Fintype.card_fin]
  obtain ⟨κ, a, ha, hspan, hi⟩ := exists_linearIndependent' ℚ A.row
  let := Fintype.ofInjective a ha
  let B : Matrix κ (Fin n) ℚ := of (A.row ∘ a)
  have hB : LinearIndependent ℚ B.row := hi
  have hcard : Fintype.card κ = n := by
    refine Eq.trans ?_ hA
    rw [← hB.rank_matrix, rank_eq_finrank_span_row, rank_eq_finrank_span_row]
    exact congrArg (fun W : Submodule ℚ (Fin n → ℚ) => Module.finrank ℚ W) hspan
  let e := (Fintype.equivFinOfCardEq hcard).symm
  refine ⟨fun i => a (e i), fun i => (a (e i)).property, ?_⟩
  rw [← isUnit_iff_ne_zero, ← isUnit_iff_isUnit_det, ← vecMul_injective_iff_isUnit,
    vecMul_injective_iff]
  exact hi.comp e e.injective

def intersect (f : Fin n → Plane n) : Option (Fin n → ℚ) :=
  let A := system f
  if A.det = 0 then none
  else
    let coordinates := Vector.ofFn (solve A (fun i => (f i).b))
    let x := fromVector coordinates
    if ∀ j, |x j| ≤ 1 then some x else none

def vertices (P : List (Plane n)) : List (Fin n → ℚ) :=
  ((tuples P n).filterMap intersect).dedup

theorem vertices_nodup (P : List (Plane n)) : (vertices P).Nodup :=
  List.nodup_dedup _

theorem vertices_length (P : List (Plane n)) : (vertices P).length ≤ P.length ^ n :=
  (List.dedup_sublist _).length_le.trans
    ((List.length_filterMap_le _ _).trans_eq (length_tuples P n))

theorem mem_vertices {P : List (Plane n)} {x : Fin n → ℚ} :
    x ∈ vertices P ↔ ∃ f : Fin n → Plane n, (∀ i, f i ∈ P) ∧ intersect f = some x := by
  simp only [vertices, List.mem_dedup, List.mem_filterMap, mem_tuples]

theorem corner_mem {P : List (Plane n)} {x : Fin n → ℚ}
    (hc : ∀ i, |x i| ≤ 1) (hsp : Spans (active P.toFinset x)) : x ∈ vertices P := by
  obtain ⟨f, hf, hdet⟩ := hsp.square
  have he : system f *ᵥ x = fun i => (f i).b :=
    funext fun i => (mem_filter.mp (hf i)).2
  apply mem_vertices.mpr
  refine ⟨f, fun i => List.mem_toFinset.mp (mem_filter.mp (hf i)).1, ?_⟩
  simp only [intersect, fromVector_ofFn, ite_eq_right hdet, ← he, solve_eq hdet, ite_eq_left hc]

end KVReads.Halfspace.Geometry.Plane
