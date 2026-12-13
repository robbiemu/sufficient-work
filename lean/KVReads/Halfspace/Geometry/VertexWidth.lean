module

public import KVReads.Halfspace.Geometry.MatrixWidth
public import KVReads.Halfspace.Geometry.Writer

/-!
# Width of each published rational coordinate

The writer's input coefficients are integers and cube constants.
Cramer's rule bounds the actual stored fractions by a constant times
the width of the input, including for dependent or repeated samples.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset Matrix Plane

variable {d n t : ℕ}

def vertexFactor : ℕ := solveFactor 130

theorem vertexFactor_pos : 0 < vertexFactor := solveFactor_pos _

theorem fits_normal {k : Key d} (hk : ∀ j, (k j).natAbs ≤ 2^t) (j : Fin (d+1)) :
    Fits t (normal k j) := by
  refine Fin.cases ?_ (fun i => ?_) j
  · exact (Fits.one t).neg
  · exact Fits.intCast (hk i)

namespace Plane

def Sized (t : ℕ) (p : Plane n) : Prop := (∀ j, Fits t (p.a j)) ∧ Fits t p.b

theorem sized_facet {p : Plane n} (hp : p ∈ facets n) : Sized t p := by
  rcases mem_facets.mp hp with ⟨i, rfl⟩ | ⟨i, rfl⟩
  · refine ⟨fun j => ?_, Fits.one _⟩
    simp only [upper, Pi.single_apply]
    split
    · exact Fits.one _
    · exact Fits.zero _
  · refine ⟨fun j => ?_, Fits.one _⟩
    simp only [lower, Pi.single_apply]
    split
    · exact (Fits.one _).neg
    · exact Fits.zero _

theorem sized_plane {s : List (Key d)} (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t)
    {p : Plane (d+1)} (hp : p ∈ planes s) : Sized t p := by
  rcases List.mem_append.mp hp with hm | hf
  · obtain ⟨k, hk, rfl⟩ := List.mem_map.mp hm
    exact ⟨fits_normal (hs k hk), Fits.zero _⟩
  · exact sized_facet hf

theorem sized_system {f : Fin n → Plane n} (hn : n ≤ 130) (hf : ∀ i, Sized t (f i))
    (j : Fin n) : Fits (vertexFactor * (t+1)) (solve (system f) (fun i => (f i).b) j) :=
  Fits.square hn (Nat.succ_pos t)
    (fun i l => ((hf i).1 l).mono (Nat.le_succ _)) (fun i => (hf i).2.mono (Nat.le_succ _)) j

theorem sized_intersection {f : Fin n → Plane n} (hn : n ≤ 130)
    (hf : ∀ i, Sized t (f i)) {x : Fin n → ℚ} (he : intersect f = some x) (j : Fin n) :
    Fits (vertexFactor * (t+1)) (x j) := by
  simp only [intersect, fromVector_ofFn] at he
  split_ifs at he
  have h := Option.some.inj he
  rw [← h]
  exact sized_system hn hf j

end Plane

theorem vertex_width (s : List (Key d)) (hd : d ≤ 128)
    (hs : ∀ k ∈ s, ∀ j, (k j).natAbs ≤ 2^t)
    {u : Point d} (hu : u ∈ (publish s).vertices) (j : Fin (d+1)) :
    Fits (vertexFactor * (t+1)) (u j) := by
  obtain ⟨f, hf, he⟩ := mem_vertices.mp hu
  exact sized_intersection (by omega) (fun i => sized_plane hs (hf i)) he j

/-- The raw threshold coordinate has magnitude at most `2^(t+2)`. -/
theorem raw_width {Q : Key d} {T : ℤ} (hq : ∀ j, (Q j).natAbs ≤ 2^t)
    (ht : T.natAbs ≤ 2^t) (j : Fin (d+1)) : Fits (t+2) (raw Q T j) := by
  refine Fin.cases ?_ (fun i => ?_) j
  · rw [raw, cons_val_zero]
    apply Fits.intCast
    refine (Int.natAbs_sub_le _ _).trans ?_
    rw [Int.natAbs_mul, show (2:ℤ).natAbs = 2 by decide, pow_add]
    have := Nat.one_le_pow t 2 (by decide)
    omega
  · rw [raw, cons_val_succ]
    apply Fits.intCast
    rw [Int.natAbs_mul, show (2:ℤ).natAbs = 2 by decide, pow_add]
    have := hq i
    omega

theorem query_width {Q : Key d} {T : ℤ} (hq : ∀ j, (Q j).natAbs ≤ 2^t)
    (ht : T.natAbs ≤ 2^t) (j : Fin (d+1)) : Fits (4*(t+1)) (query Q T j) := by
  obtain ⟨i, _, hscale⟩ := exists_mem_eq_sup' univ_nonempty (fun i => |raw Q T i|)
  rw [query, scale, hscale, Pi.smul_apply, smul_eq_mul]
  exact ((raw_width hq ht i).abs.inv.mul (raw_width hq ht j)).mono (by omega)

end KVReads.Halfspace.Geometry
