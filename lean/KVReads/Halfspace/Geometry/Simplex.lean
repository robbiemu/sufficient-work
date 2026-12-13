module

public import KVReads.Halfspace.Geometry.Signs
public import KVReads.Halfspace.Geometry.Systems
public import KVReads.Halfspace.Geometry.Pack
public import Mathlib.Analysis.Convex.Caratheodory
public import Mathlib.LinearAlgebra.Matrix.Rank

/-!
# Executable search for positive coefficients in the sample cell

Augment each vertex by a leading one. The resulting matrix tests the
normalization and the represented point in one rational equality. Enumerate
ordered tuples up to length `D + 1`. Carathéodory guarantees a successful
tuple whenever the cell vertices span the query by convex combination.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Matrix Finset

variable {d r : ℕ}

def augment (p : Fin r → Point d) : Matrix (Fin (d + 2)) (Fin r) ℚ :=
  of fun i j => vecCons 1 (p j) i

theorem augment_mulVec (p : Fin r → Point d) (w : Fin r → ℚ) :
    augment p *ᵥ w = vecCons (∑ j, w j) (∑ j, w j • p j) := by
  ext i
  refine Fin.cases ?_ (fun t => ?_) i
  · simp [augment, mulVec, dotProduct]
  · simp [augment, mulVec, dotProduct, mul_comm]

theorem augment_injective {p : Fin r → Point d} (hi : AffineIndependent ℚ p) :
    Function.Injective (augment p).mulVec := by
  intro u v h
  rw [augment_mulVec, augment_mulVec, vecCons_inj] at h
  have hs : ∑ j, (u - v) j = 0 := by simp [sum_sub_distrib, h.1]
  have hp : ∑ j, (u - v) j • p j = 0 := by simp [sub_smul, sum_sub_distrib, h.2]
  exact sub_eq_zero.mp (funext fun j => hi.eq_zero_of_sum_eq_zero hs hp j (mem_univ _))

theorem simplex_size {p : Fin r → Point d} (hi : AffineIndependent ℚ p) :
    r ≤ d + 2 := by
  have hc := (mulVec_injective_iff.mp (augment_injective hi)).fintype_card_le_finrank
  simpa only [Module.finrank_pi, Fintype.card_fin] using hc

/-- The dependent pair records the length of a tuple. -/
abbrev Candidate (d : ℕ) := Σ r, Fin r → Point d

def candidates (V : List (Point d)) : List (Candidate d) :=
  (List.range (d + 3)).flatMap fun r => (tuples V r).map (Sigma.mk r)

theorem mem_candidates {V : List (Point d)} {p : Fin r → Point d} :
    (⟨r, p⟩ : Candidate d) ∈ candidates V ↔ r ≤ d + 2 ∧ ∀ i, p i ∈ V := by
  rw [candidates, List.mem_flatMap]
  constructor
  · rintro ⟨s, hs, hm⟩
    obtain ⟨q, hq, he⟩ := List.mem_map.mp hm
    cases he
    exact ⟨Nat.le_of_lt_succ (List.mem_range.mp hs), mem_tuples.mp hq⟩
  · rintro ⟨hr, hp⟩
    exact ⟨r, List.mem_range.mpr (Nat.lt_succ_of_le hr),
      List.mem_map.mpr ⟨p, mem_tuples.mpr hp, rfl⟩⟩

def simplexTest (z : Point d) (t : Candidate d) : Bool :=
  let A := augment t.2
  let b := vecCons 1 z
  let coefficients := Vector.ofFn (solveTall A b)
  let w := fromVector coefficients
  decide ((∀ i, 0 < w i) ∧ A *ᵥ w = b)

theorem simplexTest_true {z : Point d} {p : Fin r → Point d} {w : Fin r → ℚ}
    (hi : AffineIndependent ℚ p) (hw : ∀ i, 0 < w i)
    (hs : ∑ i, w i = 1) (hz : ∑ i, w i • p i = z) :
    simplexTest z ⟨r, p⟩ = true := by
  have he : augment p *ᵥ w = vecCons 1 z := by rw [augment_mulVec, hs, hz]
  simp only [simplexTest, fromVector_ofFn, decide_eq_true_eq]
  rw [← he, solveTall_eq (augment_injective hi)]
  exact ⟨hw, rfl⟩

theorem exists_simplex {z : Point d} {V : List (Point d)}
    (hz : z ∈ convexHull ℚ {x | x ∈ V}) :
    ∃ t ∈ candidates V, simplexTest z t = true := by
  obtain ⟨ι, _, p, w, hp, hi, hw, hs, he⟩ := eq_pos_convex_span_of_mem_convexHull hz
  let e := (Fintype.equivFin ι).symm
  have hi' := hi.comp_embedding e.toEmbedding
  refine ⟨⟨_, p ∘ e⟩, mem_candidates.mpr ⟨simplex_size hi', ?_⟩, ?_⟩
  · exact fun i => hp ⟨e i, rfl⟩
  · exact simplexTest_true (w := w ∘ e) hi' (fun i => hw (e i))
      ((e.sum_comp w).trans hs) ((e.sum_comp (fun i => w i • p i)).trans he)

/-- Return the first valid support. The empty default is unreachable
when the writer enumerates all intersections. -/
def support (h : Header d) (z : Point d) : Finset (Point d) :=
  let coordinates := Vector.ofFn z
  let point := fromVector coordinates
  match (candidates (cell h point)).find? (simplexTest point) with
  | none => ∅
  | some t => (List.ofFn t.2).toFinset

theorem support_spec {h : Header d} {z : Point d}
    (hz : z ∈ convexHull ℚ {x | x ∈ cell h z}) : Supports h z (support h z) := by
  simp only [support, fromVector_ofFn]
  cases he : (candidates (cell h z)).find? (simplexTest z) with
  | none =>
    obtain ⟨t, ht, hp⟩ := exists_simplex hz
    exact (List.find?_eq_none.mp he t ht hp).elim
  | some t =>
    obtain ⟨r, p⟩ := t
    obtain ⟨hr, hp⟩ := mem_candidates.mp (List.mem_of_find?_eq_some he)
    have htest := List.find?_some he
    simp only [simplexTest, fromVector_ofFn, decide_eq_true_eq, augment_mulVec, vecCons_inj] at htest
    refine ⟨?_, ?_, ?_⟩
    · intro u hu
      obtain ⟨i, rfl⟩ := List.mem_ofFn.mp (List.mem_toFinset.mp hu)
      exact hp i
    · exact (List.toFinset_card_le _).trans (by rw [List.length_ofFn]; exact hr)
    · suffices ∀ i ∈ (univ : Finset (Fin r)), p i ∈ convexHull ℚ
          ((List.ofFn p).toFinset : Set (Point d)) by
        exact htest.2.2 ▸ (convex_convexHull ℚ _).sum_mem
          (fun i _ => (htest.1 i).le) htest.2.1 this
      intro i _
      exact subset_convexHull ℚ _ (List.mem_toFinset.mpr (List.mem_ofFn.mpr ⟨i, rfl⟩))

end KVReads.Halfspace.Geometry
