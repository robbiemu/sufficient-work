module

public import KVReads.Halfspace.Geometry.Cost

/-!
# Arithmetic loops inside the event tariff

Count a dense dot of length n as n multiplies and n additions. A matrix
entry in the rectangular solver can itself evaluate a length-n dot.
We charge it again on *every* use in every determinant, including the
updated column. The formula also allows the denominator determinant
to be recomputed per result coordinate. The final verification reads
the already materialized coefficient vector.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset Matrix

/-- Per permutation: r matrix entries and product factors, one sign
multiplication, and one addition to the sum. -/
def detOps (n r : ℕ) :=
  (r * (2*n + 1) + 2) * Fintype.card (Equiv.Perm (Fin r))

/-- An initial singularity test, two determinants per output coordinate
and room for inversion, scaling and cube tests. -/
def squareOps (n r : ℕ) := (2*r + 1) * detOps n r + (4*r + 1)

/-- Solve and check the signs and reconstructed coordinates. -/
def simplexOps (n r : ℕ) := squareOps n r + r + n * (2*r + 1)

/-- Two exact evaluations, their product and the sign comparison. -/
def signOps (d : ℕ) := 4 * (d+1) + 2

variable {n r d : ℕ}

private theorem square_up {a b : ℕ} (h : a ≤ b) : a ≤ (b+1)^2 :=
  (h.trans (Nat.le_succ _)).trans (Nat.le_self_pow (by decide : 2 ≠ 0) _)

theorem detOps_le (hn : n ≤ 130) (hr : r ≤ 130) : detOps n r ≤ determinantSteps := by
  rw [detOps, Fintype.card_perm, Fintype.card_fin, determinantSteps]
  refine Nat.mul_le_mul ?_ ?_
  · exact (Nat.add_le_add_right
      (Nat.mul_le_mul hr (Nat.add_le_add_right (Nat.mul_le_mul_left 2 hn) 1)) 2).trans
      (by decide)
  · exact square_up (Nat.factorial_le hr)

private theorem square_bound {a b : ℕ} (hr : r ≤ 130) (h : a ≤ b) :
    (2*r+1) * a + (4*r+1) ≤ 4 * 131 * (b + 131^3) := by
  rw [Nat.mul_add]
  exact Nat.add_le_add (Nat.mul_le_mul (by omega) h) (by omega)

theorem squareOps_le (hn : n ≤ 130) (hr : r ≤ 130) : squareOps n r ≤ squareSteps :=
  square_bound hr (detOps_le hn hr)

private theorem event_overhead (n r b : ℕ) (hn : n ≤ 130) (hr : r ≤ 130) :
    b + r + n * (2*r+1) ≤ 64 * 131^3 * (b + 131^4) := by
  have hnr := Nat.mul_le_mul hn (Nat.add_le_add_right (Nat.mul_le_mul_left 2 hr) 1)
  omega

theorem simplexOps_le (hn : n ≤ 130) (hr : r ≤ 130) : simplexOps n r ≤ eventSteps :=
  (Nat.add_le_add_right (Nat.add_le_add_right (squareOps_le hn hr) r) _).trans
    (event_overhead n r squareSteps hn hr)

theorem signOps_le (hd : d ≤ 128) : signOps d ≤ eventSteps := by
  have h (b : ℕ) : 4 * (d+1) + 2 ≤ 64 * 131^3 * (b + 131^4) := by omega
  exact h squareSteps

/-- The arithmetic interpretation counted by `detOps` and `squareOps`.
Even on singular inputs this is an equality of executable rational operations. -/
theorem solve_formula (A : Matrix (Fin r) (Fin r) ℚ) (b : Fin r → ℚ) (j : Fin r) :
    solve A b j =
      (∑ σ : Equiv.Perm (Fin r), ((Equiv.Perm.sign σ : ℤ) : ℚ) *
        ∏ i, A (σ i) i)⁻¹ *
      (∑ σ : Equiv.Perm (Fin r), ((Equiv.Perm.sign σ : ℤ) : ℚ) *
        ∏ i, (if i = j then b (σ i) else A (σ i) i)) := by
  simp only [solve, Pi.smul_apply, smul_eq_mul, cramer_apply, Matrix.det_apply',
    updateCol_apply]

def testedOps (cs : List (Candidate d)) :=
  (cs.map fun t => simplexOps (d+2) t.1).sum

theorem testedOps_le {V : List (Point d)} {cs : List (Candidate d)} (hd : d ≤ 128)
    (hcs : cs ⊆ candidates V) : testedOps cs ≤ cs.length * eventSteps := by
  have hc : ∀ n ∈ (cs.map fun t => simplexOps (d+2) t.1), n ≤ eventSteps := by
    intro n hn
    obtain ⟨⟨r, p⟩, hp, rfl⟩ := List.mem_map.mp hn
    exact simplexOps_le (by omega) ((mem_candidates.mp (hcs hp)).1.trans (by omega))
  simpa only [testedOps, List.length_map, smul_eq_mul] using List.sum_le_length_nsmul _ _ hc

/-- All cell tests and the exact prefix of simplex solves are covered. -/
theorem query_ops_le {h : Header d} {Q : Key d} {T : ℤ}
    {before : List (Candidate d)} {hit : Candidate d} {after : List (Candidate d)}
    (hd : d ≤ 128)
    (hc : candidates (cell h (query Q T)) = before ++ hit :: after) :
    h.sample.length * h.vertices.length * signOps d + testedOps (before ++ [hit]) ≤
      nodeEvents h.sample.length h.vertices.length (querySystems h Q T) * eventSteps := by
  have hsub : before ++ [hit] ⊆ candidates (cell h (query Q T)) := by
    rw [hc]
    intro u hu
    simp at hu ⊢
    exact hu.imp_right Or.inl
  have hsize : (before ++ [hit]).length ≤ querySystems h Q T := by
    simp only [querySystems, hc, List.length_append, List.length_cons, List.length_nil]
    omega
  rw [nodeEvents, Nat.add_mul, Nat.add_mul]
  exact Nat.add_le_add ((Nat.mul_le_mul_left _ (signOps_le hd)).trans (Nat.le_add_left _ _))
    ((testedOps_le hd hsub).trans (Nat.mul_le_mul_right _ hsize))

/-- Direct comparisons in both disjointness tests fit the label event
count. The chosen support never exceeds the published vertex list. -/
theorem label_comparisons_le {h : Header d} {Q : Key d} {T : ℤ} {S : Finset (Point d)}
    (hs : Supports h (query Q T) S) (l : Label d) :
    S.card * (l.pos.card + l.neg.card) ≤
      labelEvents h.vertices.length (l.pos.card + l.neg.card) := by
  have hsize : S.card ≤ h.vertices.length :=
    (card_le_card (show S ⊆ h.vertices.toFinset from
      fun _ hu => List.mem_toFinset.mpr (hs.vertex hu))).trans (List.toFinset_card_le _)
  rw [labelEvents, sq]
  exact Nat.mul_le_mul (by omega) (Nat.le_add_left _ _)

end KVReads.Halfspace.Geometry
