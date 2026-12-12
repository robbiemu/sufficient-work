module

public import KVReads.Halfspace.Geometry.Routing
public import KVReads.Halfspace.Geometry.Records

/-!
# Enumerations charged to the writer and reader

The writer solves one system per ordered plane tuple, including singular
and repeated choices. The reader forms one list of candidate simplexes
and tests a prefix up to its first success. Charging the entire list
covers every search path.
-/

@[expose] public section

namespace KVReads.Halfspace.Geometry

open Finset

variable {d : ℕ}

/-- Number of systems before singularity, cube and duplicate filtering. -/
def planeSystems (s : List (Key d)) := (tuples (planes s) (d+1)).length

theorem planeSystems_eq (s : List (Key d)) :
    planeSystems s = (s.length + 2 * (d+1))^(d+1) := by simp [planeSystems, planes]

theorem planeSystems_le (s : List (Key d)) (hd : d ≤ 128) (hlen : s.length ≤ 2^27) :
    planeSystems s ≤ vertexCap := by
  rw [planeSystems_eq, vertexCap]
  exact tuple_bound _ hd hlen

def querySystems (h : Header d) (Q : Key d) (T : ℤ) :=
  (candidates (cell h (query Q T))).length

theorem querySystems_eq (h : Header d) (Q : Key d) (T : ℤ) :
    querySystems h Q T = ∑ r ∈ range (d+3), (cell h (query Q T)).length ^ r := by
  rw [querySystems, candidates, List.length_flatMap]
  simp only [List.length_map, length_tuples]
  rw [← List.sum_toFinset _ List.nodup_range, List.toFinset_range]

def candidateCap := 131 * vertexCap ^ 130

theorem querySystems_le {h : Header d} (Q : Key d) (T : ℤ)
    (hd : d ≤ 128) (hv : h.vertices.length ≤ vertexCap) :
    querySystems h Q T ≤ candidateCap := by
  have hc : (cell h (query Q T)).length ≤ vertexCap :=
    (List.length_filter_le _ _).trans hv
  rw [querySystems_eq]
  calc
    _ ≤ ∑ _ ∈ range (d+3), vertexCap ^ 130 := by
      refine sum_le_sum fun r hr => (Nat.pow_le_pow_left hc r).trans ?_
      have := mem_range.mp hr
      exact Nat.pow_le_pow_right vertexCap_pos (by omega)
    _ ≤ _ := by
      rw [sum_const, smul_eq_mul, card_range]
      exact Nat.mul_le_mul_right _ (by omega : d+3 ≤ 131)

/-- Link the executed support to the exact prefix of failed tests,
including the final successful test in the enumeration charge. -/
theorem support_trace (s : List (Key d)) (Q : Key d) (T : ℤ) :
    let z := query Q T
    let h := publish s
    ∃ (before : List (Candidate d)) (hit : Candidate d) (after : List (Candidate d)),
      candidates (cell h z) = before ++ hit :: after ∧
      (∀ u ∈ before, simplexTest z u = false) ∧ simplexTest z hit = true ∧
      support h z = (List.ofFn hit.2).toFinset ∧
      before.length + 1 ≤ querySystems h Q T := by
  intro z h
  cases he : (candidates (cell h z)).find? (simplexTest z) with
  | none =>
    obtain ⟨t, ht, hp⟩ := exists_simplex (cell_hull s (query_cube Q T))
    exact (List.find?_eq_none.mp he t ht hp).elim
  | some t =>
    obtain ⟨ht, pre, post, hlist, hpre⟩ := List.find?_eq_some_iff_append.mp he
    refine ⟨pre, t, post, hlist, by simpa using hpre, ht, ?_, ?_⟩
    · simp only [support, fromVector_ofFn, he]
    · change pre.length + 1 ≤ (candidates (cell h z)).length
      rw [hlist, List.length_append, List.length_cons]
      omega

end KVReads.Halfspace.Geometry
