module

public import CutOrder.Search

@[expose] public section

namespace CutOrder

variable {n : Nat} {c : Cache n}

/-- The recorded reply is the actual oracle value at that ID. -/
theorem Tree.recorded (tree : Tree n) (q : Fin n → Bool) (i : Fin n) (bit : Bool)
    (mem : (i, bit) ∈ (tree.run q).probes) : q i = bit := by
  induction tree with
  | done => simp [run] at mem
  | ask j next ih =>
    simp only [run, List.mem_cons, Prod.mk.injEq] at mem
    rcases mem with ⟨rfl, rfl⟩ | tail
    · rfl
    · exact ih (q j) tail

/-- Altering any replies outside the recorded path preserves the whole run. -/
theorem Tree.run_eq_of_agree (tree : Tree n) (q q' : Fin n → Bool)
    (agree : ∀ i bit, (i, bit) ∈ (tree.run q).probes → q' i = bit) :
    tree.run q' = tree.run q := by
  induction tree with
  | done => rfl
  | ask i next ih =>
    have head := agree i (q i) (by simp [run])
    have tail := ih (q i) (fun j bit mem => agree j bit (by simp [run, mem]))
    simp only [run, head, tail]

/-- Remaining probes come from unclassified positions only. -/
structure Trace (c : Cache n) (w : Window n) (d : Nat) (probes : List (Fin n × Bool)) : Prop where
  count : probes.length ≤ d
  distinct : (probes.map Prod.fst).Nodup
  inside : ∀ i ∈ probes.map Prod.fst, ∃ j : Fin n, c.idAt j = i ∧ w.lo ≤ j.val ∧ j.val < w.hi

theorem Trace.empty (c : Cache n) (w : Window n) (d : Nat) : Trace c w d [] :=
  ⟨Nat.zero_le _, by simp, by simp⟩

theorem Trace.step (perm : c.Permutation) {w : Window n} (h : w.lo < w.hi)
    (bit reply : Bool) {d : Nat} {probes : List (Fin n × Bool)}
    (tail : Trace c (w.keep h bit) d probes) :
    Trace c w (d + 1) ((c.idAt (w.mid h), reply) :: probes) := by
  refine ⟨Nat.succ_le_succ tail.count, ?_, ?_⟩
  · apply List.nodup_cons.mpr
    refine ⟨?_, tail.distinct⟩
    intro mem
    obtain ⟨j, eq, left, right⟩ := tail.inside _ mem
    exact (w.shrinks h bit j left right).2.2 (Cache.idAt_injective perm eq)
  · intro i mem
    rcases List.mem_cons.mp mem with eq | later
    · exact ⟨w.mid h, eq.symm, w.mid_mem h⟩
    · obtain ⟨j, eq, left, right⟩ := tail.inside _ later
      obtain ⟨lo, hi, _⟩ := w.shrinks h bit j left right
      exact ⟨j, eq, lo, hi⟩

theorem search_trace (perm : c.Permutation) (q : Fin n → Bool) (d : Nat) (w : Window n) :
    Trace c w d ((search c d w).run q).probes := by
  induction d generalizing w with
  | zero =>
    rw [search]
    exact Trace.empty _ _ _
  | succ d ih =>
    by_cases h : w.lo < w.hi
    · rw [search_step c d w h]
      exact Trace.step perm h (c.test q (w.mid h)) _ (ih _)
    · rw [search, dite_eq_right h]
      exact Trace.empty _ _ _

theorem plan_cost (perm : c.Permutation) (q : Fin n → Bool) :
    let run := (plan c).run q
    run.probes.length ≤ budget n ∧ (run.probes.map Prod.fst).Nodup := by
  have trace := search_trace perm q (budget n) (Window.full n)
  exact ⟨trace.count, trace.distinct⟩

end CutOrder
