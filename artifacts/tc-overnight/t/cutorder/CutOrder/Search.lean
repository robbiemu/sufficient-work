module

public import CutOrder.Decode
public import CutOrder.Window

@[expose] public section

namespace CutOrder

variable {n : Nat} {c : Cache n} {q : Fin n → Bool}

/-- The exact ceiling-log specification includes the empty bank. -/
theorem budget_iff (n d : Nat) : budget n ≤ d ↔ n + 1 ≤ 2 ^ d := by
  by_cases zero : n = 0
  · subst n
    exact iff_of_true (Nat.zero_le d) (Nat.pow_pos (by decide))
  · simp only [budget, ite_eq_right zero]
    exact Nat.log2_lt zero

theorem budget_64 : budget 64 = 7 := by decide

/-- A suspended branch uses the single reply from its parent. No oracle,
    parameter or coefficient is supplied to the planner. -/
def search (c : Cache n) : Nat → Window n → Tree n
  | 0, w => .done (c.decode w.lo)
  | d + 1, w =>
    if h : w.lo < w.hi then
      let i := c.idAt (w.mid h)
      .ask i fun bit => search c d (w.keep h (orient c.negative[i.val] bit))
    else .done (c.decode w.lo)

def plan (c : Cache n) : Tree n := search c (budget n) (Window.full n)

theorem search_step (c : Cache n) (d : Nat) (w : Window n) (h : w.lo < w.hi)
    (q : Fin n → Bool) :
    (search c (d + 1) w).run q =
      let i := c.idAt (w.mid h)
      let rest := (search c d (w.keep h (c.test q (w.mid h)))).run q
      ⟨rest.answer, (i, q i) :: rest.probes⟩ := by
  rw [search, dite_eq_left h]
  rfl

theorem search_answer (mono : c.Monotone q) (d : Nat) (w : Window n)
    (known : w.Known c q) (size : w.hi - w.lo < 2 ^ d) :
    let a := ((search c d w).run q).answer
    c.Prefix q a.cut ∧ a = c.decode a.cut := by
  induction d generalizing w with
  | zero =>
    simp only [Nat.pow_zero] at size
    rw [search]
    exact ⟨Window.finish known (by omega), rfl⟩
  | succ d ih =>
    by_cases h : w.lo < w.hi
    · rw [search_step c d w h]
      exact ih _ (Window.advance known mono h) (w.halves h _ size)
    · rw [search, dite_eq_right h]
      exact ⟨Window.finish known h, rfl⟩

/-- This online guarantee needs only an ordered Boolean prefix and a permutation. -/
theorem plan_correct (perm : c.Permutation) (mono : c.Monotone q) :
    let a := ((plan c).run q).answer
    c.Prefix q a.cut ∧ ∀ i : Fin n, a.bits[i.val] = q i := by
  have size := (budget_iff n (budget n)).mp (Nat.le_refl _)
  obtain ⟨cut, eq⟩ := search_answer mono (budget n) (Window.full n) (Window.start c q)
    (by simp [Window.full]; omega)
  refine ⟨cut, ?_⟩
  intro i
  unfold plan
  rw [eq]
  exact Cache.decode_correct perm cut i

end CutOrder
