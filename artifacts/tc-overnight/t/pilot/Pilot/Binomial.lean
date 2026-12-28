module

@[expose] public section

namespace Pilot

/-- Exact division along a diagonal makes the registered counts small enough to reduce. -/
def choose : Nat → Nat → Nat
  | _, 0 => 1
  | 0, _+1 => 0
  | n+1, s+1 => (n+1) * choose n s / (s+1)

@[simp] theorem choose_zero (n : Nat) : choose n 0 = 1 := by
  cases n <;> rfl

@[simp] theorem zero_choose_succ (s : Nat) : choose 0 (s+1) = 0 := by
  rfl

/-- Prove Pascal's rule and exact divisibility together. -/
private theorem step (n s : Nat) :
    choose (n+1) (s+1) = choose n (s+1) + choose n s ∧
    choose (n+1) (s+1) * (s+1) = (n+1) * choose n s := by
  induction n generalizing s with
  | zero => cases s <;> simp [choose]
  | succ n ih =>
    have e : (choose (n+1) (s+1) + choose (n+1) s) * (s+1) =
        (n+1+1) * choose (n+1) s := by
      rw [Nat.add_mul, (ih s).2, Nat.mul_succ, Nat.succ_mul (n+1)]
      cases s with
      | zero => simp
      | succ s =>
        rw [(ih s).2, ← Nat.add_assoc, ← Nat.mul_add, ← (ih s).1]
    have eq : choose (n+1+1) (s+1) = choose (n+1) (s+1) + choose (n+1) s :=
      (Nat.eq_div_of_mul_eq_left (Nat.succ_ne_zero s) e).symm
    exact ⟨eq, eq.symm ▸ e⟩

theorem pascal (n s : Nat) :
    choose (n+1) (s+1) = choose n (s+1) + choose n s :=
  (step n s).1

theorem selected_count (n s : Nat) :
    (s+1) * choose (n+1) (s+1) = (n+1) * choose n s := by
  rw [Nat.mul_comm, (step n s).2]

theorem choose_pos {s n : Nat} (hs : s ≤ n) : 0 < choose n s := by
  induction n generalizing s with
  | zero => simp [Nat.eq_zero_of_le_zero hs]
  | succ n ih =>
    cases s with
    | zero => simp
    | succ s =>
      rw [pascal]
      exact Nat.add_pos_right _ (ih (Nat.le_of_succ_le_succ hs))

end Pilot
