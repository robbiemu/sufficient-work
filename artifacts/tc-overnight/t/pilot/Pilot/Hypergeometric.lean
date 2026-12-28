module

public import Pilot.Samples

@[expose] public section

namespace Pilot

/-- Size-`s` subsets of `n` items that hit exactly `x` of the `h` marks.
The guard excludes a negative unmarked quota. -/
def mass (n h s x : Nat) : Nat :=
  if x ≤ s then choose h x * choose (n-h) (s-x) else 0

private theorem mark_step (n h s x : Nat) :
    mass (n+1) (h+1) (s+1) (x+1) = mass n h (s+1) (x+1) + mass n h s x := by
  by_cases hx : x ≤ s <;> simp [mass, hx, pascal, Nat.add_mul]

private theorem plain_step {n h : Nat} (hh : h ≤ n) (s x : Nat) :
    mass (n+1) h (s+1) x = mass n h (s+1) x + mass n h s x := by
  by_cases hx : x ≤ s
  · simp only [mass, ite_eq_left hx, ite_eq_left (show x ≤ s+1 from Nat.le.step hx), Nat.succ_sub hh,
      Nat.succ_sub hx, pascal, Nat.mul_add]
  · by_cases he : x = s+1
    · subst x
      simp [mass, hx]
    · have gt : ¬ x ≤ s+1 := by omega
      simp [mass, hx, gt]

/-- The hypergeometric histogram follows by splitting on the first item. -/
theorem marked_law (is : List Nat) (p : Nat → Bool) (s x : Nat) :
    (samples is s).countP (fun u => decide (u.countP p = x)) =
      mass is.length (is.countP p) s x := by
  induction is generalizing s x with
  | nil => cases s <;> cases x <;> simp [samples, mass]
  | cons i is ih =>
    cases s with
    | zero => cases x <;> simp [mass]
    | succ s =>
      rw [samples, List.countP_append, List.countP_map, List.length_cons, List.countP_cons,
        ih]
      cases hp : p i with
      | false =>
        simp only [Function.comp_def, List.countP_cons, hp, Bool.false_eq_true, ite_false,
          Nat.add_zero, ih, plain_step (List.countP_le_length (p := p) (l := is))]
      | true =>
        cases x with
        | zero => simp [Function.comp_def, hp, mass]
        | succ x =>
          simp only [Function.comp_def, List.countP_cons, hp, ite_true, Nat.succ.injEq,
            ih, mark_step]

end Pilot
