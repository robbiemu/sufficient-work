module

public import CyclicCover.Projection

/-! The regular k by q grid, with unused indices allowed. -/

@[expose] public section

namespace CyclicCover

def tick (d n x : Nat) : Nat := sample n x / d

theorem tick_lt {d n x : Nat} (hn : 0 < n) (hx : x < d) : tick d n x < n := by
  apply Nat.div_lt_of_lt_mul
  calc
    sample n x < n * (x + 1) := by unfold sample; rw [Nat.mul_succ]; omega
    _ ≤ n * d := Nat.mul_le_mul_left n hx
    _ = d * n := Nat.mul_comm _ _

theorem tick_hit {d n w : Nat} (hd : 0 < d) (hn : 0 < n)
    (hw : d ≤ w * n) (x : Nat) : Inside d w (phase d n (tick d n x)) x := by
  apply project_hit hd hn (Nat.lt_of_lt_of_le (Nat.mod_lt (sample n x) hd) hw)
  rw [tick, Nat.div_add_mod']

def grid (d k q : Nat) : Layout := fun i =>
  (phase d k (i / q), phase d q (i % q))

def gridPick (d k q : Nat) : Selector := fun x y =>
  q * tick d k x + tick d q y

theorem grid_selects {d m a b k q : Nat} (hd : 0 < d)
    (ha : d ≤ a * k) (hb : d ≤ b * q) (slots : k * q ≤ m) :
    Selects d m a b (grid d k q) (gridPick d k q) := by
  have hk := Nat.pos_of_mul_pos_left (Nat.lt_of_lt_of_le hd ha)
  have hq := Nat.pos_of_mul_pos_left (Nat.lt_of_lt_of_le hd hb)
  intro x hx y hy
  have hi := tick_lt hk hx
  have hj := tick_lt hq hy
  constructor
  · calc
      gridPick d k q x y < q * (tick d k x + 1) := by
        rw [gridPick, Nat.mul_succ]
        exact Nat.add_lt_add_left hj _
      _ ≤ q * k := Nat.mul_le_mul_left q hi
      _ = k * q := Nat.mul_comm _ _
      _ ≤ m := slots
  · unfold Hits grid gridPick
    simp only [Nat.mul_add_div hq, Nat.div_eq_of_lt hj, Nat.add_zero,
      Nat.mul_add_mod, Nat.mod_eq_of_lt hj]
    exact ⟨tick_hit hd hk ha x, tick_hit hd hq hb y⟩

end CyclicCover
