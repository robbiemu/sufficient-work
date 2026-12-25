module

public import CyclicCover.Projection

/-! The stepped layout, with k consecutive available indices on each fiber. -/

@[expose] public section

namespace CyclicCover

def step (d m q : Nat) : Layout := fun i =>
  (phase d m (i * q), phase d m i)

/-- The first index of a window ending at floor(sample/d) modulo m.
Adding k full turns keeps every intermediate index nonnegative. -/
def first (d m k y : Nat) : Nat := sample m y / d + k * (m - 1) + 1

/-- On the horizontal axis, take as many full q*d steps as fit in the gap. -/
def skip (d m q j x : Nat) : Nat :=
  offset (d * m) (j * q * d) (sample m x) / (q * d)

def stepPick (d m k q : Nat) : Selector := fun x y =>
  let j := first d m k y
  (j + skip d m q j x) % m

theorem vertical {d m b k s : Nat} (hd : 0 < d) (hm : 0 < m)
    (hb : k * d ≤ b * m) (hs : s < k) (y : Nat) :
    Inside d b (phase d m (first d m k y + s)) y := by
  let t := k - (s + 1)
  have lift : first d m k y + s + t = sample m y / d + k * m := by
    have h : k * (m - 1) + k = k * m := by
      rw [← Nat.mul_succ, Nat.succ_eq_add_one, Nat.sub_add_cancel hm]
    unfold first t
    omega
  have hr : t * d + sample m y % d < b * m := by
    calc
      _ < (t + 1) * d := by
        rw [Nat.succ_mul]
        exact Nat.add_lt_add_left (Nat.mod_lt _ hd) _
      _ ≤ k * d := Nat.mul_le_mul_right d (by unfold t; omega)
      _ ≤ b * m := hb
  apply project_hit hd hm hr
  have eq : (first d m k y + s) * d + (t * d + sample m y % d) =
      sample m y + k * (d * m) := by
    rw [← Nat.add_assoc, ← Nat.add_mul, lift, Nat.add_mul,
      Nat.mul_assoc k m d, Nat.mul_comm m d]
    have := Nat.div_add_mod' (sample m y) d
    omega
  rw [eq, Nat.add_mul_mod_self_right]

theorem skip_lt {d m k q : Nat} (hd : 0 < d) (hm : 0 < m)
    (slots : m ≤ k * q) (j x : Nat) : skip d m q j x < k := by
  apply Nat.div_lt_of_lt_mul
  rw [Nat.mul_comm (q * d) k, ← Nat.mul_assoc]
  apply Nat.lt_of_lt_of_le (Nat.mod_lt _ (Nat.mul_pos hd hm))
  rw [Nat.mul_comm d m]
  exact Nat.mul_le_mul_right d slots

theorem horizontal {d m a q : Nat} (hd : 0 < d) (hm : 0 < m) (hq : 0 < q)
    (ha : q * d ≤ a * m) (j x : Nat) :
    Inside d a (phase d m ((j + skip d m q j x) * q)) x := by
  let gap := offset (d * m) (j * q * d) (sample m x)
  apply project_hit hd hm (Nat.lt_of_lt_of_le (Nat.mod_lt gap (Nat.mul_pos hq hd)) ha)
  rw [Nat.add_mul, Nat.add_mul, Nat.mul_assoc (skip d m q j x) q d, Nat.add_assoc]
  change (j * q * d + (gap / (q * d) * (q * d) + gap % (q * d))) % (d * m) = _
  rw [Nat.div_add_mod']
  exact add_offset (Nat.mul_pos hd hm) _ _

theorem step_selects {d m a b k q : Nat} (hd : 0 < d) (hm : 0 < m) (hq : 0 < q)
    (ha : q * d ≤ a * m) (hb : k * d ≤ b * m) (slots : m ≤ k * q) :
    Selects d m a b (step d m q) (stepPick d m k q) := by
  intro x _ y _
  let j := first d m k y
  let s := skip d m q j x
  refine ⟨Nat.mod_lt _ hm, ?_⟩
  change Inside d a (phase d m ((j + s) % m * q)) x ∧
    Inside d b (phase d m ((j + s) % m)) y
  rw [← phase_mod d m ((j + s) % m * q), Nat.mod_mul_mod, phase_mod, phase_mod]
  exact ⟨horizontal hd hm hq ha j x, vertical hd hm hb (skip_lt hd hm slots j x) y⟩

end CyclicCover
