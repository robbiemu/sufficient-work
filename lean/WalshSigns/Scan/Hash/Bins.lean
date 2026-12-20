module

public import WalshSigns.Scan.Rough.Maps
public import WalshSigns.Research.Direction

/-!
# Computing the bin for a column

Read the leaf bits from the outside of the tree inwards, then use
Horner's rule on the way back. The first projection of a sibling pair
is its low bit, with true denoting the first child. A bounded series
of comparisons and subtractions implements each small remainder.
-/

@[expose] public section

namespace WalshSigns.Scan.Hash

open CappedEnergy (Slots)

def bit (b : Bool) : ℕ := if b then 0 else 1

def reduce (q : ℕ) : ℕ → ℕ → ℕ
  | 0, x => x
  | k+1, x => if q ≤ x then reduce q k (x-q) else x

theorem reduce_eq {q x : ℕ} (k : ℕ) (h : x < q * (k+1)) :
    reduce q k x = x % q := by
  induction k generalizing x with
  | zero =>
    rw [reduce, Nat.mod_eq_of_lt (by simpa using h : x < q)]
  | succ k ih =>
    rw [reduce]
    split
    next he =>
      rw [Nat.mul_succ] at h
      exact (ih (by omega)).trans (Nat.mod_eq_sub_mod he).symm
    next he => exact (Nat.mod_eq_of_lt (by omega)).symm

variable {q : ℕ} [NeZero q]

theorem step_lt (t r : Fin q) (b : Bool) :
    t.val * r.val + bit b < q * (q+1) := by
  have h := Nat.mul_lt_mul_of_le_of_lt t.isLt.le r.isLt (NeZero.pos q)
  have hb : bit b ≤ 1 := by cases b <;> decide
  rw [Nat.mul_succ]
  have := NeZero.pos q
  omega

def step (t r : Fin q) (b : Bool) : Fin q :=
  ⟨reduce q q (t.val*r.val + bit b), by
    rw [reduce_eq _ (step_lt t r b)]
    exact Nat.mod_lt _ (NeZero.pos q)⟩

def maps : (n : ℕ) → Rough.Maps q (Slots n)
  | 0 => fun _ _ => 0
  | n+1 => fun t j => step t (maps n t j.2) j.1

/-- Bounded work per evaluation, including the bit walk, branch and write.
A level with q trials and 2^n columns uses this budget q·2^n times. -/
def cost (q : ℕ) : ℕ → ℕ
  | 0 => 8
  | n+1 => cost q n + 16*(q+1)

theorem cost_eq (q n : ℕ) : cost q n = 8 + n * (16*(q+1)) := by
  induction n with
  | zero => simp [cost]
  | succ n ih => rw [cost, ih, Nat.succ_mul n, add_assoc]

end WalshSigns.Scan.Hash
