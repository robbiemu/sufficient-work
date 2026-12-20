module

public import WalshSigns.Scan.Accounting.Direction
import Mathlib.Tactic.Ring

/-! # Charging the full selection

The bound is uniform in the entries of the vector bank and in the
matrix. The logarithmic overhead is the same for the two access methods.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Accounting

open Parameters (L)
open CappedEnergy (IsSign)

def steps (l : ℕ) := 2^199 * l^39

def walk (l : ℕ) :=
  steps l * (300 + 4 * (32 * (256 * l + 1))) + steps l * perCall l

def verification (l : ℕ) := 4096*(l+1)^2 + query l 1

def overhead (l : ℕ) := initial l + walk l + verification l

variable {m d B area : ℕ} {r : Access m d} {A : Outer.Table d}
  (hm : 0 < m) (hd : 0 < d) (hr : Access.Valid hm hd r A B)

include hr

theorem total (ha : area ≤ 512*B) : r.work area ≤ B * overhead (L m d) := by
  rw [overhead, mul_add B, mul_add B, verification, mul_add B (4096 * _),
    walk, mul_add B (steps _ * _), ← mul_assoc B (steps _), mul_comm B (steps _),
    mul_left_comm B (steps _)]
  refine Nat.add_le_add (Nat.add_le_add (setup hm hd hr) ?_) ?_
  · exact Nat.add_le_add (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left _ hr.bank))
      (Nat.mul_le_mul (Parameters.T_le hm hd) (direction_le hm hd hr.bank ha))
  · exact Nat.add_le_add (Nat.mul_le_mul_right _ hr.bank) (query_le ha 1)

theorem selection (hA : ∀ k j, IsSign (A k j)) (x : Outer.Bank m d) :
    let ans := select hm hd r x
    Verified A x ans.out ∧
      ans.Within (B * overhead (L m d)) (Direction.peak m d r.rows) := by
  obtain ⟨area, ha, he⟩ := hr.evaluate
  obtain ⟨result, budget⟩ := Access.run hm hd hA he x
  exact ⟨result, budget.mono (total hm hd hr ha) le_rfl⟩

end WalshSigns.Scan.Accounting
