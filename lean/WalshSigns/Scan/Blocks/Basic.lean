module

public import WalshSigns.Research.CappedEnergy
import Mathlib.Data.Fintype.Prod
import Mathlib.Tactic.Ring

/-! The block interface on a padded row. Each original coordinate has one
destination, so the active blocks are disjoint. A zero multiplier omits that
coordinate. The depth restriction bounds the number of destinations. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks

open CappedEnergy (Cap Slots)

instance slotsDecidableEq : (n : ℕ) → DecidableEq (Slots n)
  | 0 => inferInstanceAs (DecidableEq Unit)
  | n + 1 =>
    letI := slotsDecidableEq n
    inferInstanceAs (DecidableEq (Bool × Slots n))

theorem slots_card (n : ℕ) : Fintype.card (Slots n) = 2 ^ n := by
  induction n with
  | zero =>
    change Fintype.card Unit = 2 ^ 0
    simp
  | succ n ih =>
    change Fintype.card (Bool × Slots n) = _
    rw [Fintype.card_prod, Fintype.card_bool, ih, pow_succ, mul_comm]

inductive Op
  | cap
  | square
  | identity

def Op.eval (op : Op) (p : Cap) (x : ℝ) : ℝ :=
  match op with
  | .cap => p.f x
  | .square => x ^ 2
  | .identity => x

@[simp] theorem Op.eval_zero (op : Op) (p : Cap) : op.eval p 0 = 0 := by
  cases op <;> simp [Op.eval, Cap.f]

structure Request (n : ℕ) where
  depth : ℕ
  le : depth ≤ n
  dest : Slots n → Slots depth
  sign : Slots n → ℤ
  valid : ∀ j, (sign j).natAbs ≤ 1
  op : Op

abbrev Query (X : Type) (n : ℕ) := Request n → X → ℝ

variable {X : Type} {n : ℕ}

def Request.sum (b : Request n) (a : Slots n → ℝ) (k : Slots b.depth) : ℝ :=
  ∑ j, if b.dest j = k then (b.sign j : ℝ) * a j else 0

def direct (p : Cap) (a : X → Slots n → ℝ) : Query X n :=
  fun b x => ∑ k, b.op.eval p (b.sum (a x) k)

end WalshSigns.Scan.Blocks
