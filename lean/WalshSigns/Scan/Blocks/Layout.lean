module

public import WalshSigns.Scan.Blocks.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset

/-! A layout describes the current level using one multiplier and one remaining
slot index per input. Only the specification forms the corresponding matrix. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks

open CappedEnergy (Cap Slots total energy)

structure Layout (n i : ℕ) where
  le : i ≤ n
  dest : Slots n → Slots i
  sign : Slots n → ℤ
  signed : ∀ j, (sign j).natAbs = 1

variable {X : Type} {n i : ℕ}

def leaves (n : ℕ) : Layout n n :=
  ⟨le_rfl, id, fun _ => 1, fun _ => rfl⟩

namespace Layout

variable (b : Layout n i)

def full (op : Op) : Request n :=
  ⟨i, b.le, b.dest, b.sign, fun j => (b.signed j).le, op⟩

def mask (I : Finset (Slots i)) (op : Op) : Request n where
  depth := i
  le := b.le
  dest := b.dest
  sign j := if b.dest j ∈ I then b.sign j else 0
  valid j := by split <;> simp [b.signed]
  op := op

def signs (j : Slots n) : ℝ := b.sign j

def pull (s : Slots i → ℝ) (j : Slots n) : ℝ := b.signs j * s (b.dest j)

def rows (a : X → Slots n → ℝ) (x : X) (k : Slots i) : ℝ :=
  (b.full .identity).sum (a x) k

theorem rows_apply (a : X → Slots n → ℝ) (x : X) (k : Slots i) :
    b.rows a x k = ∑ j, if b.dest j = k then b.signs j * a x j else 0 := rfl

theorem direct_full (p : Cap) (a : X → Slots n → ℝ) (op : Op) (x : X) :
    direct p a (b.full op) x = ∑ k, op.eval p (b.rows a x k) := rfl

theorem masked_sum (I : Finset (Slots i)) (op : Op) (a : X → Slots n → ℝ)
    (x : X) (k : Slots i) :
    (b.mask I op).sum (a x) k = if k ∈ I then b.rows a x k else 0 := by
  by_cases hk : k ∈ I
  · rw [ite_eq_left hk, rows_apply]
    apply Finset.sum_congr rfl
    intro j _
    by_cases hj : b.dest j = k <;> simp [mask, signs, hj, hk]
  · rw [ite_eq_right hk]
    apply Finset.sum_eq_zero
    intro j _
    by_cases hj : b.dest j = k <;> simp [mask, hj, hk]

/-- All three operations vanish on omitted blocks. -/
theorem direct_mask (p : Cap) (a : X → Slots n → ℝ) (I : Finset (Slots i))
    (op : Op) (x : X) :
    direct p a (b.mask I op) x = ∑ k ∈ I, op.eval p (b.rows a x k) := by
  change (∑ k : Slots i, op.eval p ((b.mask I op).sum (a x) k)) = _
  calc
    _ = ∑ k, if k ∈ I then op.eval p (b.rows a x k) else 0 := by
      apply Finset.sum_congr rfl
      intro k _
      rw [masked_sum]
      split <;> simp
    _ = _ := by rw [← Finset.sum_filter, Finset.filter_mem_eq_inter, Finset.univ_inter]

theorem direct_square (p : Cap) (a : X → Slots n → ℝ) (x : X) :
    direct p a (b.full .square) x = energy (b.rows a x) := rfl

theorem direct_root (b : Layout n 0) (p : Cap) (a : X → Slots n → ℝ) (x : X) :
    direct p a (b.full .identity) x = total (a x) b.signs := by
  let u : Slots 0 := ()
  have oneUnit (f : Unit → ℝ) : ∑ k, f k = f () := by simp
  have one (f : Slots 0 → ℝ) : ∑ k, f k = f u := oneUnit f
  have hd (j : Slots n) : b.dest j = u := Subsingleton.elim (α := Unit) _ _
  rw [direct_full, one]
  change b.rows a x u = _
  simp only [rows_apply, hd, ite_true, total, mul_comm]

end Layout

theorem leaves_rows (a : X → Slots n → ℝ) : (leaves n).rows a = a := by
  funext x k
  simp [Layout.rows_apply, leaves, Layout.signs]

theorem leaves_pull (s : Slots n → ℝ) : (leaves n).pull s = s := by
  funext j
  simp [Layout.pull, leaves, Layout.signs]

end WalshSigns.Scan.Blocks
