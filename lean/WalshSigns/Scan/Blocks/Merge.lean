module

public import WalshSigns.Scan.Blocks.Layout
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.NormNum

/-! Merging a sibling pair drops the first bit of its slot index. Every original
column in the right child acquires one more factor in its integer sign. -/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Blocks.Layout

open CappedEnergy (Slots IsSign combine liftSigns)

variable {X : Type} {n i : ℕ}

/-- Total even for arbitrary query answers. For certified runs, t is a sign vector. -/
def multiplier (t : Slots i → ℝ) (k : Slots (i + 1)) : ℤ :=
  if k.1 then 1 else if t k.2 = 1 then 1 else -1

theorem multiplier_abs (t : Slots i → ℝ) (k : Slots (i + 1)) :
    (multiplier t k).natAbs = 1 := by
  unfold multiplier
  split
  · rfl
  · split <;> rfl

theorem multiplier_cast {t : Slots i → ℝ} (ht : ∀ k, IsSign (t k)) (k : Slots (i + 1)) :
    (multiplier t k : ℝ) = if k.1 then 1 else t k.2 := by
  rcases ht k.2 with h | h <;> norm_num [multiplier, h]

variable (b : Layout n (i + 1))

def join (t : Slots i → ℝ) : Layout n i where
  le := Nat.le_of_succ_le b.le
  dest j := (b.dest j).2
  sign j := multiplier t (b.dest j) * b.sign j
  signed j := by rw [Int.natAbs_mul, multiplier_abs, b.signed, one_mul]

theorem join_signs {t : Slots i → ℝ} (ht : ∀ k, IsSign (t k)) (j : Slots n) :
    (b.join t).signs j =
      (if (b.dest j).1 then 1 else t (b.dest j).2) * b.signs j := by
  simp only [signs, join, Int.cast_mul, multiplier_cast ht]

private theorem merge_term (t : Slots i → ℝ) (d : Bool × Slots i) (k : Slots i) (s x : ℝ) :
    (if d.2 = k then (if d.1 then 1 else t d.2) * s * x else 0) =
      (if d = (true, k) then s * x else 0) + t k * (if d = (false, k) then s * x else 0) := by
  rcases d with ⟨bit, j⟩
  cases bit <;> by_cases hj : j = k <;> simp [hj, mul_assoc]

theorem join_rows (a : X → Slots n → ℝ) {t : Slots i → ℝ} (ht : ∀ k, IsSign (t k)) :
    (b.join t).rows a = combine (b.rows a) t := by
  funext x k
  change (b.join t).rows a x k = b.rows a x (true, k) + t k * b.rows a x (false, k)
  rw [rows_apply, rows_apply b a x (true, k), rows_apply b a x (false, k),
    Finset.mul_sum, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  rw [b.join_signs ht]
  exact merge_term t (b.dest j) k (b.signs j) (a x j)

private theorem pull_term (t s : Slots i → ℝ) (d : Bool × Slots i) (v : ℝ) :
    (if d.1 then 1 else t d.2) * v * s d.2 = v * liftSigns t s d := by
  rcases d with ⟨bit, j⟩
  cases bit <;> simp [liftSigns, mul_assoc, mul_left_comm]

theorem join_pull {t : Slots i → ℝ} (ht : ∀ k, IsSign (t k)) (s : Slots i → ℝ) :
    (b.join t).pull s = b.pull (liftSigns t s) := by
  funext j
  unfold pull
  rw [b.join_signs ht]
  exact pull_term t s (b.dest j) (b.signs j)

end WalshSigns.Scan.Blocks.Layout
