module

public import WalshSigns.Scan.Certificate.Grid
public import WalshSigns.Scan.Padding.Transport
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # One linear block request for all rounded transforms

There is one block at depth zero. The entries of the first integer table
are zero. The second table repeats each rounded row in both orientations.
Padding adds no contribution to the sum.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Certificate

open CappedEnergy (Cap IsSign energy total)
open Outer (Bank Cells Label Row Table)
open Padding (height pad unpad)

variable {m d : ℕ} {A : Table d} {u : Bank m d} {s : Fin d → ℝ}

def U (m d : ℕ) : Cells m d := fun _ _ => 0

def cell (u : Bank m d) (l : Label m) (j : Fin d) : Outer.Search.Result ℤ :=
  Outer.Search.quantize (R m d) 1 (u l.1 j)

def V (u : Bank m d) : Cells m d := fun l j => (cell u l j).value

def layout (s : Fin d → ℝ) : Blocks.Layout (height d) 0 where
  le := Nat.zero_le _
  dest _ := ()
  sign j := readSign (pad s j)
  signed j := by unfold readSign; split <;> decide

def request (s : Fin d → ℝ) : Blocks.Request (height d) := (layout s).full .identity

/-- Specification of the returned array. The checker needs only this one
answer, and never inspects individual entries of the supplied table. -/
def answer (p : Cap) (A : Table d) (u : Bank m d) (s : Fin d → ℝ) : Row m d → ℝ :=
  Blocks.direct p (fun r => pad (Outer.affine A (U m d) (V u) (R m d) r)) (request s)

theorem abs_entry (hu : ∀ i, energy (u i) ≤ 1) (i : Fin m) (j : Fin d) :
    |u i j| ≤ 1 := by
  have h : u i j ^ 2 ≤ 1 :=
    (Finset.single_le_sum (f := fun k => u i k ^ 2)
      (fun _ _ => sq_nonneg _) (Finset.mem_univ j)).trans (hu i)
  nlinarith only [h, sq_abs (u i j)]

theorem cell_spec (hu : ∀ i, energy (u i) ≤ 1) (l : Label m) (j : Fin d) :
    (cell u l j).value = Outer.numerator (R m d) (u l.1 j) ∧
      (cell u l j).work ≤ Outer.searchCost (R m d) := by
  have h : |u l.1 j| ≤ ((1 : ℕ) : ℝ) := by simpa using abs_entry hu l.1 j
  simpa only [cell, Nat.mul_one] using Outer.Search.quantize_spec (Q := R m d) h

theorem channels (hu : ∀ i, energy (u i) ≤ 1) (l : Label m) (j : Fin d) :
    |U m d l j| ≤ (R m d : ℤ) ∧ |V u l j| ≤ (R m d : ℤ) := by
  constructor
  · simp [U]
  · rw [V, (cell_spec hu l j).1]
    have h : |u l.1 j| ≤ ((1 : ℕ) : ℝ) := by simpa using abs_entry hu l.1 j
    simpa only [Nat.mul_one] using Outer.numerator_le (Q := R m d) h

theorem unpad_signs (hs : ∀ j, IsSign (s j)) : unpad d (layout s).signs = s := by
  funext j
  simp only [unpad, Blocks.Layout.signs, layout, Padding.pad_index]
  simpa only [div_one] using readSign_spec (hs j) (c := 1) zero_lt_one

theorem answer_eq (p : Cap) (hu : ∀ i, energy (u i) ≤ 1) (hs : ∀ j, IsSign (s j))
    (r : Row m d) :
    answer p A u s r = total (fun j => Outer.rounded (R m d) (u r.1.1 j))
      (fun j => A r.2 j * s j) := by
  rw [answer, request, Blocks.Layout.direct_root, Padding.total_pad, unpad_signs hs]
  unfold total
  refine Finset.sum_congr rfl fun j _ => ?_
  simp only [Outer.affine, U, V, (cell_spec hu r.1 j).1, Int.cast_zero, zero_add, Outer.rounded]
  ring

theorem answer_error (hm : 0 < m) (hd : 0 < d) (p : Cap)
    (hA : ∀ i j, IsSign (A i j)) (hu : ∀ i, energy (u i) ≤ 1) (hs : ∀ j, IsSign (s j))
    (r : Row m d) :
    |(∑ j, A r.2 j * u r.1.1 j * s j) - answer p A u s r| ≤ error m d := by
  rw [answer_eq p hu hs, show (∑ j, A r.2 j * u r.1.1 j * s j) =
      total (u r.1.1) (fun j => A r.2 j * s j) by
    exact Finset.sum_congr rfl fun j _ => by ring]
  exact (Outer.total_error (R_pos hm hd) _ _ (fun j => (hA r.2 j).mul (hs j))).trans_eq
    (mul_one_div _ _)

end WalshSigns.Scan.Certificate
