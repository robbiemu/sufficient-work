module

public import WalshSigns.Scan.Packing
public import WalshSigns.Scan.Padding
public import WalshSigns.Scan.Problem
public import WalshSigns.Scan.Setup

/-! # Two integer axes for the implicit affine matrix

The bank axis holds the two rounded tables. The matrix axis holds the
common ones and the sign table. The product of a pair of rows gives the
numerator for exactly one constraint. Padding both variable channels by
zero costs a linear pass over each of the two inputs.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Evaluate

open Padding
open Outer (Label Row Cells Table)
open CappedEnergy (IsSign Slots Cap)
open Packing (Rows)

abbrev Leaves (d : ℕ) := Slots (height d)
abbrev Request (d : ℕ) := Blocks.Request (height d)

variable {m d : ℕ} {A : Table d} {U V : Cells m d} {R : ℕ}

def bank (U V : Cells m d) : Rows (Label m) (Leaves d) :=
  ⟨fun i => pad (U i), fun i => pad (V i)⟩

def matrix (M : Table d) : Rows (Fin d) (Leaves d) :=
  ⟨fun _ _ => 1, fun k => pad (fun j => readSign (M k j))⟩

def columns (s : Request d) : Packing.Blocks (Leaves d) (Slots s.depth) :=
  ⟨s.dest, s.sign⟩

def polynomial (p : Cap) : Blocks.Op → Packing.Query
  | .identity => .linear
  | .square => .square
  | .cap => .cap p

theorem polynomial_eval (p : Cap) (op : Blocks.Op) (x : ℝ) :
    (polynomial p op).eval x = op.eval p x := by cases op <;> rfl

theorem polynomial_degree (p : Cap) (op : Blocks.Op) :
    (polynomial p op).degree ≤ 2*p.N := by
  have := p.degree
  cases op <;> simp only [polynomial, Packing.Query.degree] <;> omega

def Bounded (U V : Cells m d) (R : ℕ) : Prop :=
  ∀ l j, |U l j| ≤ (R : ℤ) ∧ |V l j| ≤ (R : ℤ)

theorem bank_bound (h : Bounded U V R) : (bank U V).Bounded R := by
  intro l j
  simp only [bank, pad]
  split
  next hj =>
    obtain ⟨h₁,h₂⟩ := h l ⟨_,hj⟩
    rw [← Int.natCast_natAbs] at h₁ h₂
    exact ⟨by exact_mod_cast h₁, by exact_mod_cast h₂⟩
  next => simp

theorem matrix_bound (M : Table d) : (matrix M).Bounded 1 := by
  intro k j
  refine ⟨le_rfl, ?_⟩
  simp only [matrix, pad]
  split
  · exact readSign_bound _
  · decide

theorem matrix_original (hd : 0 < d) (hA : ∀ k j, IsSign (A k j))
    (b : Bool) (k j : Fin d) :
    ((matrix (supplied A b)).one k (index d j) : ℝ) = A k j := by
  simp only [matrix, pad_index]
  exact readSign_spec (hA k j) (factor_pos hd b)

def original (A : Table d) (U V : Cells m d) (R : ℕ) (r : Row m d) : Leaves d → ℝ :=
  pad (Outer.affine A U V R r)

theorem entry (hd : 0 < d) (hA : ∀ k j, IsSign (A k j))
    (b : Bool) (U V : Cells m d) (R : ℕ) (r : Row m d) (j : Leaves d) :
    ((bank U V).entry (matrix (supplied A b)) r.1 r.2 j : ℝ) / R =
      original A U V R r j := by
  rw [original, affine_pad A U V R r (fun k => ((matrix (supplied A b)).one r.2 k : ℝ))
    (matrix_original hd hA b r.2)]
  simp [Rows.entry, bank, matrix]

theorem value (hd : 0 < d) (hA : ∀ k j, IsSign (A k j)) (b : Bool)
    (p : Cap) (U V : Cells m d) (R : ℕ) (s : Request d) (r : Row m d) :
    (∑ k, (polynomial p s.op).eval
      (Packing.blockValue (bank U V) (matrix (supplied A b)) (columns s) R r.1 r.2 k)) =
      Blocks.direct p (original A U V R) s r := by
  apply Finset.sum_congr rfl
  intro k _
  rw [polynomial_eval]
  congr 1
  unfold Packing.blockValue Blocks.Request.sum
  apply Finset.sum_congr rfl
  intro j _
  rw [entry hd hA b U V R r j, mul_comm]
  rfl

end WalshSigns.Scan.Evaluate
