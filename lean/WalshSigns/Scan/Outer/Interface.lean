module

public import WalshSigns.Research.CappedEnergy
public import Mathlib.Analysis.SpecialFunctions.Log.Basic

/-! # The outer walk and its common-direction interface

The two signs of a constraint share a bank row. A call to the direction
routine receives both affine tables, a denominator and normalized weights.
Its two arrays let the walk score the moves without visiting the coefficients
of every constraint separately.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Outer

open CappedEnergy

abbrev Bank (m d : ℕ) := Fin m → Fin d → ℝ
abbrev Table (d : ℕ) := Fin d → Fin d → ℝ
abbrev Label (m : ℕ) := Fin m × Bool
abbrev Row (m d : ℕ) := Label m × Fin d
abbrev Cells (m d : ℕ) := Label m → Fin d → ℤ

structure Params where
  L : ℕ
  C : ℕ
  K : ℕ
  lam : ℝ
  D : ℝ

namespace Params

variable (p : Params)

def B : ℝ := 2 * p.C * p.D
def Q (d : ℕ) : ℕ := d * p.K ^ 2
def R (d : ℕ) : ℕ := 2 * p.Q d * p.C
def h : ℝ := 1 / (p.K : ℝ)
def T : ℕ := 128 * p.L * p.K ^ 2

/-- Only these inequalities and the temperature identity enter the walk proof. -/
structure Valid (m d : ℕ) : Prop where
  L_pos : 0 < p.L
  lam_pos : 0 < p.lam
  lam_sq : p.lam ^ 2 = 2 * Real.log (4 * (m : ℝ) * d)
  C_ge : p.lam * Real.exp 4 ≤ p.C
  D_ge : 1 ≤ p.D
  K_ge : 1000000 * (p.L : ℝ) * p.B ^ 3 ≤ p.K
  log_K : Real.log (p.K : ℝ) ≤ 32 * p.L
  log_d : Real.log (d : ℝ) ≤ p.L

end Params

variable {m d : ℕ}

def affine (A : Table d) (U V : Cells m d) (R : ℕ) (r : Row m d) (j : Fin d) : ℝ :=
  ((U r.1 j : ℝ) + V r.1 j * A r.2 j) / R

structure Direction (m d : ℕ) where
  signs : Fin d → ℝ
  z : Row m d → ℝ
  v : Row m d → ℝ

abbrev Oracle (m d : ℕ) :=
  Cells m d → Cells m d → ℕ → (Row m d → ℝ) → Direction m d

/-- The sign and energy bounds on the original columns after undoing padding. -/
def Guarantees (w : Row m d → ℝ) (D : ℝ) (a : Row m d → Fin d → ℝ)
    (s : Fin d → ℝ) : Prop :=
  (∀ j, IsSign (s j)) ∧ (∀ r, |total (a r) s| ≤ D) ∧
    (∑ r, w r * total (a r) s ^ 2) ≤ weighted w a

/-- The direction guarantee and the two additional block-query outputs.
The affine tables are bounded by the denominator on all calls of this walk. -/
def Good (choose : Oracle m d) (A : Table d) (p : Params) : Prop :=
  ∀ (U V : Cells m d) (R : ℕ) (w : Row m d → ℝ),
    R = p.R d → 0 < R → (∀ l j, |U l j| ≤ (R : ℤ) ∧ |V l j| ≤ (R : ℤ)) →
    (∀ r, energy (affine A U V R r) ≤ 1) →
    (∀ r, 0 ≤ w r) → (∑ r, w r) = 1 →
    let a := affine A U V R
    let out := choose U V R w
    Guarantees w p.D a out.signs ∧
      (∀ r, out.z r = total (a r) out.signs) ∧ (∀ r, out.v r = energy (a r))

end WalshSigns.Scan.Outer
