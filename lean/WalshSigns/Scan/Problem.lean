module

public import WalshSigns.Scan.Parameters.Basic

/-! # A single mask for a bank of arbitrary real vectors

A is the sign table. The representation can supply A itself or its
positive rescaling H. The target always refers to H and the original
bank, with one bound for every output coordinate of every input.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan

open Outer (Bank Table)
open CappedEnergy (IsSign energy)

variable {m d : ℕ}

def length (x : Fin d → ℝ) := Real.sqrt (energy x)

def transform (A : Table d) (x s : Fin d → ℝ) (k : Fin d) :=
  ∑ j, (A k j / Real.sqrt d) * (s j * x j)

def threshold (m : ℕ) (x : Fin d → ℝ) :=
  length x * Real.sqrt (2 * Real.log (4 * (m : ℝ) * d) / d)

def Meets (A : Table d) (x : Bank m d) (s : Fin d → ℝ) : Prop :=
  (∀ j, IsSign (s j)) ∧ ∀ i k, |transform A (x i) s k| ≤ threshold m (x i)

/-- The margin used internally, after normalizing the bank. -/
def Margin (A : Table d) (u : Bank m d) (s : Fin d → ℝ) : Prop :=
  (∀ j, IsSign (s j)) ∧ ∀ i k, |∑ j, A k j * u i j * s j| <
    Parameters.lam m d - Real.log (4 / 3) / Parameters.lam m d

def factor (normalized : Bool) (d : ℕ) : ℝ :=
  if normalized then Real.sqrt d else 1

def supplied (A : Table d) (normalized : Bool) : Table d :=
  fun k j => A k j / factor normalized d

theorem factor_pos (hd : 0 < d) (b : Bool) : 0 < factor b d := by
  unfold factor
  split <;> positivity

/-- Only a comparison is needed, even for normalized tables. -/
def readSign (x : ℝ) : ℤ := if x < 0 then -1 else 1

theorem readSign_spec {x c : ℝ} (hs : IsSign x) (hc : 0 < c) :
    (readSign (x / c) : ℝ) = x := by
  rcases hs with rfl | rfl
  · simp [readSign, not_lt.mpr hc.le]
  · simp [readSign, div_neg_of_neg_of_pos (by norm_num : (-1:ℝ) < 0) hc]

theorem readSign_bound (x : ℝ) : (readSign x).natAbs ≤ 1 := by
  unfold readSign
  split <;> decide

end WalshSigns.Scan
