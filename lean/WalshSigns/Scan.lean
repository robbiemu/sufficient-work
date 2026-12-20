module

public import WalshSigns.Scan.Selection
import Mathlib.Tactic.Ring

/-!
# Shared signs from a table or a circuit

The constants are uniform in the dimensions, bank, table and supplied
description. The peak condition `Meets` is coordinatewise, on the original
real inputs. The returned bit in `Verified` records a separate successful
check of the common mask. No orthogonality assumption occurs.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan

open Outer (Table Bank)
open CappedEnergy (IsSign)
open Circuit (Program Computes size)

/-- Theorem 1. Charge the entire matrix, including preprocessing. -/
theorem table_selection :
    ∃ C k : ℕ, ∀ {m d : ℕ} (hm : 0 < m) (hd : 0 < d) {A : Table d},
      (∀ i j, IsSign (A i j)) → ∀ (b : Bool) (x : Bank m d),
      let ans := selectTable hm hd (supplied A b) x
      Verified A x ans.out ∧ (ans.work : ℝ) ≤
        C * ((d : ℝ)^2 + (m : ℝ)*d) * Real.log (4 * (m : ℝ) * d)^k := by
  obtain ⟨C,k,h⟩ := Accounting.uniform
  refine ⟨C,k,?_⟩
  intro m d hm hd A hA b x
  obtain ⟨hv, hw⟩ := table_spec hm hd hA b x
  refine ⟨hv, (Nat.cast_le.mpr hw.work).trans ?_⟩
  refine (h hm hd _).trans_eq ?_
  push_cast
  rfl

/-- A large bank absorbs the complete scan, even for arbitrary signs. -/
theorem large_bank :
    ∃ C k : ℕ, ∀ {m d : ℕ} (hm : 0 < m) (hd : 0 < d), d ≤ m →
      ∀ {A : Table d}, (∀ i j, IsSign (A i j)) → ∀ (b : Bool) (x : Bank m d),
      let ans := selectTable hm hd (supplied A b) x
      Verified A x ans.out ∧ (ans.work : ℝ) ≤
        C * ((m : ℝ) * d) * Real.log (4 * (m : ℝ) * d)^k := by
  obtain ⟨C,k,h⟩ := Accounting.uniform
  refine ⟨2*C,k,?_⟩
  intro m d hm hd hdm A hA b x
  obtain ⟨hv, hw⟩ := table_spec hm hd hA b x
  have ha : d^2 + m*d ≤ 2*(m*d) := by
    rw [sq, two_mul]
    exact Nat.add_le_add_right (Nat.mul_le_mul_right _ hdm) _
  have ht := hw.work.trans (Nat.mul_le_mul_right _ ha)
  refine ⟨hv, (Nat.cast_le.mpr ht).trans ((h hm hd (2*(m*d))).trans_eq ?_)⟩
  push_cast
  ring

/-- Theorem 2. The description is supplied and its acquisition charge P
is paid once. See `circuit_outputs` for the optional exact outputs. -/
theorem circuit_selection :
    ∃ C k : ℕ, ∀ {m d : ℕ} (hm : 0 < m) (hd : 0 < d) {A : Table d}
      {b : Bool} {c : Program d}, (∀ i j, IsSign (A i j)) →
      Computes c (supplied A b) → ∀ (P : ℕ) (x : Bank m d),
      let ans := selectCircuit hm hd P b c x
      Verified A x ans.out ∧ (ans.work : ℝ) ≤
        P + C * ((size c : ℝ) + (m : ℝ)*d) * Real.log (4 * (m : ℝ) * d)^k := by
  obtain ⟨C,k,h⟩ := Accounting.uniform
  refine ⟨C,k,?_⟩
  intro m d hm hd A b c hA hc P x
  obtain ⟨hv, hw⟩ := circuit_spec hm hd hA hc P x
  refine ⟨hv, (Nat.cast_le.mpr hw.work).trans ?_⟩
  rw [Nat.cast_add]
  apply add_le_add_right
  simpa only [Nat.cast_add, Nat.cast_mul] using h hm hd (size c + m*d)

end WalshSigns.Scan
