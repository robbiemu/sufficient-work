module

public import WalshSigns.Scan.Accounting
public import WalshSigns.Scan.Access.Table
public import WalshSigns.Scan.Circuit.Output

/-! # Deterministic selection for a sign table or a linear circuit

The two entry points take the supplied representation and arbitrary
real inputs. No specification-only table is passed to the circuit run.
The work of obtaining that circuit is a separate charge P.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan

open CappedEnergy (IsSign)
open Outer (Table Bank)
open Parameters (L)
open Accounting (overhead selection)
open Circuit (Computes Program size)

variable {m d : ℕ} (hm : 0 < m) (hd : 0 < d)

/-- Supply either A itself or H. The same selector reads their signs. -/
def selectTable (M : Table d) (x : Bank m d) :=
  select hm hd (fromTable hm hd M) x

/-- In circuit mode the representation flag determines the scaling of
the transpose. Preparation, including constants, is charged once. -/
def selectCircuit (P : ℕ) (b : Bool) (c : Program d) (x : Bank m d) : Packing.Run (Output d) :=
  let r := select hm hd (fromCircuit hm hd b c) x
  ⟨r.out, P + r.work, r.peak⟩

theorem table_spec {A : Table d} (hA : ∀ k j, IsSign (A k j)) (b : Bool) (x : Bank m d) :
    let r := selectTable hm hd (supplied A b) x
    Verified A x r.out ∧ r.Within ((d^2 + m*d) * overhead (L m d))
      (Direction.peak m d (min (2*m) d)) := by
  have h := selection hm hd (table_valid hm hd hA b) hA x
  rw [table_rows] at h
  exact h

theorem circuit_spec {A : Table d} {b : Bool} {c : Program d}
    (hA : ∀ k j, IsSign (A k j)) (hc : Computes c (supplied A b))
    (P : ℕ) (x : Bank m d) :
    let r := selectCircuit hm hd P b c x
    Verified A x r.out ∧ r.Within (P + (size c + m*d) * overhead (L m d))
      (Direction.peak m d d) := by
  obtain ⟨h, hw⟩ := selection hm hd (circuit_valid hm hd hA hc) hA x
  exact ⟨h, ⟨Nat.add_le_add_left hw.work P, hw.peak⟩⟩

/-- Use the largest polynomial degree requested by either walk or the
certificate. The sign bit and the inclusive endpoint are included. -/
theorem table_registers {A : Table d} (hA : ∀ k j, IsSign (A k j)) (b : Bool) (x : Bank m d) :
    let r := selectTable hm hd (supplied A b) x
    Accounting.SignedWidth r.peak (min m d) m d (2 * Setup.degree m d) := by
  have h := (Setup.cap hm hd).degree
  exact Accounting.signedWidth hm hd (Nat.mul_pos (by decide) h) (by omega)
    (by omega : min (2*m) d ≤ 2 * min m d) (table_spec hm hd hA b x).2.peak

/-- The circuit always encodes d rows. Internal real signals are outside
the integer width statement. -/
theorem circuit_registers {A : Table d} {b : Bool} {c : Program d}
    (hA : ∀ k j, IsSign (A k j)) (hc : Computes c (supplied A b))
    (P : ℕ) (x : Bank m d) :
    let r := selectCircuit hm hd P b c x
    Accounting.SignedWidth r.peak d m d (2 * Setup.degree m d) := by
  have h := (Setup.cap hm hd).degree
  exact Accounting.signedWidth hm hd (Nat.mul_pos (by decide) h) hd
    (by omega : d ≤ 2 * d) (circuit_spec hm hd hA hc P x).2.peak

/-- Additional output assertion of the circuit theorem. Exact values and
checks are for the original bank. -/
theorem circuit_outputs {A : Table d} {b : Bool} {c : Program d}
    (hA : ∀ k j, IsSign (A k j)) (hc : Computes c (supplied A b))
    (P : ℕ) (x : Bank m d) :
    let s := (selectCircuit hm hd P b c x).out.signs
    let out := Circuit.report b c x s
    (∀ i, out.out.values i = transform A (x i) s) ∧
      out.out.accepted = true ∧ out.work ≤ m * (96 * (size c + d)) := by
  have h := (circuit_spec hm hd hA hc P x).1.1
  obtain ⟨hy, hok, hw⟩ := Circuit.report_spec hm hd hc x (selectCircuit hm hd P b c x).out.signs
  exact ⟨hy, hok.mpr h, hw⟩

end WalshSigns.Scan
