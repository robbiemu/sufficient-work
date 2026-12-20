module

public import WalshSigns.Scan.Access.Circuit
import Mathlib.Tactic.Ring

/-! # Returning and checking the exact transformed vectors

This is an optional forward pass on the original vectors. The smaller
degree-one check used by selection returns no transforms.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Circuit

open Outer (Bank Table)

variable {m d : ℕ}

def signed (x s : Fin d → ℝ) := fun j => s j * x j

/-- A normalized circuit needs no correction. A circuit for A is divided
by the square root of d after each forward call. -/
def rotated (b : Bool) (c : Program d) (x s : Fin d → ℝ) : Fin d → ℝ :=
  let y := forward c (signed x s)
  fun k => if b then y k else y k / Real.sqrt d

theorem rotated_eq {A : Table d} {b : Bool} {c : Program d} (hc : Computes c (supplied A b))
    (x s : Fin d → ℝ) : rotated b c x s = transform A x s := by
  funext k
  simp only [rotated, hc (signed x s) k, transform, supplied, factor, signed]
  cases b
  · simp only [Bool.false_eq_true, ite_false, div_eq_mul_inv, Finset.sum_mul]
    exact Finset.sum_congr rfl fun _ _ => by ring
  · rfl

structure Report (m d : ℕ) where
  values : Bank m d
  accepted : Bool

/-- Cache each output row and its norm-based bound. Beyond the forward
passes charge for signing, reading the bank, computing norms and thresholds,
rescaling and writing all outputs, comparing coordinates and testing signs. -/
def report (b : Bool) (c : Program d) (x : Bank m d) (s : Fin d → ℝ) : Run (Report m d) :=
  let rows := Vector.ofFn fun i => rotated b c (x i) s
  let limits := Vector.ofFn fun i => threshold m (x i)
  let y := read le_rfl rows
  let ok := decide ((∀ j, s j = 1 ∨ s j = -1) ∧ ∀ i k, |y i k| ≤ read le_rfl limits i)
  ⟨⟨y, ok⟩, 8 * (d+1) + ∑ i, (forwardWork c (signed (x i) s) + 48 * (d+1))⟩

theorem report_spec {A : Table d} {b : Bool} {c : Program d} (hm : 0 < m) (hd : 0 < d)
    (hc : Computes c (supplied A b)) (x : Bank m d) (s : Fin d → ℝ) :
    let res := report b c x s
    (∀ i, res.out.values i = transform A (x i) s) ∧
      (res.out.accepted = true ↔ Meets A x s) ∧ res.work ≤ m * (96 * (size c + d)) := by
  refine ⟨?_, ?_, ?_⟩
  · intro i
    simp only [report, read_ofFn, rotated_eq hc]
  · simp only [report, read_ofFn, rotated_eq hc, decide_eq_true_eq]
    rfl
  · dsimp only [report]
    have ha : 8 * (d+1) ≤ m * (8 * (d+1)) := Nat.le_mul_of_pos_left _ hm
    have hb (i : Fin m) := forwardWork_le c (signed (x i) s)
    calc
      _ ≤ m * (8 * (d+1)) + ∑ _i : Fin m, (32 * size c + 48 * (d+1)) :=
        Nat.add_le_add ha (Finset.sum_le_sum fun i _ => Nat.add_le_add_right (hb i) _)
      _ ≤ _ := by
        simp only [Finset.sum_const, Finset.card_univ, Fintype.card_fin, smul_eq_mul,
          ← Nat.mul_add]
        exact Nat.mul_le_mul_left m (by have := dimension_le_size c; omega)

end WalshSigns.Scan.Circuit
