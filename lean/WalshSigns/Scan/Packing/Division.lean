module

public import Mathlib.Data.Int.ModEq
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
# Division using comparisons and doubling

A register stores an integer exactly. The recursive stack stores one copy of
each doubled divisor. On the return path the quotient shifts left and gains
one bit. Fuel bounds the number of doublings, so no length or floor primitive
is needed.
-/

@[expose] public section

namespace WalshSigns.Scan.Packing

/-- Work counts operations and indexed accesses. `peak` bounds the magnitudes
of integer data registers, excluding the counters used for the analysis. -/
structure Run (α : Type) where
  out : α
  work : ℕ
  peak : ℕ

structure Run.Within {α : Type} (r : Run α) (W M : ℕ) : Prop where
  work : r.work ≤ W
  peak : r.peak ≤ M

theorem Run.Within.mono {α : Type} {r : Run α} {W M V N : ℕ} (h : r.Within W M)
    (hw : W ≤ V) (hm : M ≤ N) : r.Within V N :=
  ⟨h.work.trans hw, h.peak.trans hm⟩

structure QR where
  quot : ℕ
  rem : ℕ

/-- Four operations at a stop (tests and return slots). A nonterminal step
allows the tests, doubling and decrement, stack reads and writes, shift,
optional subtraction and increment, and return slots. -/
def divide : ℕ → ℕ → ℕ → Run QR
  | 0, x, y => ⟨⟨0, x⟩, 4, max x y⟩
  | f + 1, x, y =>
    if x < y then ⟨⟨0, x⟩, 4, max x y⟩
    else
      let d := divide f x (2 * y)
      let ans := if y ≤ d.out.rem then QR.mk (2 * d.out.quot + 1) (d.out.rem - y)
        else QR.mk (2 * d.out.quot) d.out.rem
      ⟨ans, d.work + 16, max d.peak (max ans.quot ans.rem)⟩

structure QR.Spec (d : QR) (x y : ℕ) : Prop where
  eqn : x = d.rem + d.quot * y
  lt : d.rem < y

theorem QR.Spec.quot_le {d : QR} {x y : ℕ} (h : d.Spec x y) : d.quot ≤ x := by
  have hp : 0 < y := Nat.lt_of_le_of_lt (Nat.zero_le d.rem) h.lt
  exact (Nat.le_mul_of_pos_right d.quot hp).trans
    ((Nat.le_add_left _ d.rem).trans_eq h.eqn.symm)

theorem QR.Spec.rem_le {d : QR} {x y : ℕ} (h : d.Spec x y) : d.rem ≤ x :=
  (Nat.le_add_right ..).trans_eq h.eqn.symm

theorem QR.Spec.mod {d : QR} {x y : ℕ} (h : d.Spec x y) : d.rem = x % y := by
  rw [h.eqn, Nat.add_mul_mod_self_right, Nat.mod_eq_of_lt h.lt]

theorem divide_spec (f x y : ℕ) (h : x < y * 2^f) :
    (divide f x y).out.Spec x y := by
  induction f generalizing y with
  | zero =>
    simp only [pow_zero, mul_one] at h
    exact ⟨by simp [divide], h⟩
  | succ f ih =>
    rw [divide]
    split
    next hxy => exact ⟨by simp, hxy⟩
    next =>
      have hh := ih (2 * y) (by rw [show 2 * y * 2^f = y * 2^(f+1) by rw [pow_succ]; ring]; exact h)
      have he := hh.eqn
      have hl := hh.lt
      dsimp only
      split
      next hrem =>
        exact ⟨by dsimp; rw [add_mul, one_mul]; nlinarith [Nat.sub_add_cancel hrem],
          by dsimp; omega⟩
      next => exact ⟨by dsimp; nlinarith, by dsimp; omega⟩

theorem divide_within (f x y : ℕ) (h : x < y * 2^f) :
    (divide f x y).Within (16 * f + 4) (max y (2*x)) := by
  induction f generalizing y with
  | zero => constructor <;> simp [divide]; omega
  | succ f ih =>
    have hs := divide_spec (f+1) x y h
    rw [divide] at hs ⊢
    split
    next => constructor <;> simp; omega
    next hxy =>
      rw [show y * 2^(f+1) = 2 * y * 2^f by rw [pow_succ]; ring] at h
      have hh := ih (2 * y) h
      have hw := hh.work
      have hp := hh.peak
      rw [ite_eq_right hxy] at hs
      have hq := hs.quot_le
      have hr := hs.rem_le
      constructor <;> dsimp only at * <;> omega

/-- One comparison for the sign and, when needed, the residue correction.
The remaining allowance covers sign changes, the zero test and return. -/
def residue (f : ℕ) (x : ℤ) (y : ℕ) : Run ℕ :=
  let d := divide f x.natAbs y
  let r := if x < 0 ∧ d.out.rem ≠ 0 then y - d.out.rem else d.out.rem
  ⟨r, d.work + 6, max d.peak r⟩

theorem residue_spec {f : ℕ} {x : ℤ} {y : ℕ} (h : x.natAbs < y * 2^f) :
    ((residue f x y).out : ℤ) = x % (y : ℤ) := by
  let d := (divide f x.natAbs y).out
  have hd : d.Spec x.natAbs y := divide_spec _ _ _ h
  have hl := hd.lt
  have he : (x.natAbs : ℤ) = d.rem + (d.quot : ℤ) * y := by exact_mod_cast hd.eqn
  change ((if x < 0 ∧ d.rem ≠ 0 then y - d.rem else d.rem : ℕ) : ℤ) = _
  by_cases hneg : x < 0
  · by_cases hz : d.rem = 0
    · rw [ite_eq_right (by simp [hz])]
      have hx : x = d.rem + (-(d.quot : ℤ)) * y := by rw [neg_mul]; omega
      rw [hx, Int.add_mul_emod_self_right, Int.emod_eq_of_lt (by omega) (by omega)]
    · rw [ite_eq_left ⟨hneg, hz⟩]
      have hx : x = ((y - d.rem : ℕ) : ℤ) + (-(d.quot : ℤ) - 1) * y := by
        rw [sub_mul, neg_mul, one_mul]
        omega
      rw [hx, Int.add_mul_emod_self_right, Int.emod_eq_of_lt (by omega) (by omega)]
  · rw [ite_eq_right (by simp [hneg])]
    have hx : x = d.rem + (d.quot : ℤ) * y := by omega
    rw [hx, Int.add_mul_emod_self_right, Int.emod_eq_of_lt (by omega) (by omega)]

theorem residue_within {f : ℕ} {x : ℤ} {y : ℕ} (h : x.natAbs < y * 2^f) :
    (residue f x y).Within (16 * f + 10) (max y (2*x.natAbs)) := by
  obtain ⟨hw, hp⟩ := divide_within _ _ _ h
  have hl := (divide_spec _ _ _ h).lt
  constructor
  · change (divide f x.natAbs y).work + 6 ≤ _
    omega
  · refine max_le hp ?_
    split <;> omega

theorem fuel_ok {x y b : ℕ} (hx : x ≤ 2^b) (hy : 0 < y) : x < y * 2^(b+1) := by
  apply lt_of_lt_of_le _ (Nat.le_mul_of_pos_left _ hy)
  rw [pow_succ]
  have hp := Nat.two_pow_pos b
  omega

end WalshSigns.Scan.Packing
