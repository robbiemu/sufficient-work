module

public import WalshSigns.Scan.Certificate.Check
public import WalshSigns.Scan.Padding.Setup
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # Local work for the certificate

This includes the padded address tables even if they already exist for
selection. Normalization and the single block response are separate.
-/

@[expose] public section
noncomputable section

namespace WalshSigns.Scan.Certificate

open CappedEnergy (energy)
open Outer (Bank Label)
open Padding (height)
open Parameters (L)

variable {m d : ℕ} {u : Bank m d}

/-- Allow twelve operations per label and coordinate in addition to the
recorded search. These cover indexing, loading and scaling a coordinate,
and writing both integer channels. -/
def tableWork (u : Bank m d) : ℕ :=
  ∑ l, ∑ j, (12 + (cell u l j).work)

/-- The last term pays for forming the signed request on padded slots,
testing the mask, reading and checking the answers, and returning the bit. -/
def localWork (u : Bank m d) : ℕ :=
  (denominator m d).work + Padding.setupWork m d + tableWork u +
    16 * (2 ^ height d + d + m * d + 1)

variable (hm : 0 < m) (hd : 0 < d)

include hm hd

theorem tableWork_le (hu : ∀ i, energy (u i) ≤ 1) :
    tableWork u ≤ m * d * (384 * (L m d + 1)) := by
  have hbits : (R m d).log2 + 1 ≤ 5 * L m d := by
    rw [Nat.log2_eq_log_two]
    exact Nat.log_lt_of_lt_pow (R_pos hm hd).ne' (R_lt hm hd)
  calc
    _ ≤ ∑ _l : Label m, ∑ _j : Fin d, 192 * (L m d + 1) := by
      refine Finset.sum_le_sum fun l _ => Finset.sum_le_sum fun j _ => ?_
      have h := (cell_spec hu l j).2
      unfold Outer.searchCost at h
      omega
    _ = _ := by
      simp only [Finset.sum_const, Finset.card_univ, smul_eq_mul, Label,
        Fintype.card_prod, Fintype.card_bool, Fintype.card_fin]
      ring

private theorem padding_le :
    Padding.setupWork m d ≤ m * d * (3072 * (L m d + 1) ^ 2) := by
  have a := Nat.le_mul_of_pos_left d hm
  have b := Nat.le_mul_of_pos_right m hd
  have c := Nat.mul_pos hm hd
  have h := Setup.height_le hm hd
  refine (Padding.setupWork_le m hd).trans ?_
  calc
    _ ≤ 3 * (m * d) * (256 * (2 * (L m d + 1)) ^ 2) :=
      Nat.mul_le_mul (by omega) (Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by omega) _))
    _ = _ := by ring

theorem localWork_le (hu : ∀ i, energy (u i) ≤ 1) :
    localWork u ≤ m * d * (4096 * (L m d + 1) ^ 2) := by
  have hmd := Nat.mul_pos hm hd
  have hslots := Padding.width_le hd
  have hd' := Nat.le_mul_of_pos_left d hm
  have htail : 16 * (2 ^ height d + d + m * d + 1) ≤ m * d * 80 := by omega
  have hinit := (denominator_work hm hd).trans (Nat.le_mul_of_pos_left _ hmd)
  unfold localWork
  refine (Nat.add_le_add (Nat.add_le_add (Nat.add_le_add hinit (padding_le hm hd))
    (tableWork_le hm hd hu)) htail).trans ?_
  rw [← Nat.mul_add, ← Nat.mul_add, ← Nat.mul_add]
  apply Nat.mul_le_mul_left
  have h : L m d + 1 ≤ (L m d + 1) ^ 2 := by
    rw [sq]
    exact Nat.le_mul_of_pos_right _ (Nat.succ_pos _)
  omega

end WalshSigns.Scan.Certificate
