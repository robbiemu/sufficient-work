module

public import KVReads.Halfspace.Sampling.Existence
public import Mathlib.Data.BitVec
public import Mathlib.Data.Nat.Log

/-! All fair bits for bounded sampling at one node. We reserve and charge a
complete tape even when the first sample passes. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

scoped instance wordFintype (w : ℕ) : Fintype (BitVec w) :=
  Fintype.ofEquiv (Fin (2^w)) BitVec.equivFin.toEquiv.symm

/-- At each slot we can try 28 words of exactly the required width. -/
abbrev RowTape (m : ℕ) := Fin 28 → BitVec (Nat.clog 2 m)

abbrev RoundTape (m s : ℕ) := Fin s → RowTape m

def roundCap (m s : ℕ) : ℕ := 4 * (s+1) * Nat.clog 2 m

abbrev Tape (m s : ℕ) := Fin (roundCap m s) → RoundTape m s

def bitBudget (m s : ℕ) : ℕ := roundCap m s * s * 28 * Nat.clog 2 m

theorem word_card (w : ℕ) : Nat.card (BitVec w) = 2^w :=
  (Nat.card_congr BitVec.equivFin.toEquiv).trans (Nat.card_fin _)

/-- The product law used below assigns one point to every bit string of
the charged length. This also covers m=1, when there are no random bits. -/
theorem tape_card (m s : ℕ) : Nat.card (Tape m s) = 2^(bitBudget m s) := by
  simp only [Tape, RoundTape, RowTape, Nat.card_fun, Nat.card_fin, word_card,
    ← pow_mul, bitBudget]
  congr 1
  ring

theorem slot_cap : Nat.clog 2 (2 * sampleSize) = 28 := by decide

theorem word_space_le {m : ℕ} (hm : 0 < m) : 2^(Nat.clog 2 m) ≤ m * 2 := by
  by_cases h : 1 < m
  · have hp := Nat.clog_pos (by decide : 1 < 2) h
    have hl := Nat.pow_pred_clog_lt_self 2 h
    calc
      _ = 2^(Nat.clog 2 m).pred * 2 := by
        rw [← pow_succ, show (Nat.clog 2 m).pred + 1 = Nat.clog 2 m from Nat.succ_pred_eq_of_pos hp]
      _ ≤ _ := Nat.mul_le_mul_right _ hl.le
  · have h1 : m = 1 := by omega
    subst m
    decide

end KVReads.Halfspace.Sampling
