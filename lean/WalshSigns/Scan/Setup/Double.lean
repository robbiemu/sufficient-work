module

public import Mathlib.Data.Nat.Log

/-! Compute the first large enough power of two by doubling. The initial
fuel is just a termination bound. The loop stops at its first successful
comparison and never constructs a list of fuel length. -/

@[expose] public section

namespace WalshSigns.Scan.Setup

def findPower (N : ℕ) : ℕ → ℕ → ℕ → ℕ × ℕ
  | 0, k, _ => (k, 8)
  | fuel+1, k, x =>
    if N ≤ x then (k, 8)
    else
      let r := findPower N fuel (k+1) (x+x)
      (r.1, 8+r.2)

def doubling (N : ℕ) := findPower N (N+1) 0 1

private theorem findPower_eq (N k fuel : ℕ) (h : k ≤ Nat.clog 2 N)
    (hf : Nat.clog 2 N ≤ k + fuel) :
    findPower N fuel k (2^k) = (Nat.clog 2 N, 8 * (Nat.clog 2 N - k + 1)) := by
  induction fuel generalizing k with
  | zero =>
    rw [findPower]
    congr 1 <;> omega
  | succ f ih =>
    rw [findPower]
    split
    next he =>
      have := Nat.clog_le_of_le_pow he
      congr 1 <;> omega
    next he =>
      have hk : k < Nat.clog 2 N := (Nat.lt_clog_iff_pow_lt (by decide)).mpr (by omega)
      rw [← Nat.mul_two, ← Nat.pow_succ, ih (k+1) hk (by omega)]
      exact Prod.ext rfl (by dsimp; omega)

theorem doubling_eq (N : ℕ) :
    doubling N = (Nat.clog 2 N, 8 * (Nat.clog 2 N + 1)) := by
  have h : Nat.clog 2 N ≤ N := Nat.clog_le_of_le_pow Nat.lt_two_pow_self.le
  simpa [doubling] using findPower_eq N 0 (N+1) (Nat.zero_le _) (by omega)

theorem digits_eq {N : ℕ} (h : 0 < N) : Nat.clog 2 (N+1) = N.log2 + 1 := by
  rw [Nat.log2_eq_log_two]
  apply Nat.le_antisymm
  · exact Nat.clog_le_of_le_pow (Nat.lt_pow_succ_log_self (by decide : 1 < 2) N)
  · exact (Nat.lt_clog_iff_pow_lt (by decide : 1 < 2)).mpr
      (Nat.lt_succ_of_le (Nat.pow_log_le_self 2 h.ne'))

end WalshSigns.Scan.Setup
