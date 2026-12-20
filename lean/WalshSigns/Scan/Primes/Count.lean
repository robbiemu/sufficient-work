module

public import Mathlib.Data.Nat.Choose.Factorization
public import Mathlib.Data.Finset.Range
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# A sufficient sieve length

A central binomial coefficient contains at most one full factor of size
2n per prime. Comparing the resulting product with 4^n/n gives an explicit
linear-times-bit-length stopping bound. We allocate the sieve in one
pass using the estimate in Section 5.2.
-/

@[expose] public section

namespace WalshSigns.Scan.Primes

open Finset

def primesTo (x : ℕ) := (range (x + 1)).filter Nat.Prime

theorem binom_le {n : ℕ} (hn : 0 < n) :
    n.centralBinom ≤ (2 * n) ^ (primesTo (2 * n)).card := by
  let f := fun p => p ^ n.centralBinom.factorization p
  have he : ∏ p ∈ primesTo (2 * n), f p = n.centralBinom := by
    rw [← Nat.prod_pow_factorization_centralBinom]
    unfold primesTo
    apply Finset.prod_filter_of_ne
    intro p _ hp
    by_contra h
    simp [f, Nat.factorization_eq_zero_of_not_prime _ h] at hp
  calc
    _ = ∏ p ∈ primesTo (2 * n), f p := he.symm
    _ ≤ ∏ _p ∈ primesTo (2 * n), 2 * n :=
      Finset.prod_le_prod fun _ _ => Nat.pow_factorization_choose_le (by positivity)
    _ = _ := by rw [prod_const]

/-- Here a is the number of encoded rows and P bounds its bit length. -/
def limit (a P : ℕ) := 2 * (a * (P + 4))

theorem limit_le {a P : ℕ} (ha : a ≤ 2 ^ P) :
    limit a P ≤ 2 ^ (2 * (P + 4)) := by
  calc
    _ ≤ 2 * (2 ^ P * 2 ^ (P + 4)) :=
      Nat.mul_le_mul_left 2 (Nat.mul_le_mul ha (Nat.lt_two_pow_self (n := P + 4)).le)
    _ = 2 ^ (1 + (P + (P + 4))) := by rw [pow_add _ 1, pow_one, pow_add _ P (P + 4)]
    _ ≤ _ := Nat.pow_le_pow_right (by decide) (by omega)

theorem enough {a P : ℕ} (ha : a ≤ 2 ^ P) :
    a ≤ (primesTo (limit a P)).card := by
  by_cases h0 : a = 0
  · simp [h0]
  let n := a * (P + 4)
  have hn : 4 ≤ n := by
    change 4 ≤ a * (P + 4)
    exact le_trans (by omega : 4 ≤ P + 4) (Nat.le_mul_of_pos_left _ (by omega))
  let r := (primesTo (2 * n)).card
  have hb := Nat.four_pow_lt_mul_centralBinom n hn
  by_contra! h
  have hr : r + 1 ≤ a := h
  have hu : 2 * n ≤ 2 ^ (2 * (P + 4)) := limit_le ha
  apply (not_le_of_gt hb)
  calc
    _ ≤ (2 * n) * (2 * n) ^ r :=
      Nat.mul_le_mul (by omega) (binom_le (by omega))
    _ = (2 * n) ^ (r + 1) := by rw [pow_succ, mul_comm]
    _ ≤ (2 ^ (2 * (P + 4))) ^ a :=
      le_trans (Nat.pow_le_pow_left hu _) (Nat.pow_le_pow_right (by positivity) hr)
    _ = 4 ^ n := by
      rw [← pow_mul, show 2 * (P + 4) * a = 2 * n by unfold n; ring, pow_mul]
      rfl

end WalshSigns.Scan.Primes
