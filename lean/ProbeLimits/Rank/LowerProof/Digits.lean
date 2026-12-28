module

public import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring

/-! Each marked subset contributes one power of a common base. If there are
fewer summands than the base, the digit at a given exponent counts precisely
the summands at that exponent. -/

@[expose] public section

namespace ProbeLimits.Rank.LowerProof

open Finset

/-- The lower exponents sum to less than one unit in position `k`, and the
higher exponents are multiples of the place value at `k + 1`. -/
theorem digit_sum_powers {α : Type*} (s : Finset α) (e : α → ℕ)
    {b k : ℕ} (hb : 0 < b) (hs : s.card < b) (hk : 0 < k) :
    ((∑ x ∈ s, b ^ e x) / b ^ k) % b = (s.filter (fun x ↦ e x = k)).card := by
  let low := s.filter (fun x ↦ e x < k)
  let equal := s.filter (fun x ↦ e x = k)
  let high := s.filter (fun x ↦ k < e x)
  have hlow : (∑ x ∈ low, b ^ e x) < b ^ k := by
    calc
      (∑ x ∈ low, b ^ e x) ≤ ∑ _x ∈ low, b ^ (k - 1) := by
        apply sum_le_sum
        intro x hx
        have he := (mem_filter.mp hx).2
        exact Nat.pow_le_pow_right hb (by omega)
      _ = low.card * b ^ (k - 1) := by simp
      _ < b * b ^ (k - 1) :=
        Nat.mul_lt_mul_of_pos_right ((card_filter_le ..).trans_lt hs) (Nat.pow_pos hb)
      _ = b ^ k := by rw [Nat.mul_comm, ← pow_succ, Nat.sub_add_cancel hk]
  have hequal : (∑ x ∈ equal, b ^ e x) = equal.card * b ^ k := by
    calc
      _ = ∑ _x ∈ equal, b ^ k := by
        apply sum_congr rfl
        intro x hx
        rw [(mem_filter.mp hx).2]
      _ = _ := by simp
  have hhigh : b ^ (k + 1) ∣ ∑ x ∈ high, b ^ e x := by
    apply dvd_sum
    intro x hx
    exact Nat.pow_dvd_pow b (mem_filter.mp hx).2
  obtain ⟨q, hq⟩ := hhigh
  have hsplit : (∑ x ∈ s, b ^ e x) =
      (∑ x ∈ low, b ^ e x) + (∑ x ∈ equal, b ^ e x) + (∑ x ∈ high, b ^ e x) := by
    simp only [low, equal, high, sum_filter, ← sum_add_distrib]
    apply sum_congr rfl
    intro x _
    rcases lt_trichotomy (e x) k with h | h | h
    · simp [h, h.ne, h.not_gt]
    · simp [h]
    · simp [h, h.ne', h.not_gt]
  rw [hsplit, hequal, hq, pow_succ]
  rw [show (∑ x ∈ low, b ^ e x) + equal.card * b ^ k + b ^ k * b * q =
      (∑ x ∈ low, b ^ e x) + b ^ k * (equal.card + b * q) by ring]
  rw [Nat.add_mul_div_left _ _ (Nat.pow_pos hb), Nat.div_eq_of_lt hlow,
    Nat.zero_add, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt]
  exact (card_filter_le ..).trans_lt hs

end ProbeLimits.Rank.LowerProof
