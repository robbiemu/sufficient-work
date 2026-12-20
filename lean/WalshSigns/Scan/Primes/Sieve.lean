module

public import WalshSigns.Scan.Primes.Count
public import Mathlib.Data.Finset.Union
public import Mathlib.Data.Finset.Card
public import Mathlib.Data.List.Range
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# The sieve and its write count

For each stride i starting at two, mark 2i, 3i, … until the limit is
passed. Membership in the union is stored in a single indexed Boolean
array. Repeated writes are counted, including writes at composite strides.
The last scan emits increasing primes directly into an indexed list.
-/

@[expose] public section

namespace WalshSigns.Scan.Primes

open Finset

/-- The list of addresses written by a single inner loop, without division. -/
def visit (B i : ℕ) : ℕ → ℕ → List ℕ
  | 0, _ => []
  | fuel + 1, x => if x ≤ B then x :: visit B i fuel (x + i) else []

def marks (B i : ℕ) := visit B i (B + 1) (i * 2)

def marked (B : ℕ) : Finset ℕ :=
  (range B).biUnion fun j => (marks B (j+2)).toFinset

def sieve (B : ℕ) : List ℕ :=
  let flags := marked B
  (List.range (B+1)).filter fun p => decide (2 ≤ p ∧ p ∉ flags)

private theorem mem_visit {B i p : ℕ} (fuel k : ℕ) (h : B < i * (k + fuel)) :
    p ∈ visit B i fuel (i * k) ↔ ∃ l, k ≤ l ∧ p = i * l ∧ p ≤ B := by
  induction fuel generalizing k with
  | zero =>
    rw [visit]
    simp only [List.not_mem_nil, false_iff]
    rintro ⟨l, hl, rfl, hp⟩
    exact (not_le.mpr h) ((Nat.mul_le_mul_left i hl).trans hp)
  | succ f ih =>
    rw [visit]
    split
    next hx =>
      rw [List.mem_cons, ← Nat.mul_succ, ih (k+1) (by rwa [show k+1+f = k+(f+1) by omega])]
      constructor
      · rintro (rfl | ⟨l, hl, hpl, hp⟩)
        · exact ⟨k, le_rfl, rfl, hx⟩
        · exact ⟨l, by omega, hpl, hp⟩
      · rintro ⟨l, hl, hpl, hp⟩
        rcases hl.eq_or_lt with rfl | hlt
        · exact .inl hpl
        · exact .inr ⟨l, hlt, hpl, hp⟩
    next hx =>
      simp only [List.not_mem_nil, false_iff]
      rintro ⟨l, hl, rfl, hp⟩
      exact hx ((Nat.mul_le_mul_left i hl).trans hp)

theorem mem_marked {B p : ℕ} :
    p ∈ marked B ↔ ∃ i k, 2 ≤ i ∧ 2 ≤ k ∧ p = i * k ∧ p ≤ B := by
  simp only [marked, mem_biUnion, mem_range, List.mem_toFinset, marks]
  have bound (j : ℕ) : B < (j+2) * (2 + (B+1)) :=
    lt_of_lt_of_le (by omega) (Nat.le_mul_of_pos_left _ (by omega))
  constructor
  · rintro ⟨j, _, hp⟩
    obtain ⟨k, hk⟩ := (mem_visit _ _ (bound j)).mp hp
    exact ⟨j+2, k, by omega, hk⟩
  · rintro ⟨i, k, hi, hk, rfl, hp⟩
    obtain ⟨j, rfl⟩ := Nat.exists_eq_add_of_le' hi
    exact ⟨j, by have := Nat.le_mul_of_pos_right (j+2) (by omega : 0 < k); omega,
      (mem_visit _ _ (bound j)).mpr ⟨k, hk, rfl, hp⟩⟩

theorem mem_sieve {B p : ℕ} : p ∈ sieve B ↔ p ≤ B ∧ Nat.Prime p := by
  simp only [sieve, List.mem_filter, List.mem_range, decide_eq_true_eq, mem_marked,
    Nat.prime_iff_not_exists_mul_eq, Nat.lt_succ_iff]
  constructor
  · rintro ⟨h, hp, hn⟩
    refine ⟨h, hp, ?_⟩
    rintro ⟨i, k, hi, hk, he⟩
    have hi' : 2 ≤ i := by
      by_contra! hlt
      rcases (show i = 0 ∨ i = 1 by omega) with rfl | rfl <;> simp at he <;> omega
    have hk' : 2 ≤ k := by
      by_contra! hlt
      rcases (show k = 0 ∨ k = 1 by omega) with rfl | rfl <;> simp at he <;> omega
    exact hn ⟨i, k, hi', hk', he.symm, h⟩
  · rintro ⟨h, hp, hn⟩
    refine ⟨h, hp, ?_⟩
    rintro ⟨i, k, hi, hk, rfl, _⟩
    exact hn ⟨i, k, by nlinarith, by nlinarith, rfl⟩

theorem sieve_nodup (B : ℕ) : (sieve B).Nodup := List.nodup_range.filter _

theorem sieve_length (B : ℕ) : (sieve B).length = (primesTo B).card := by
  rw [← List.toFinset_card_of_nodup (sieve_nodup B)]
  congr 1
  ext p
  simp [mem_sieve, primesTo]

end WalshSigns.Scan.Primes
