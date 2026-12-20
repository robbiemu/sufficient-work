module

public import WalshSigns.Scan.Primes.Work
public import WalshSigns.Scan.Primes.Flags
import Mathlib.NumberTheory.Bertrand
import Mathlib.Data.List.Nodup
import Mathlib.Data.List.Sort

/-!
# Two outputs of the same sieve

The block code takes a prefix. The hash family takes the first survivor
above a threshold. Bertrand's theorem shortens the scan for that threshold,
without changing which prime is returned.
-/

@[expose] public section

namespace WalshSigns.Scan.Primes

variable {a P : ℕ}

theorem enough_output (ha : a ≤ 2^P) : a ≤ (sieve (limit a P)).length := by
  rw [sieve_length]
  exact enough ha

/-- Build the array once. A partial application to the size proof
returns an indexed accessor, shared by all later powers. -/
def first (ha : a ≤ 2^P) : Fin a → ℕ :=
  let entries := (emit (limit a P)).toArray
  fun i => entries[i.val]'(by
    simp only [entries, emit_eq, List.size_toArray]
    exact i.isLt.trans_le (enough_output ha))

theorem first_eq (ha : a ≤ 2^P) (i : Fin a) :
    first ha i = (sieve (limit a P)).get (Fin.castLE (enough_output ha) i) := by
  simp [first, emit_eq]

theorem first_injective (ha : a ≤ 2^P) : Function.Injective (first ha) := by
  intro i j he
  rw [first_eq, first_eq] at he
  have h := (List.nodup_iff_injective_get.mp (sieve_nodup (limit a P))) he
  have heq := congrArg Fin.val h
  exact Fin.ext heq

theorem first_spec (ha : a ≤ 2^P) (i : Fin a) :
    Nat.Prime (first ha i) ∧ first ha i ≤ 2^(2*(P+4)) := by
  have h : first ha i ∈ sieve (limit a P) := first_eq ha i ▸ List.get_mem ..
  exact ⟨(mem_sieve.mp h).2, (mem_sieve.mp h).1.trans (limit_le ha)⟩

def candidates (s : ℕ) := (emit (2*s)).filter fun p => decide (s ≤ p)

def nextPrime (s : ℕ) := (candidates s).headD 0

theorem mem_candidates {s p : ℕ} :
    p ∈ candidates s ↔ p ≤ 2*s ∧ Nat.Prime p ∧ s ≤ p := by
  simp [candidates, emit_eq, mem_sieve, and_assoc]

theorem nextPrime_spec {s : ℕ} (hs : 0 < s) :
    nextPrime s ≤ 2*s ∧ Nat.Prime (nextPrime s) ∧ s ≤ nextPrime s := by
  obtain ⟨p, hp, hlo, hhi⟩ := Nat.exists_prime_lt_and_le_two_mul s hs.ne'
  have hm := (mem_candidates (s := s) (p := p)).mpr ⟨hhi, hp, hlo.le⟩
  apply mem_candidates.mp
  unfold nextPrime
  cases e : candidates s with
  | nil => simp [e] at hm
  | cons => simp

theorem nextPrime_le {s p : ℕ} (hs : 0 < s) (hp : p.Prime) (h : s ≤ p) :
    nextPrime s ≤ p := by
  by_cases hb : p ≤ 2*s
  · have hm := (mem_candidates (s := s) (p := p)).mpr ⟨hb, hp, h⟩
    have ht : (candidates s).Pairwise (· < ·) := by
      rw [candidates, emit_eq]
      exact (List.pairwise_lt_range.filter _).filter _
    unfold nextPrime
    cases e : candidates s with
    | nil => simp
    | cons x xs =>
      rw [e, List.mem_cons] at hm
      rw [e, List.pairwise_cons] at ht
      rcases hm with rfl | hm
      · exact le_rfl
      · exact (ht.1 p hm).le
  · exact (nextPrime_spec hs).1.trans (by omega)

/-- One additional linear pass for the threshold test. -/
def nextWork (s : ℕ) : ℕ := work (2*s) + 8*(2*s+1)

theorem nextWork_le (s : ℕ) :
    nextWork s ≤ 52*(2*s+1)^2 + 8*(2*s+1) :=
  Nat.add_le_add_right (work_le_square _) _

end WalshSigns.Scan.Primes
