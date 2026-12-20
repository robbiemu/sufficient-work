module

public import WalshSigns.Scan.Primes.Sieve

/-! # Indexed sieve

Each entry on a stride list costs one flag write, including duplicates.
The final scan tests one flag for each candidate. The finite-set sieve is
a specification of this run used to count primes and prove primality.
-/

@[expose] public section

namespace WalshSigns.Scan.Primes

def fill {n : ℕ} (v : Vector Bool n) : List ℕ → Vector Bool n
  | [] => v
  | j::js => if h : j < n then fill (v.set j true h) js else fill v js

private theorem fill_spec {n p : ℕ} (h : p < n) (v : Vector Bool n) (xs : List ℕ) :
    (fill v xs)[p] = true ↔ p ∈ xs ∨ v[p] = true := by
  induction xs generalizing v with
  | nil => simp [fill]
  | cons i xs ih =>
    rw [fill, List.mem_cons]
    split
    next hi =>
      rw [ih, Vector.getElem_set]
      by_cases he : i = p
      · simp [he]
      · simp [he, Ne.symm he]
    next hi =>
      rw [ih]
      simp [show p ≠ i by omega]

def flags (B : ℕ) : ℕ → Vector Bool (B+1)
  | 0 => Vector.replicate _ false
  | k+1 => fill (flags B k) (marks B (k+2))

theorem flags_spec {p B : ℕ} (h : p < B+1) (k : ℕ) :
    (flags B k)[p] = true ↔ ∃ j < k, p ∈ marks B (j+2) := by
  induction k with
  | zero => simp [flags]
  | succ k ih =>
    rw [flags, fill_spec, ih]
    constructor
    · rintro (ha | ⟨j,hj,ha⟩)
      · exact ⟨k, by omega, ha⟩
      · exact ⟨j, by omega, ha⟩
    · rintro ⟨j,hj,ha⟩
      rcases Nat.lt_or_eq_of_le (Nat.le_of_lt_succ hj) with hl | rfl
      · exact Or.inr ⟨j, hl, ha⟩
      · exact Or.inl ha

def emit (B : ℕ) : List ℕ :=
  let v := flags B B
  (List.range (B+1)).filter fun p =>
    if h : p < B+1 then decide (2 ≤ p ∧ v[p] ≠ true) else false

theorem emit_eq (B : ℕ) : emit B = sieve B := by
  unfold emit sieve
  apply List.filter_congr
  intro p hp
  have h := List.mem_range.mp hp
  simp [h, marked, flags_spec h, Ne]

end WalshSigns.Scan.Primes
