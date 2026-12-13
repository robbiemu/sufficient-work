module

public import KVReads.Halfspace.Sampling.Run

/-! Instrument the three bounded loops with bit prices. Each correspondence
result gives both the value of the executable and a bound on the work of
exactly the reached steps. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling.Meter

variable {α β : Type} {k price : ℕ}

/-- Stop at the first success. Used for both words in a slot and rounds. -/
def first (step : α → Option β × ℕ) : {k : ℕ} → (Fin k → α) → Option β × ℕ
  | 0, _ => (none, 0)
  | k+1, t =>
    let z := step (t 0)
    match z.1 with
    | some y => (some y, z.2)
    | none =>
      let tail := first step (fun i : Fin k => t i.succ)
      (tail.1, z.2 + tail.2)

theorem first_spec (step : α → Option β × ℕ) (f : α → Option β)
    (hs : ∀ x, (step x).1 = f x ∧ (step x).2 ≤ price) (t : Fin k → α) :
    (first step t).1 = firstResult f t ∧ (first step t).2 ≤ k * price := by
  induction k with
  | zero => simp [first, firstResult]
  | succ k ih =>
    obtain ⟨he, hp⟩ := hs (t 0)
    cases h : f (t 0) with
    | some x =>
      simp only [first, firstResult, he, h, true_and, Nat.succ_mul]
      omega
    | none =>
      obtain ⟨ht, hc⟩ := ih (fun i => t i.succ)
      simp only [first, firstResult, he, h, ht, true_and, Nat.succ_mul]
      omega

/-- Stop at the first missing row. Later slots use no comparisons, even
though their random bits have already been reserved. -/
def batch (step : α → Option β × ℕ) : {k : ℕ} → (Fin k → α) → Option (Fin k → β) × ℕ
  | 0, _ => (some Fin.elim0, 0)
  | k+1, t =>
    let z := step (t 0)
    match z.1 with
    | none => (none, z.2)
    | some y =>
      let tail := batch step (fun i : Fin k => t i.succ)
      (tail.1.map (Fin.cons y), z.2 + tail.2)

theorem batch_spec (step : α → Option β × ℕ) (f : α → Option β)
    (hs : ∀ x, (step x).1 = f x ∧ (step x).2 ≤ price) (t : Fin k → α) :
    (batch step t).1 = collectRows (fun i => f (t i)) ∧ (batch step t).2 ≤ k * price := by
  induction k with
  | zero => simp [batch, collectRows]
  | succ k ih =>
    obtain ⟨he, hp⟩ := hs (t 0)
    cases h : f (t 0) with
    | none =>
      simp [batch, collectRows, he, h, Nat.succ_mul]
      omega
    | some y =>
      obtain ⟨ht, hc⟩ := ih (fun i => t i.succ)
      simp only [batch, collectRows, he, h, ht, Nat.succ_mul]
      constructor
      · cases collectRows (fun i : Fin k => f (t i.succ)) <;> rfl
      · omega

/-- Descending search, charging each failed counter and the successful one. -/
def scan (step : ℕ → Option β × ℕ) : ℕ → Option (ℕ × β) × ℕ
  | 0 => (none, 0)
  | k+1 =>
    let z := step k
    match z.1 with
    | some x => (some (k, x), z.2)
    | none =>
      let tail := scan step k
      (tail.1, z.2 + tail.2)

def tests (k : ℕ) : Option (ℕ × β) → ℕ
  | none => k
  | some (i, _) => k - i

theorem scan_spec (step : ℕ → Option β × ℕ) (f : ℕ → Option β)
    (hs : ∀ i < k, (step i).1 = f i ∧ (step i).2 ≤ price) :
    (scan step k).1 = seek f k ∧ (scan step k).2 ≤ tests k (seek f k) * price := by
  induction k with
  | zero => simp [scan, seek, tests]
  | succ k ih =>
    obtain ⟨he, hp⟩ := hs k (Nat.lt_succ_self _)
    cases h : f k with
    | some x => simpa [scan, seek, he, h, tests] using hp
    | none =>
      obtain ⟨ht, hc⟩ := ih (fun i hi => hs i (Nat.lt_succ_of_lt hi))
      have hnext : tests (k+1) (seek f k) = tests k (seek f k) + 1 := by
        cases hq : seek f k with
        | none => rfl
        | some z =>
          have hi := (seek_some (i := z.1) (x := z.2) hq).1
          simp only [tests]
          omega
      simp only [scan, seek, he, h, ht, true_and, hnext, Nat.succ_mul]
      omega

end KVReads.Halfspace.Sampling.Meter
