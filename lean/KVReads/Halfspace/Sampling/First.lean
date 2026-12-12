module

public import KVReads.Halfspace.Sampling.Law

/-! Bounded repetition. The same first-success loop is used both for drawing
one row and for trying independent whole samples. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

variable {α β : Type} {k : ℕ}

/-- Accept the first successful result, or fail at the end of the finite tape. -/
def firstResult (f : α → Option β) : {k : ℕ} → (Fin k → α) → Option β
  | 0, _ => none
  | k+1, t =>
    match f (t 0) with
    | some y => some y
    | none => firstResult f (fun i : Fin k => t i.succ)

theorem firstResult_none_iff (f : α → Option β) (t : Fin k → α) :
    firstResult f t = none ↔ ∀ i, f (t i) = none := by
  induction k with
  | zero => simp [firstResult]
  | succ k ih =>
    rw [Fin.forall_fin_succ]
    cases h : f (t 0) <;> simp [firstResult, h, ih]

theorem firstResult_some {f : α → Option β} {t : Fin k → α} {y : β}
    (h : firstResult f t = some y) : ∃ i, f (t i) = some y := by
  induction k with
  | zero => simp [firstResult] at h
  | succ k ih =>
    cases h₀ : f (t 0) with
    | some z =>
      simp [firstResult, h₀] at h
      exact ⟨0, by rw [h₀, h]⟩
    | none =>
      simp only [firstResult, h₀] at h
      obtain ⟨i, hi⟩ := ih h
      exact ⟨i.succ, hi⟩

theorem firstResult_fail (f : α → Option β) (k : ℕ) :
    chance (fun t : Fin k → α => firstResult f t = none) = chance (fun x => f x = none)^k := by
  simp_rw [firstResult_none_iff]
  rw [chance_all (fun x => f x = none), Fintype.card_fin]

/-- For a specified output, separate a hit at the first draw from the case of
a rejected first draw followed by a later hit. -/
private theorem firstResult_succ [Fintype α] [Nonempty α] (f : α → Option β) (y : β) (k : ℕ) :
    chance (fun t : Fin (k+1) → α => firstResult f t = some y) =
      chance (fun x => f x = some y) +
      chance (fun x => f x = none) * chance (fun t : Fin k → α => firstResult f t = some y) := by
  classical
  let e := Fin.consEquiv (n := k) (fun _ => α)
  rw [chance_equiv e.symm, chance_prod]
  have h (a : α) :
      chance (fun t : Fin k → α => firstResult f (e (a, t)) = some y) =
        (if f a = some y then (1:ℝ) else 0) +
        (if f a = none then (1:ℝ) else 0) * chance (fun t : Fin k → α => firstResult f t = some y) := by
    cases ha : f a with
    | none => simp [firstResult, e, ha]
    | some z =>
      by_cases hz : z = y
      · simp [firstResult, e, ha, hz, chance_true]
      · simp [firstResult, e, ha, hz, chance_false]
  simp only [Equiv.symm_symm, h, Finset.expect_add_distrib, ← Finset.expect_mul, ← chance_eq_expect]

/-- Rejecting out-of-range outcomes preserves equality of the success masses. -/
theorem firstResult_uniform [Fintype α] [Nonempty α] (f : α → Option β) (k : ℕ) (x y : β)
    (h : chance (fun a => f a = some x) = chance (fun a => f a = some y)) :
    chance (fun t : Fin k → α => firstResult f t = some x) =
      chance (fun t : Fin k → α => firstResult f t = some y) := by
  induction k with
  | zero => simp [firstResult]
  | succ k ih => rw [firstResult_succ, firstResult_succ, ih, h]

end KVReads.Halfspace.Sampling
