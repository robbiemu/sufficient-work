module

public import KVReads.Halfspace.Sampling.Cells

/-! A completed round has exactly the product law of independent uniform
row indices. Incomplete rounds return no sample. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

variable {m s : ℕ} {α : Type}

def collectRows : {k : ℕ} → (Fin k → Option α) → Option (Fin k → α)
  | 0, _ => some Fin.elim0
  | k+1, f => do
    let x ← f 0
    let xs ← collectRows (fun i : Fin k => f i.succ)
    pure (Fin.cons x xs)

private theorem collectRows_some {k : ℕ} (f : Fin k → Option α) (x : Fin k → α) :
    collectRows f = some x ↔ ∀ i, f i = some (x i) := by
  induction k with
  | zero => simp [collectRows, Subsingleton.elim (Fin.elim0 : Fin 0 → α) x]
  | succ k ih =>
    constructor
    · intro h
      cases h₀ : f 0 with
      | none => simp [collectRows, h₀] at h
      | some a =>
        cases ht : collectRows (fun i : Fin k => f i.succ) with
        | none => simp [collectRows, h₀, ht] at h
        | some v =>
          simp [collectRows, h₀, ht] at h
          subst x
          rw [Fin.forall_fin_succ]
          simpa [h₀] using (ih _ _).mp ht
    · intro h
      have ht : collectRows (fun i : Fin k => f i.succ) = some (Fin.tail x) :=
        (ih _ _).mpr (fun i => h i.succ)
      simp [collectRows, h 0, ht]

/-- No partially filled candidate reaches the pair test. -/
def candidate (t : RoundTape m s) : Option (Draw m s) :=
  collectRows (fun i => row m (t i))

theorem candidate_some (t : RoundTape m s) (ω : Draw m s) :
    candidate t = some ω ↔ ∀ i, row m (t i) = some (ω i) :=
  collectRows_some _ _

theorem candidate_complete (t : RoundTape m s) :
    candidate t ≠ none ↔ ∀ i, row m (t i) ≠ none := by
  simp_rw [Option.ne_none_iff_isSome, Option.isSome_iff_exists, candidate_some]
  constructor
  · rintro ⟨x, hx⟩ i
    exact ⟨x i, hx i⟩
  · intro h
    choose x hx using h
    exact ⟨x, hx⟩

theorem chance_complete (hm : 0 < m) (hs : s ≤ sampleSize) :
    1/2 ≤ chance (fun t : RoundTape m s => candidate t ≠ none) := by
  simp_rw [candidate_complete]
  rw [chance_all (fun u => row m u ≠ none), Fintype.card_fin,
    chance_not (fun u => row m u = none)]
  have hsmall : (s:ℝ) * (1/2:ℝ)^28 ≤ 1/2 := by
    have h : (s:ℝ) ≤ 2^27 := by exact_mod_cast hs
    linarith only [h]
  calc
    1/2 ≤ 1 + (s:ℝ) * (-(1/2:ℝ)^28) := by linarith
    _ ≤ (1 + -(1/2:ℝ)^28)^s := one_add_mul_le_pow (by norm_num) _
    _ ≤ _ := pow_le_pow_left₀ (by norm_num) (by linarith only [chance_row_fail hm]) _

/-- Uniformity on completion, stated without division by an event
probability. It applies to every predicate of the full sample. -/
theorem chance_candidate_event (hm : 0 < m) (P : Draw m s → Prop) :
    chance (fun t => ∃ ω, candidate t = some ω ∧ P ω) =
      chance (fun t : RoundTape m s => candidate t ≠ none) * chance P := by
  classical
  let i₀ : Fin m := ⟨0, hm⟩
  have : Nonempty (Fin m) := ⟨i₀⟩
  let q := chance (fun u => row m u = some i₀)
  have hω (ω : Draw m s) : chance (fun t => candidate t = some ω) = q^s := by
    simp_rw [candidate_some]
    rw [chance_rect (fun i u => row m u = some (ω i))]
    have he (i) : chance (fun u => row m u = some (ω i)) = q := chance_row_uniform _ _
    simp_rw [he]
    simp
  have hfull : chance (fun t : RoundTape m s => candidate t ≠ none) =
      Fintype.card (Draw m s) * q^s := by
    refine chance_partition _ (fun ω t => candidate t = some ω) ?_ ?_ hω
    · intro t; rw [Option.ne_none_iff_isSome, Option.isSome_iff_exists]
    · exact fun _ _ _ ha hb => Option.some.inj (ha.symm.trans hb)
  have hP : chance (fun t => ∃ ω, candidate t = some ω ∧ P ω) =
      Fintype.card {ω // P ω} * q^s := by
    refine chance_partition _ (fun ω : {ω // P ω} => fun t => candidate t = some ω.val)
      ?_ ?_ (fun ω => hω ω.val)
    · intro t
      exact ⟨by rintro ⟨ω, he, hp⟩; exact ⟨⟨ω, hp⟩, he⟩,
        by rintro ⟨ω, he⟩; exact ⟨ω.val, he, ω.property⟩⟩
    · exact fun _ _ _ ha hb => Subtype.ext (Option.some.inj (ha.symm.trans hb))
  rw [hP, hfull, chance, Nat.card_eq_fintype_card, Nat.card_eq_fintype_card]
  have hcard : 0 < (Fintype.card (Draw m s):ℝ) := by exact_mod_cast Fintype.card_pos
  field_simp

/-- Return a completed candidate only after the writer check accepts it. -/
def attempt (check : Draw m s → Bool) (t : RoundTape m s) : Option (Draw m s) :=
  (candidate t).filter check

theorem attempt_some (check : Draw m s → Bool) (t : RoundTape m s) (ω : Draw m s) :
    attempt check t = some ω ↔ candidate t = some ω ∧ check ω = true := by
  simp [attempt]

theorem chance_attempt_fail (hm : 0 < m) (hs : s ≤ sampleSize) (check : Draw m s → Bool)
    (hcheck : chance (fun ω => check ω = false) ≤ 1/2) :
    chance (fun t => attempt check t = none) ≤ 3/4 := by
  have : Nonempty (Fin m) := ⟨⟨0, hm⟩⟩
  have hpass : 1/2 ≤ chance (fun ω => check ω = true) := by
    have h := chance_not (fun ω => check ω = false)
    simp only [Bool.not_eq_false] at h
    linarith
  have hgood : chance (fun t => attempt check t ≠ none) =
      chance (fun t : RoundTape m s => candidate t ≠ none) * chance (fun ω => check ω = true) := by
    refine (chance_congr ?_).trans (chance_candidate_event hm (fun ω => check ω = true))
    intro t
    simp_rw [Option.ne_none_iff_isSome, Option.isSome_iff_exists, attempt_some]
  rw [chance_not] at hgood
  have h := mul_le_mul (chance_complete hm hs) hpass (by norm_num) (chance_nonneg _)
  linarith only [h, hgood]

private theorem cap_bound (hm : 0 < m) (s : ℕ) :
    (3/4:ℝ)^roundCap m s ≤ 1 / (m:ℝ)^(s+1) := by
  rw [roundCap, Nat.mul_assoc, pow_mul]
  calc
    _ ≤ (1/2:ℝ)^((s+1) * Nat.clog 2 m) := pow_le_pow_left₀ (by norm_num) (by norm_num) _
    _ = 1 / ((2:ℝ)^Nat.clog 2 m)^(s+1) := by
      rw [Nat.mul_comm, pow_mul, div_pow, one_pow, div_pow, one_pow]
    _ ≤ _ := by
      have hw : (m:ℝ) ≤ 2^Nat.clog 2 m := by exact_mod_cast Nat.le_pow_clog (by decide) m
      exact one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ (by positivity) hw _)

/-- Probability of reaching exhaustive fallback on independent whole rounds. -/
theorem chance_all_fail (hm : 0 < m) (hs : s ≤ sampleSize) (check : Draw m s → Bool)
    (hcheck : chance (fun ω => check ω = false) ≤ 1/2) :
    chance (fun t : Tape m s => firstResult (attempt check) t = none) ≤ 1 / (m:ℝ)^(s+1) := by
  rw [firstResult_fail]
  exact (pow_le_pow_left₀ (chance_nonneg _) (chance_attempt_fail hm hs check hcheck) _).trans
    (cap_bound hm s)

end KVReads.Halfspace.Sampling
