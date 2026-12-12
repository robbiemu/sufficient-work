module

public import KVReads.Halfspace.Sampling.Search

/-! The writer uses the first accepted whole round. Exhaustive fallback is
reachable on an unlucky tape and also when m=1, which reserves no random bits. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

variable {m s : ℕ}

structure Receipt (m s : ℕ) where
  sample : Draw m s
  fallback : Bool
  fallbackTests : ℕ

/-- The last branch makes this function total for arbitrary predicates.
For the geometric check, existence excludes it on every possible tape. -/
def run (hm : 0 < m) (check : Draw m s → Bool) (t : Tape m s) : Receipt m s :=
  match trials check t with
  | some ω => ⟨ω, false, 0⟩
  | none =>
    match seek (tryTuple hm check) (m^s) with
    | some (i, ω) => ⟨ω, true, m^s - i⟩
    | none => ⟨fun _ => ⟨0, hm⟩, true, m^s⟩

/-- The per-round reservation includes all proposed slots, the sampling
arithmetic and one check. The per-tuple price includes decoding the counter
and testing the sample. Every reserved bit is charged even on early exit. -/
def bill (attemptPrice tuplePrice : ℕ) (r : Receipt m s) : ℕ :=
  bitBudget m s + roundCap m s * attemptPrice + r.fallbackTests * tuplePrice

theorem run_passes (hm : 0 < m) (check : Draw m s → Bool) (h : ∃ ω, check ω = true)
    (t : Tape m s) : check (run hm check t).sample = true := by
  cases hround : firstResult (attempt check) t with
  | some ω =>
    obtain ⟨i, hi⟩ := firstResult_some hround
    simp only [run, trials_eq, hround]
    exact ((attempt_some _ _ _).mp hi).2
  | none =>
    obtain ⟨i, ω, he⟩ := seek_finds hm check h
    simp only [run, trials_eq, hround, he]
    exact ((tryTuple_some _ _ _ _).mp (seek_some he).2.1).2

theorem run_fallback_iff (hm : 0 < m) (check : Draw m s → Bool) (t : Tape m s) :
    (run hm check t).fallback = true ↔ firstResult (attempt check) t = none := by
  unfold run
  rw [trials_eq]
  split <;> simp_all
  split <;> rfl

theorem fallback_tests_le (hm : 0 < m) (check : Draw m s → Bool) (t : Tape m s) :
    (run hm check t).fallbackTests ≤ if (run hm check t).fallback then m^s else 0 := by
  unfold run
  split
  · simp
  · split <;> simp

/-- The fallback stops at the largest passing counter. This identifies
exactly the checked suffix and the number of paid tuple tests. -/
theorem fallback_spec (hm : 0 < m) (check : Draw m s → Bool) (h : ∃ ω, check ω = true)
    (t : Tape m s) (hf : (run hm check t).fallback = true) :
    ∃ i < m^s, (run hm check t).sample = tuple hm s i ∧
      (run hm check t).fallbackTests = m^s - i ∧ check (tuple hm s i) = true ∧
      ∀ j, i < j → j < m^s → check (tuple hm s j) = false := by
  obtain ⟨i, ω, he⟩ := seek_finds hm check h
  obtain ⟨hi, hg, hj⟩ := seek_some he
  obtain ⟨ht, hp⟩ := (tryTuple_some _ _ _ _).mp hg
  have hnone := (run_fallback_iff _ _ _).mp hf
  simp only [run, trials_eq, hnone, he]
  refine ⟨i, hi, ht.symm, rfl, ht.symm ▸ hp, fun j hij hjm => ?_⟩
  by_contra! hfail
  have hsome := (tryTuple_some hm check j (tuple hm s j)).mpr ⟨rfl, by simpa using hfail⟩
  rw [hj j hij hjm] at hsome
  contradiction

end KVReads.Halfspace.Sampling
