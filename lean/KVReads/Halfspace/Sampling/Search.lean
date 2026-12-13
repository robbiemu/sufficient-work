module

public import KVReads.Halfspace.Sampling.Cursor

/-! Deterministic fallback. Descend through the m^s base-m counters, stopping
at the first accepted tuple. No list of all tuples is allocated. -/

@[expose] public section

namespace KVReads.Halfspace.Sampling

variable {m s : ℕ} {α : Type}

/-- Low digit first. With m=1 the sole counter encodes the unique tuple. -/
def tuple (hm : 0 < m) : (s : ℕ) → ℕ → Draw m s
  | 0, _ => Fin.elim0
  | s+1, i => Fin.cons ⟨i % m, Nat.mod_lt _ hm⟩ (tuple hm s (i/m))

theorem tuple_surjective (hm : 0 < m) (ω : Draw m s) :
    ∃ i < m^s, tuple hm s i = ω := by
  induction s with
  | zero => exact ⟨0, by simp, Subsingleton.elim _ _⟩
  | succ s ih =>
    obtain ⟨q, hq, he⟩ := ih (Fin.tail ω)
    let j := (ω 0).val
    have hj : j < m := (ω 0).isLt
    refine ⟨j + m*q, ?_, ?_⟩
    · calc
        _ < m * (q+1) := by rw [Nat.mul_succ]; omega
        _ ≤ m * m^s := Nat.mul_le_mul_left _ hq
        _ = m^(s+1) := (pow_succ' _ _).symm
    · rw [tuple, Nat.add_mul_div_left _ _ hm, Nat.div_eq_of_lt hj, zero_add, he]
      have h0 : (⟨(j + m*q) % m, Nat.mod_lt _ hm⟩ : Fin m) = ω 0 := by
        apply Fin.ext
        exact (Nat.add_mul_mod_self_left _ _ _).trans (Nat.mod_eq_of_lt hj)
      rw [h0, Fin.cons_self_tail]

/-- Every counter and each quotient in the base-m decoder fits s input
words. The exclusive upper limit m^s may need one more bit. -/
theorem tuple_width (m s : ℕ) : m^s ≤ 2^(Nat.clog 2 m * s) := by
  rw [pow_mul]
  exact Nat.pow_le_pow_left (Nat.le_pow_clog (by decide) m) _

/-- Tail-recursive streaming search. The returned index also records how
many tests the loop performed. -/
def seek (f : ℕ → Option α) : ℕ → Option (ℕ × α)
  | 0 => none
  | k+1 =>
    match f k with
    | some x => some (k, x)
    | none => seek f k

theorem seek_none (f : ℕ → Option α) (k : ℕ) :
    seek f k = none ↔ ∀ i < k, f i = none := by
  induction k with
  | zero => simp [seek]
  | succ k ih =>
    rw [Nat.forall_lt_succ_right]
    cases h : f k <;> simp [seek, h, ih]

theorem seek_some {f : ℕ → Option α} {k i : ℕ} {x : α} (h : seek f k = some (i, x)) :
    i < k ∧ f i = some x ∧ ∀ j, i < j → j < k → f j = none := by
  induction k with
  | zero => simp [seek] at h
  | succ k ih =>
    cases h₀ : f k with
    | some y =>
      simp [seek, h₀] at h
      obtain ⟨rfl, rfl⟩ := h
      exact ⟨by omega, h₀, by intros; omega⟩
    | none =>
      simp only [seek, h₀] at h
      obtain ⟨hi, hf, hj⟩ := ih h
      refine ⟨by omega, hf, fun j hij hjk => ?_⟩
      by_cases he : j = k
      · exact he.symm ▸ h₀
      · exact hj j hij (by omega)

/-- Materialize a fallback counter in one low-digit-first pass. Each slot
performs one remainder and one quotient. Later coordinate accesses merely
index the array, including repeated accesses to the same slot. -/
def pushDigits (hm : 0 < m) : ℕ → ℕ → Array (Fin m) → Array (Fin m)
  | 0, _, a => a
  | k+1, i, a => pushDigits hm k (i/m) (a.push ⟨i % m, Nat.mod_lt _ hm⟩)

theorem pushDigits_eq (hm : 0 < m) (k i : ℕ) (a : Array (Fin m)) :
    (pushDigits hm k i a).toList = a.toList ++ List.ofFn (tuple hm k i) := by
  induction k generalizing i a with
  | zero => simp [pushDigits]
  | succ k ih =>
    simp only [pushDigits, ih, Array.toList_push, List.append_assoc, List.singleton_append]
    rw [List.ofFn_succ, tuple]
    simp only [Fin.cons_zero, Fin.cons_succ]

@[noinline] def unpack (hm : 0 < m) (s i : ℕ) : Vector (Fin m) s :=
  ⟨pushDigits hm s i #[], by rw [← Array.length_toList, pushDigits_eq]; simp⟩

theorem unpack_eq (hm : 0 < m) (s i : ℕ) :
    (fun j : Fin s => (unpack hm s i)[j]) = tuple hm s i := by
  funext j
  have h : (unpack hm s i).toList = List.ofFn (tuple hm s i) := by
    simp [unpack, pushDigits_eq]
  simpa using congrArg (fun l => l[j.val]?) h

/-- A failed pair check contributes no sample. -/
def tryTuple (hm : 0 < m) (check : Draw m s → Bool) (i : ℕ) : Option (Draw m s) :=
  let digits := unpack hm s i
  let ω := fun j : Fin s => digits[j]
  if check ω then some ω else none

theorem tryTuple_some (hm : 0 < m) (check : Draw m s → Bool) (i : ℕ) (ω : Draw m s) :
    tryTuple hm check i = some ω ↔ tuple hm s i = ω ∧ check ω = true := by
  simp only [tryTuple, unpack_eq]
  split <;> simp_all <;> rintro rfl <;> assumption

theorem seek_finds (hm : 0 < m) (check : Draw m s → Bool) (h : ∃ ω, check ω = true) :
    ∃ i ω, seek (tryTuple hm check) (m^s) = some (i, ω) := by
  obtain ⟨x, hx⟩ := h
  obtain ⟨i, hi, he⟩ := tuple_surjective hm x
  cases hs : seek (tryTuple hm check) (m^s) with
  | some v => exact ⟨v.1, v.2, rfl⟩
  | none =>
    have hn := (seek_none _ _).mp hs i hi
    rw [(tryTuple_some hm check i x).mpr ⟨he, hx⟩] at hn
    contradiction

end KVReads.Halfspace.Sampling
