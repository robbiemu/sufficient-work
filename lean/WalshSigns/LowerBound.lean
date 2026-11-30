module

public import WalshSigns.LowerBound.Rows

/-! The matching bank in the worst-case lower bound for deterministic Walsh signs. -/

namespace WalshSigns

public section

open LowerBound

/-- For every positive bank size, some bank forces every shared mask to have
a normalized Walsh coefficient at least `√(min (2^k) (k+1+⌊log₂ m⌋))`. -/
theorem worstCaseLowerBound (k m : ℕ) (hm : 0 < m) :
    ∃ x : Fin m → Bits k → ℝ, ∀ s : Bits k → ZMod 2, ∃ (i : Fin m) (t : Bits k),
      Real.sqrt ((min (2 ^ k) (k + 1 + Nat.log 2 m) : ℕ) : ℝ) ≤
        |signedWalsh s (normalizedRow (x i)) t| := by
  obtain ⟨S, _, hsize, hfree⟩ := exists_support k m
  obtain ⟨enumerate, henum⟩ := enumerate_assignments hm (S \ frame k) hfree
  refine ⟨fun i => bankRow S (enumerate i), ?_⟩
  intro s
  obtain ⟨i, hi⟩ := henum (residual S s)
  refine ⟨i, matchingFrequency s, ?_⟩
  simp only [hi, matched_peak, hsize, le_refl]

end

end WalshSigns
