module

public import WalshSigns.LowerBound.Matching

/-! The bank consists of unit-magnitude signs on its support and zeros elsewhere.
Normalizing a row gives the paper's magnitude `1 / √a` at each of its `a` points. -/

namespace WalshSigns.LowerBound

@[expose] public section

noncomputable section

def bankRow {k : ℕ} (S : Finset (Bits k)) (w : ↥(S \ frame k) → ZMod 2)
    (j : Bits k) : ℝ :=
  if j ∈ S then bitSign (extendAssignment (S \ frame k) w j) else 0

theorem bankRow_energy {k : ℕ} (S : Finset (Bits k)) (w : ↥(S \ frame k) → ZMod 2) :
    energy (bankRow S w) = (S.card : ℝ) := by
  unfold energy
  calc
    _ = ∑ j : Bits k, if j ∈ S then (1 : ℝ) else 0 := by
      apply Finset.sum_congr rfl
      intro j _
      by_cases h : j ∈ S
      · simp only [bankRow, ite_eq_left h, bitSign_sq]
      · simp [bankRow, h]
    _ = S.card := by simp

/-- At the matching frequency the `a` normalized summands have the same sign,
so their sum has absolute value `a / √a = √a`. -/
theorem matched_peak {k : ℕ} (S : Finset (Bits k)) (s : Bits k → ZMod 2) :
    |signedWalsh s (normalizedRow (bankRow S (residual S s))) (matchingFrequency s)| =
      Real.sqrt (S.card : ℝ) := by
  have hterm (j : Bits k) (hj : j ∈ S) :
      character (matchingFrequency s) j * bitSign (s j) * bankRow S (residual S s) j =
      bitSign (s 0) := by
    rw [bankRow, ite_eq_left hj, character, ← bitSign_add, ← bitSign_add, matches_support S s hj]
  have hsum :
      signedWalsh s (normalizedRow (bankRow S (residual S s))) (matchingFrequency s) =
        bitSign (s 0) * Real.sqrt (S.card : ℝ) := by
    unfold signedWalsh
    calc
      _ = ∑ j : Bits k, if j ∈ S then bitSign (s 0) / Real.sqrt (S.card : ℝ) else 0 := by
        apply Finset.sum_congr rfl
        intro j _
        rw [normalizedRow, bankRow_energy]
        by_cases hj : j ∈ S
        · rw [ite_eq_left hj, ← mul_div_assoc, hterm j hj]
        · simp [bankRow, hj]
      _ = (S.card : ℝ) * (bitSign (s 0) / Real.sqrt S.card) := by simp
      _ = bitSign (s 0) * Real.sqrt S.card := by rw [mul_div_left_comm, Real.div_sqrt]
  rw [hsum, abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
  have hs : |bitSign (s 0)| = 1 := by
    unfold bitSign
    split <;> simp
  rw [hs, one_mul]

end

end

end WalshSigns.LowerBound
