module

public import WalshSigns.Quantization
public import WalshSigns.Theorem

/-! Weighted crest and reconstruction guarantees for the returned mask. -/

@[expose] public section

open scoped BigOperators

namespace WalshSigns

variable {m : ℕ}

theorem runWalshWith_weightedPeak_le (k : ℕ) (p : Fin m → ℝ) (x : Fin m → Bits k → ℝ)
    (hp : ∀ i, 0 ≤ p i) (hsum : ∑ i, p i = 1) :
    let out := runWalshWith (crestTemperature 1 (2 ^ k)) k p x
    ∑ i, p i * rowPeak (signedWalsh out.mask (normalizedRow (x i))) ^ 2 ≤
      2 * Real.log (2 * (2 : ℝ) ^ k) := by
  let temperature := crestTemperature 1 (2 ^ k)
  let out := runWalshWith temperature k p x
  have h := runWalshWith_moment_le temperature k p x hp
  rw [hsum, one_mul] at h
  simpa only [cardBits, Nat.cast_pow, Nat.cast_ofNat] using
    weighted_rowPeak_sq_le_of_moment (fun i => signedWalsh out.mask (normalizedRow (x i))) p hp hsum
      (by simpa only [cardBits] using h)

noncomputable def energyWeight (k : ℕ) (x : Fin m → Bits k → ℝ) (i : Fin m) : ℝ :=
  energy (x i) / ∑ r, energy (x r)

theorem runWalshWith_absmaxBank_le (k q : ℕ) (hq : 0 < q) (x : Fin m → Bits k → ℝ)
    (hEnergy : 0 < ∑ i, energy (x i)) :
    let out := runWalshWith (crestTemperature 1 (2 ^ k)) k (energyWeight k x) x
    (∑ i, energy (fun t => absmaxRound q (out.output i) t - out.output i t)) / (∑ i, energy (x i)) ≤
      min 1 (((2 : ℝ) ^ k - 1) * (2 * Real.log (2 * (2 : ℝ) ^ k)) /
        (4 * (2 : ℝ) ^ k * (q : ℝ) ^ 2)) := by
  let p := energyWeight k x
  let temperature := crestTemperature 1 (2 ^ k)
  let out := runWalshWith temperature k p x
  have hp (i : Fin m) : 0 ≤ p i := div_nonneg (energy_nonneg _) hEnergy.le
  have hsum : ∑ i, p i = 1 := by
    simpa only [p, energyWeight, div_eq_mul_inv, Finset.sum_mul] using div_self hEnergy.ne'
  have h := runWalshWith_moment_le temperature k p x hp
  rw [hsum, one_mul] at h
  have hOutput (i : Fin m) : out.output i = normalizedWalsh out.mask (x i) :=
    funext (runWalshWith_output temperature k p x i)
  change (∑ i, energy (fun t => absmaxRound q (out.output i) t - out.output i t)) /
    (∑ i, energy (x i)) ≤ _
  simp_rw [hOutput]
  exact absmax_walsh_bank_relative_error_le q hq out.mask x hEnergy h

end WalshSigns
