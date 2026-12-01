module

public import WalshSigns.Cost
public import WalshSigns.Space.Run

/-! The main Walsh result in paper order. -/

@[expose] public section

open scoped BigOperators

namespace WalshSigns

variable {m : ℕ}

/-- The potential after the complete run, normalized row by row. -/
theorem runWalshWith_moment_le (temperature : ℝ) (k : ℕ) (α : Fin m → ℝ)
    (x : Fin m → Bits k → ℝ) (hα : ∀ i, 0 ≤ α i) :
    (∑ i : Fin m, α i * avg (fun t => Real.cosh (temperature *
      signedWalsh (runWalshWith temperature k α x).mask (normalizedRow (x i)) t))) ≤
      (∑ i, α i) * Real.exp (temperature ^ 2 / 2) := by
  rw [WalshRun.mask, runWalshWith_selected]
  calc
    _ ≤ ∑ i : Fin m, α i * ∏ j, Real.cosh (temperature * normalizedRow (x i) j) :=
      select_moment_le temperature k α (fun i => normalizedRow (x i))
    _ ≤ ∑ i : Fin m, α i * Real.exp (temperature ^ 2 / 2) := by
      apply Finset.sum_le_sum
      intro i _
      exact mul_le_mul_of_nonneg_left
        (prod_cosh_le_of_energy_le_one temperature (normalizedRow (x i)) (energy_normalizedRow_le_one (x i)))
        (hα i)
    _ = _ := (Finset.sum_mul ..).symm

theorem runWalsh_peak_le (k : ℕ) (x : Fin m → Bits k → ℝ) (i : Fin m) :
    rowPeak (signedWalsh (runWalsh k x).mask (normalizedRow (x i))) ≤
      min (Real.sqrt (2 ^ k : ℝ)) (crestTemperature m (2 ^ k)) := by
  let z (i : Fin m) := signedWalsh (runWalsh k x).mask (normalizedRow (x i))
  have hMoment : (∑ i : Fin m, avg (fun t => Real.cosh (crestTemperature m (2 ^ k) * z i t))) ≤
      (m : ℝ) * Real.exp (crestTemperature m (2 ^ k) ^ 2 / 2) := by
    have h := runWalshWith_moment_le (crestTemperature m (2 ^ k)) k (fun _ => 1) x (fun _ => zero_le_one)
    change (∑ i : Fin m, 1 * avg (fun t => Real.cosh (crestTemperature m (2 ^ k) * z i t))) ≤
      (∑ _ : Fin m, (1 : ℝ)) * Real.exp (crestTemperature m (2 ^ k) ^ 2 / 2) at h
    simpa using h
  have hEnergy : energy (z i) ≤ (2 ^ k : ℝ) := by
    dsimp only [z]
    rw [energy_signedWalsh]
    exact mul_le_of_le_one_right (pow_nonneg (by norm_num) _) (energy_normalizedRow_le_one (x i))
  refine (rowPeak_le_iff _ _).mpr (fun t => le_min (abs_le_sqrt_of_sum_sq_le (z i) _ hEnergy t) ?_)
  have h := abs_le_crestTemperature_of_moment z
  exact h (by simpa only [Fintype.card_fin, cardBits] using hMoment) i t |>.trans_eq
    (by rw [Fintype.card_fin, cardBits])

/-- A single deterministic run returns the shared bit mask and the signed transforms
of the original rows, gives the simultaneous crest bound, and meets the real-operation
and working-slot bounds. Here the width is `2^k`. -/
theorem sharedWalshSigns (k m : ℕ) (hm : 0 < m) (x : Fin m → Bits k → ℝ) :
    let out := runWalsh k x
    (∀ i, rowPeak (signedWalsh out.mask (normalizedRow (x i))) ≤
        min (Real.sqrt (2 ^ k : ℝ)) (crestTemperature m (2 ^ k))) ∧
      (∀ i t, out.output i t = normalizedWalsh out.mask (x i) t) ∧
      out.work ≤ 35 * m * 2 ^ k * (k + 1) ∧
      Space.runWalshSlots k x ≤ 452 * m * 2 ^ k := by
  exact ⟨runWalsh_peak_le k x, runWalshWith_output _ k _ x,
    runWalsh_work_le hm k x, Space.runWalshSlots_le hm k x⟩

end WalshSigns
