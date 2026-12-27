module

public import CalibrationInformation.Normal.Lower.Early.FillSteps

/-! Sliding a block of consecutive sites along the BF16 levels covers the
whole interval between the initial and final baselines. The intermediate
special-row squares can move in either direction. -/

@[expose] public section

namespace CalibrationInformation.Normal.Lower.Early

/-- Integer sites from the starting point through the end of the last block.
Only forward jumps need an upper bound. -/
private theorem along_path (f : ℕ → ℤ) (L : ℤ) (n : ℕ) (step : ∀ k < n, f (k+1)-f k ≤ L)
    (z : ℤ) (lo : f 0 ≤ z) (hi : z < f n+L) :
    ∃ k ≤ n, 0 ≤ z-f k ∧ z-f k < L := by
  induction n with
  | zero => exact ⟨0, le_rfl, by omega, by omega⟩
  | succ n ih =>
    by_cases h : z < f n+L
    · obtain ⟨k,hk,h₀,h₁⟩ := ih (fun k hk ↦ step k (by omega)) h
      exact ⟨k, by omega, h₀, h₁⟩
    · have he := step n (by omega)
      exact ⟨n+1, le_rfl, by omega, by omega⟩

/-- For one column, choose a fill that leaves a nonnegative request strictly
inside the previous columns' consecutive interval. -/
theorem column_cover (t : Bool) (d : LowDigits) (s : Stage) (z : ℤ)
    (hz : 0 ≤ z) (hz' : z < (sites s.val : ℤ)+growth s) :
    ∃ x : Inputs, x.Valid (stageCol s) ∧ 0 ≤ z-ticks t d (stageCol s) x ∧
      z-ticks t d (stageCol s) x < sites s.val := by
  let L : ℤ := sites s.val
  have along (n : ℕ) (hn : n < count s) (z : ℤ)
      (lo : lossAt t d s n 0 ≤ z) (hi : z < lossAt t d s (n+1) 0+L) :
      ∃ k ≤ lastLevel s, 0 ≤ z-lossAt t d s n (level k) ∧ z-lossAt t d s n (level k) < L := by
    apply along_path (fun k ↦ lossAt t d s n (level k)) L (lastLevel s) _ z
    · exact lo
    · rwa [loss_next]
    · intro k hk
      exact (loss_step t d s hn hk).trans (by dsimp [L]; exact_mod_cast schedule_fits s)
  have covered (n : ℕ) (hn : n ≤ count s) (v : ℤ) (hv : 0 ≤ v)
      (ht : v < lossAt t d s n 0+L) :
      ∃ x : Inputs, x.Valid (stageCol s) ∧
        0 ≤ v-ticks t d (stageCol s) x ∧ v-ticks t d (stageCol s) x < L := by
    induction n generalizing v with
    | zero =>
      rw [loss_begin, zero_add] at ht
      exact ⟨zero, zero_valid _, by simpa using hv, by simpa using ht⟩
    | succ n ih =>
      by_cases h : v < lossAt t d s n 0+L
      · exact ih (by omega) v hv h
      · have hL : 0 ≤ L := Int.natCast_nonneg _
        obtain ⟨k,hk,h₀,h₁⟩ := along n (by omega) v (by omega) ht
        exact ⟨_, front_valid t s n k hk, h₀, h₁⟩
  apply covered (count s) le_rfl z hz
  have he := loss_end t d s
  dsimp [L]
  omega

end CalibrationInformation.Normal.Lower.Early
