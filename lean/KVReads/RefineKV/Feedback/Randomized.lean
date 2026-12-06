module

public import KVReads.RefineKV.Feedback.Ledger
public import Mathlib.Basic.Real.Basic
import Mathlib.Tactic

/-!
# Randomized common orders

A finite seed can index the possible decisions (one permutation and four
stopping counts). Its probability is independent of the cache. Conditioning
on any seed of positive probability, the order must be common and each
cache must pass at its own stop. Zero-weight seeds impose no obligations.
-/

@[expose] public section

open scoped BigOperators

namespace KVReads.RefineKV.Feedback

structure SeedLaw (Seed : Type*) [Fintype Seed] where
  weight : Seed → ℝ
  nonneg : ∀ s, 0 ≤ weight s
  total : ∑ s, weight s = 1

variable {Seed : Type*} [Fintype Seed]

/-- Average uniformly over the four caches, then over the independent seed. -/
noncomputable def seedMean (μ : SeedLaw Seed) (K : Seed → Fin 4 → ℕ) : ℝ :=
  ∑ s, μ.weight s * (mean (K s) : ℝ)

theorem seedMean_const (μ : SeedLaw Seed) (K : Fin 4 → ℕ) :
    seedMean μ (fun _ => K) = (mean K : ℝ) := by
  rw [seedMean, ← Finset.sum_mul, μ.total, one_mul]

private theorem seedMean_lower (μ : SeedLaw Seed) (K : Seed → Fin 4 → ℕ) (b : ℚ)
    (h : ∀ s, 0 < μ.weight s → b ≤ mean (K s)) : (b : ℝ) ≤ seedMean μ K := by
  calc
    (b : ℝ) = ∑ s, μ.weight s * (b : ℝ) := by rw [← Finset.sum_mul, μ.total, one_mul]
    _ ≤ seedMean μ K := by
      apply Finset.sum_le_sum
      intro s _
      rcases (μ.nonneg s).eq_or_lt with hz | hp
      · simp [← hz]
      · exact mul_le_mul_of_nonneg_left (Rat.cast_le.mpr (h s hp)) hp.le

/-- Every-page stopping, charging the common order for raw prompt pages only. -/
theorem randomized_lower (μ : SeedLaw Seed) (order : Seed → PageOrder) (K : Seed → Fin 4 → ℕ)
    (h : ∀ s, 0 < μ.weight s → ∀ w, enough w (openingPrefix (order s) (K s w))) :
    797 / 2 ≤ seedMean μ K ∧
    (refreshBytes 320 : ℝ) + 159920 ≤ seedMean μ (fun s => rawBytes ∘ K s) := by
  constructor
  · simpa using seedMean_lower μ K (797 / 2)
      (fun s hp => fixed_mean_lower (order s) (K s) (h s hp))
  · simpa using seedMean_lower μ (fun s => rawBytes ∘ K s) (refreshBytes 320 + 159920)
      (fun s hp => raw_margin (order s) (K s) (h s hp))

/-- Grid stopping, with the full matched ledger for both readers. -/
theorem randomized_grid_lower (μ : SeedLaw Seed) (order : Seed → PageOrder)
    (K : Seed → Fin 4 → ℕ)
    (h : ∀ s, 0 < μ.weight s → ∀ w, enough w (openingPrefix (order s) (K s w)))
    (hg : ∀ s, 0 < μ.weight s → ∀ w, onGrid (K s w)) :
    408 ≤ seedMean μ K ∧
    (refreshBytes 320 : ℝ) + 1351384 ≤ seedMean μ (fun s => fixedBytes ∘ K s) := by
  constructor
  · simpa using seedMean_lower μ K 408
      (fun s hp => fixed_grid_mean_lower (order s) (K s) (h s hp) (hg s hp))
  · simpa using seedMean_lower μ (fun s => fixedBytes ∘ K s) (refreshBytes 320 + 1351384)
      (fun s hp => matched_margin (order s) (K s) (h s hp) (hg s hp))

/-- Using `serveInTurn` at every seed attains all four bounds. -/
theorem randomized_attained (μ : SeedLaw Seed) :
    seedMean μ (fun _ => firstPass) = 797 / 2 ∧
    seedMean μ (fun _ => gridPass) = 408 ∧
    seedMean μ (fun _ => rawBytes ∘ firstPass) = (refreshBytes 320 : ℝ) + 159920 ∧
    seedMean μ (fun _ => fixedBytes ∘ gridPass) = (refreshBytes 320 : ℝ) + 1351384 := by
  simp [seedMean_const, firstPass_mean, gridPass_mean, ← raw_margin_attained,
    ← matched_margin_attained]

end KVReads.RefineKV.Feedback
