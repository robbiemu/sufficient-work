module

public import WalshSigns.Moments.FiniteUniform
import Mathlib.Analysis.SpecificLimits.Normed
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-! # First success in independent uniform trials

Each event is counted on its actual finite space of draw sequences. The mass
and expectation sums below account for arbitrarily many independent retries.
-/

public section

namespace WalshSigns

variable {Ω : Type*} [Fintype Ω] [Nonempty Ω]

/-- Exactly `n` failed draws before a successful draw. -/
@[expose] def firstPassOn (A : Set Ω) (n : ℕ) : Set (Fin (n + 1) → Ω) :=
  {s | (∀ j : Fin n, s j.castSucc ∉ A) ∧ s (Fin.last n) ∈ A}

theorem uniformProbability_firstPassOn (A : Set Ω) (n : ℕ) :
    uniformProbability (firstPassOn A n) = (1 - uniformProbability A) ^ n * uniformProbability A := by
  let events : Fin (n + 1) → Set Ω := Fin.lastCases A fun _ => Aᶜ
  have h : firstPassOn A n = {s | ∀ j, s j ∈ events j} := by
    ext s
    constructor
    · rintro ⟨hprev, hlast⟩ i
      refine Fin.lastCases ?_ (fun j => ?_) i
      · simpa [events] using hlast
      · simpa [events] using hprev j
    · intro hs
      exact ⟨fun j => by simpa [events] using hs j.castSucc,
        by simpa [events] using hs (Fin.last n)⟩
  rw [h, uniformProbability_forall_coordinates events, Fin.prod_univ_castSucc]
  simp [events, uniformProbability_compl]

/-- Independent retries eventually pass with total probability one. -/
theorem firstPassOn_total_mass (A : Set Ω) (hp : 0 < uniformProbability A) :
    HasSum (fun n => uniformProbability (firstPassOn A n)) 1 := by
  let p := uniformProbability A
  let r := 1 - p
  have hr : 0 ≤ r := sub_nonneg.mpr (uniformProbability_le_one A)
  have hr' : r < 1 := sub_lt_self _ hp
  have hsub : 1 - r = p := by dsimp [r]; ring
  have hp' : p ≠ 0 := hp.ne'
  simpa only [uniformProbability_firstPassOn, hsub, inv_mul_cancel₀ hp'] using
    (hasSum_geometric_of_lt_one hr hr').mul_right p

/-- The expected number of draws, including the successful trial, is `1/p`.
The summand multiplies each actual first-pass event probability by its cost. -/
theorem expectedDraws_until_firstPass (A : Set Ω) (hp : 0 < uniformProbability A) :
    HasSum (fun n : ℕ => ((n : ℝ) + 1) * uniformProbability (firstPassOn A n))
      (1 / uniformProbability A) := by
  let p := uniformProbability A
  let r := 1 - p
  have hr : 0 ≤ r := sub_nonneg.mpr (uniformProbability_le_one A)
  have hr' : r < 1 := sub_lt_self _ hp
  have hn : ‖r‖ < 1 := by rwa [Real.norm_eq_abs, abs_of_nonneg hr]
  have hseries := ((hasSum_coe_mul_geometric_of_norm_lt_one hn).add
    (hasSum_geometric_of_lt_one hr hr')).mul_right p
  have hsub : 1 - r = p := by dsimp [r]; ring
  convert hseries using 1
  · funext n
    rw [uniformProbability_firstPassOn]
    change ((n : ℝ) + 1) * (r ^ n * p) = ((n : ℝ) * r ^ n + r ^ n) * p
    ring
  · rw [hsub]
    change 1 / p = ((1 - p) / p ^ 2 + p⁻¹) * p
    have hne : p ≠ 0 := hp.ne'
    field_simp
    ring

end WalshSigns
