module

public import KVReads.AttentionRefinement.SpectralGram
public import KVReads.AttentionRefinement.Output

/-! The subset variant forms its Gram on the selected rows and charges every
remaining row separately at the same candidate. Selection order is unrestricted. -/

@[expose] public section

open scoped BigOperators

namespace KVReads.AttentionRefinement

variable {T D : Type*}

/-- The weighted Gram restricted to the selected rows. -/
def selectedGram {K : Type*} [CommSemiring K] (S : Finset T) (ρ : T → K)
    (d : T → D → K) : Matrix D D K :=
  weightedGram (fun i : S ↦ ρ i) (fun i : S ↦ d i)

variable [Fintype D]

/-- Any certified length bound for each omitted row can pay its triangle charge.
The selected-set mass and Gram use exactly the same row indices. -/
theorem norm_weighted_key_le_subset [Fintype T] [DecidableEq T] (S : Finset T)
    (δ ρ tailNorm : T → ℝ) (d : T → EuclideanSpace ℝ D) (hδ : ∀ i, |δ i| ≤ ρ i)
    (htail : ∀ i ∈ Sᶜ, ‖d i‖ ≤ tailNorm i) {cap : ℝ}
    (hcap : RayleighUpper (selectedGram S ρ fun i ↦ ⇑(d i)) cap) :
    ‖∑ i, δ i • d i‖ ≤ Real.sqrt ((∑ i ∈ S, ρ i) * cap) + ∑ i ∈ Sᶜ, ρ i * tailNorm i := by
  rw [← Finset.sum_add_sum_compl S (fun i ↦ δ i • d i)]
  refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
  · have hs := norm_weighted_key_le_of_rayleigh (fun i : S ↦ δ i) (fun i : S ↦ ρ i)
      (fun i : S ↦ d i) (fun i ↦ hδ i) hcap
    simpa only [Finset.sum_coe_sort S (fun i ↦ δ i • d i), Finset.sum_coe_sort S ρ] using hs
  · refine (norm_sum_le _ _).trans (Finset.sum_le_sum fun i hi ↦ ?_)
    rw [norm_smul, Real.norm_eq_abs]
    exact mul_le_mul (hδ i) (htail i hi) (norm_nonneg _) ((abs_nonneg _).trans (hδ i))

variable {P : Type*} {I : P → Type*} [Fintype P] [∀ c, Fintype (I c)] [DecidableEq (Sigma I)]

/-- For the actual paged key numerator the replay can use stored upper bounds
on representative norms and pay `ρ c i * (repNorm c i + ‖x‖)` outside the subset. -/
theorem keyNumerator_le_subset_spectral (S : Finset (Sigma I)) (w m ρ repNorm : (c : P) → I c → ℝ)
    (p : (c : P) → I c → EuclideanSpace ℝ D) (x : EuclideanSpace ℝ D)
    (hρ : ∀ c i, |w c i - m c i| ≤ ρ c i)
    (hrep : ∀ s ∈ Sᶜ, ‖p s.1 s.2‖ ≤ repNorm s.1 s.2) {cap : ℝ}
    (hcap : RayleighUpper (selectedGram S (fun s ↦ ρ s.1 s.2) fun s ↦ ⇑(p s.1 s.2 - x)) cap) :
    ‖keyNumerator w m p x‖ ≤ Real.sqrt ((∑ s ∈ S, ρ s.1 s.2) * cap) +
      ∑ s ∈ Sᶜ, ρ s.1 s.2 * (repNorm s.1 s.2 + ‖x‖) := by
  rw [keyNumerator_eq_sum_rows]
  exact norm_weighted_key_le_subset S (fun s ↦ w s.1 s.2 - m s.1 s.2) (fun s ↦ ρ s.1 s.2)
    (fun s ↦ repNorm s.1 s.2 + ‖x‖) (fun s ↦ p s.1 s.2 - x) (fun s ↦ hρ s.1 s.2)
    (fun s hs ↦ (norm_sub_le _ _).trans (add_le_add_left (hrep s hs) _)) hcap

end KVReads.AttentionRefinement
