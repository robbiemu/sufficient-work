module

public import FixedGridQuantization.Scalar.Repair
public import FixedGridQuantization.Scalar.ZeroCell

/-! The scalar sumset attainment theorem. -/

@[expose] public section

namespace FixedGridQuantization.Scalar

open Matrix

/-- The manuscript's scalar sumset attainment theorem. Membership in the range in
`IsLeast` asserts existence of a minimizing invertible matrix even at ties,
under saturation, and for a zero input contraction. -/
theorem scalar_sumset_attainment {k : ℕ} (hk : 0 < k) {A B : Codebook}
    (QA : Nearest A) (QB : Nearest B) (a b : Vec k) :
    IsLeast (Set.range (fun G : Gauge k => |decoded QA QB a b G - dotProduct a b| ^ 2))
      (Metric.infDist (dotProduct a b) (sumset k A B) ^ 2) := by
  let c := dotProduct a b
  let S := sumset k A B
  constructor
  · suffices ∃ G : Gauge k, |decoded QA QB a b G - c| = Metric.infDist c S by
      obtain ⟨G, hG⟩ := this
      exact ⟨G, congrArg (· ^ 2) hG⟩
    by_cases hc : c = 0
    · obtain ⟨G, hG⟩ := exists_zero_decoded QA QB a b
      refine ⟨G, ?_⟩
      simp [hc, hG, Metric.infDist_zero_of_mem (zero_mem_sumset k A B), S]
    · obtain ⟨z, hz, hnear⟩ := (sumset_finite k A B).isCompact.exists_infDist_eq_dist
          ⟨0, zero_mem_sumset k A B⟩ c
      obtain ⟨x, y, hxy, hrepair⟩ := repair_at_code QA QB hk c hz
      obtain ⟨G, hx, hy⟩ := exists_gauge_of_pairing hxy hc
      refine ⟨G, le_antisymm ?_ (alphabet_lower_bound QA QB a b G)⟩
      rw [show Metric.infDist c S = |z - c| by
        simpa only [Real.dist_eq, abs_sub_comm c] using hnear]
      simpa only [decoded, hx, hy] using hrepair
  · rintro _ ⟨G, rfl⟩
    exact pow_le_pow_left₀ Metric.infDist_nonneg (alphabet_lower_bound QA QB a b G) 2

end FixedGridQuantization.Scalar
