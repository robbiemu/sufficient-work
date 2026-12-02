module

public import GaugeFloors.Atlas.Alignment
public import GaugeFloors.Atlas.Rounding

/-! Attainment on the fourteen reduced cells and the filtered spectral alphabet theorem. -/

@[expose] public section

namespace GaugeFloors

open FixedGridQuantization

namespace Atlas

theorem row_of_mem {p : Profile} (hp : p ∈ reducedProfiles) : ∃ i : Row, profile i = p := by
  simp [reducedProfiles] at hp
  rcases hp with h | h | h | h | h | h | h | h | h | h | h | h | h | h
  exact ⟨.p0_0, h.symm⟩
  exact ⟨.p1_0, h.symm⟩
  exact ⟨.p2_0, h.symm⟩
  exact ⟨.p2_1, h.symm⟩
  exact ⟨.p3_1, h.symm⟩
  exact ⟨.p4_0, h.symm⟩
  exact ⟨.p4_2, h.symm⟩
  exact ⟨.p5_0, h.symm⟩
  exact ⟨.p6_1, h.symm⟩
  exact ⟨.p6_2, h.symm⟩
  exact ⟨.p7_1, h.symm⟩
  exact ⟨.p8_0, h.symm⟩
  exact ⟨.p8_4, h.symm⟩
  exact ⟨.p10_0, h.symm⟩

end Atlas

/-- Each nonmaximum profile attains its spectral distance throughout its closed reduced cell.
The witness uses the two real factors and code product specified in Appendix A. -/
theorem alignedCode_of_reduced_cell (K : M₂) (p : Profile)
    (hc : OnReducedCell (major K) (minor K) p) : AlignedCode K p := by
  obtain ⟨i, rfl⟩ := Atlas.row_of_mem hc.1
  obtain ⟨hd, hm, _, _⟩ := hasSpectrum K
  refine ⟨Atlas.target i (major K) (minor K), Atlas.symbol i,
    outerOrbit_iff_spectrum.mpr (spectrum_iff.mp (Atlas.target_spectrum i hd hm)),
    ⟨Atlas.left i, Atlas.right i (major K) (minor K), Atlas.exact_product i _ _, ?_⟩,
    Atlas.symbol_profile i, Atlas.target_loss i _ _⟩
  rw [Atlas.right_rounds i hd hm hc, Atlas.rounded_product]

/-- Every nearest retained site, including each tied site, has an aligned attaining pair. -/
theorem nearest_retained_aligned (K : M₂) {p : Profile} (hp : p ∈ retainedProfiles K)
    (hne : ∀ q ∈ retainedProfiles K, siteLoss (major K) (minor K) p ≤
      siteLoss (major K) (minor K) q) : AlignedCode K p :=
  nearest_retained_aligned_of_charts K (alignedCode_of_reduced_cell K) hp hne

/-- The minimum rounded squared loss over all two-sided orthogonal rotations and exact real
refactorizations equals the least squared distance to the retained alphabet. -/
theorem filtered_spectral_minimum (K : M₂) :
    ∃ e, IsLeast (attainableLosses K) e ∧ IsLeast (retainedDistances K) e :=
  filtered_spectral_minimum_of_charts K (alignedCode_of_reduced_cell K)

end GaugeFloors
