module

public import GaugeFloors.Atlas
public import GaugeFloors.NestedDeterministic

/-! On the entry cube the full, unfiltered product alphabet gives the actual
planar optimum. The only possibly deleted site cannot be nearest there. -/

@[expose] public section

namespace GaugeFloors

open FixedGridQuantization

theorem siteLoss_eq_spectralDistance {K Z : M₂} {p : Profile} (hp : HasProfile Z p) :
    siteLoss (major K) (minor K) p = NestedDeterministic.spectralDistance K Z := by
  obtain ⟨hm, hd⟩ := planar_singular_values K
  obtain ⟨hmZ, hdZ⟩ := planar_singular_values Z
  rw [NestedDeterministic.spectralDistance, Fin.sum_univ_two]
  change _ = (matrixSingularValue K 0 - matrixSingularValue Z 0) ^ 2 +
    (matrixSingularValue K 1 - matrixSingularValue Z 1) ^ 2
  rw [← hm, ← hd, ← hmZ, ← hdZ, hp.spectrum.1, hp.spectrum.2]
  rfl

/-- In the order-two entry cube every nearest site of the full alphabet is attained,
including ties. The loss model permits all exact factorizations. -/
theorem in_range_nearest_profile_aligned (K : M₂) (hc : ∀ i j, |K i j| ≤ 2)
    {p : Profile} (hp : p ∈ allProfiles)
    (hne : ∀ q ∈ allProfiles, siteLoss (major K) (minor K) p ≤
      siteLoss (major K) (minor K) q) : AlignedCode K p := by
  have hretained : ∀ q ∈ retainedProfiles K, q ∈ allProfiles := by
    intro q hq
    unfold retainedProfiles at hq
    split at hq
    · exact hq
    · exact List.mem_cons.mpr (Or.inr hq)
  apply nearest_retained_aligned K ?_ (fun q hq ↦ hne q (hretained q hq))
  rcases List.mem_cons.mp (show p ∈ maximumProfile :: reducedProfiles from hp) with rfl | hsmall
  · have hmax : HasProfile (allMaximum (Fin 2)) maximumProfile := by
      constructor <;> norm_num [maximumProfile, energy_entries, allMaximum, Matrix.det_fin_two]
    have hn : NestedDeterministic.NearestMaximum K := by
      intro Z hz
      obtain ⟨q, hq, hprofile⟩ := product_alphabet_profile hz
      simpa only [siteLoss_eq_spectralDistance hmax, siteLoss_eq_spectralDistance hprofile] using
        hne q hq
    obtain ⟨hm, hd⟩ := planar_singular_values K
    have hgap : 1 < Real.sqrt (major K) - Real.sqrt (minor K) := by
      rw [hm, hd]
      exact NestedDeterministic.cube_gap_two K hc hn
    simpa [retainedProfiles, hgap] using hp
  · unfold retainedProfiles
    split
    · exact hp
    · exact hsmall

def fullSpectralDistances (K : M₂) : Set ℝ :=
  {d | ∃ p ∈ allProfiles, siteLoss (major K) (minor K) p = d}

theorem in_range_spectral_minimum (K : M₂) (hc : ∀ i j, |K i j| ≤ 2) :
    ∃ e, IsLeast (attainableLosses K) e ∧
      IsLeast (fullSpectralDistances K) e := by
  let sites := allProfiles.toFinset
  have hnonempty : sites.Nonempty := ⟨maximumProfile, List.mem_toFinset.mpr (by simp [allProfiles])⟩
  obtain ⟨p, hp, hmin⟩ := sites.exists_min_image (siteLoss (major K) (minor K)) hnonempty
  have hp' : p ∈ allProfiles := List.mem_toFinset.mp hp
  have hne q (hq : q ∈ allProfiles) := hmin q (List.mem_toFinset.mpr hq)
  obtain ⟨T, Z, hT, hZ, _, hloss⟩ := in_range_nearest_profile_aligned K hc hp' hne
  refine ⟨_, ⟨⟨T, Z, hT, hZ, hloss⟩, ?_⟩, ⟨⟨p, hp', rfl⟩, ?_⟩⟩
  · rintro _ ⟨S, W, hS, hW, rfl⟩
    obtain ⟨q, hq, hprofile⟩ := product_alphabet_profile (attainable_mem_alphabet hW)
    apply (hne q hq).trans
    simpa only [siteLoss, ← hprofile.spectrum.1, ← hprofile.spectrum.2] using
      orbit_spectral_lower_bound hS W
  · rintro _ ⟨q, hq, rfl⟩
    exact hne q hq

end GaugeFloors
